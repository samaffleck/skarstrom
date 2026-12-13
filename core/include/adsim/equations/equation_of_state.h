/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// The equation of state (EOS) of the fluid in the bed: the total molar
// concentration C(T, P) and the derivatives of ln C that the balances use.
// The balances (adsorbent_equations.cpp) and the concentration isotherms
// (isotherm.cpp) get every C, c_i, d ln C / dP and -d ln C / dT from here,
// so a second EOS has one place to plug in.
//
// An EOS is a plain struct of inline functions: IdealGasEOS (static) or
// WeaklyCompressibleLiquidEOS (members, the constants of the deck). The
// residual functions are templates on the EOS and dispatch once per call
// (WithEquationOfState), so there is no virtual call and no branch in the
// hot per-cell loops, and the gas instantiation is the arithmetic of
// IdealGasEOS.
//
// Each function takes the multiplicand of its quantity and returns the whole
// product, in the order of the expression it replaced. Floating-point
// operations do not associate, so a / P is not a * (1 / P) and
// P * y / (R * T) is not (P / (R * T)) * y: the last bit differs. Keeping
// the order keeps every result of the ideal-gas engine bit for bit.
//
// What an EOS gives, per cell (ideal gas | a weakly compressible liquid with
// v = v0 [1 + aP (T - T0) - bT (P - P0)]):
//   C(T, P)                          P / (R T)   | 1 / v(T, P)
//   d ln C / dP                      1 / P       | bT v0 / v
//   -d ln C / dT                     1 / T       | aP v0 / v
//   pressure-work coefficient        1           | aP T v0 / v  (T (d ln v / dT)_P)
//   c_i                              P y_i/(R T) | x_i C
// and the cell-scaled terms of the residuals (balance times 1 / C_cell, so
// the face fluxes carry C_face / C_cell).
//
// The caller keeps the DenomFloor guards (constants.h) on the P and T it
// passes in, as before.
//
// CubicEOS (further down) is the general cubic equation of state
// (Peng-Robinson, Soave-Redlich-Kwong). A gas deck selects it with
// fluid.equation_of_state; FluidEquationOfState then carries it
// (real_gas), and WithEquationOfState dispatches to RealGasEOS. The
// real-gas instantiation of each residual is a separate branch
// (`if constexpr (EOS::kRealGas)`): the terms that are zero for an ideal gas
// (the flow work, the residual heat capacity, the partial molar
// compressibility of the heat of adsorption) live only there, so the
// ideal-gas instantiation is the arithmetic of IdealGasEOS, bit for bit.
// The per-cell and per-face quantities of a real gas need the composition,
// so the residuals read them from RealGasFields, which the solver fills once
// per residual evaluation (UpdateRealGasFields).

#include "adsim/math/constants.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace adsim {

  // The ideal-gas law, C = P / (R T).
  struct IdealGasEOS {
    static constexpr bool kRealGas = false;
    static constexpr double R = constants::kIdealGasConstant;  // [J/(mol K)]

    // Total molar concentration C(T, P) [mol/m3].
    static inline double Concentration(double P, double T) { return P / (R * T); }

    // Molar concentration of a component, c_i = y_i C [mol/m3], as P y / (R T).
    static inline double ConcentrationOf(double P, double T, double y) { return P * y / (R * T); }

    // x times d ln C / dP: x / P (T unused).
    static inline double ApplyDlnCdP(double x, double P, double /*T*/) { return x / P; }

    // x times -d ln C / dT: x / T (P unused).
    static inline double ApplyMinusDlnCdT(double x, double T, double /*P*/) { return x / T; }

    // x times the pressure-work coefficient T (d ln v / dT)_P of the energy
    // balance's dP/dt term: 1 for an ideal gas, so x itself.
    static inline double ApplyPressureWork(double x, double /*T*/, double /*P*/) { return x; }

    // A volumetric source scaled as the residuals of the overall and
    // component balances: R T dx S / P = dx S / C (T may be unfloored, as the
    // overall balance passes it).
    static inline double SourceOverConcentration(double T, double P, double dx, double S) {
      return R * T * dx * S / P;
    }

    // A convective face flux over the cell concentration, y_f u_f C_f / C_c.
    // R cancels: (T_c / P_c) (y_f P_f u_f / T_f).
    static inline double ConvectiveFlux(double Pc, double Tc, double Pf, double Tf, double u_f) {
      return (Tc / Pc) * (Pf * u_f / Tf);
    }
    static inline double ConvectiveFlux(double Pc, double Tc, double Pf, double Tf, double y_f, double u_f) {
      return Tc / Pc * (y_f * Pf * u_f / Tf);
    }

    // A dispersive face flux over the cell concentration,
    // (a k / h) (C_f / C_c) dy, with the face coefficient as the product a k
    // (bed voidage times dispersion coefficient) and h the centre spacing.
    static inline double DispersiveFlux(double Pc, double Tc, double Pf, double Tf,
                                        double a, double k, double h, double dy) {
      return ((a * Tc * k) / (Pc * h)) * (Pf / Tf * dy);
    }
    // The same with the whole face flux J_f = k_f dy already formed:
    // (C_f / C_c) J_f / h.
    static inline double DispersiveFlux(double Pc, double Tc, double Pf, double Tf, double h, double J_f) {
      return (Tc / (Pc * h)) * (Pf / Tf) * J_f;
    }
  };

  // A weakly compressible liquid: the molar volume is linear in T and P about
  // a reference state (T0, P0),
  //   v(T, P) = v0 [1 + aP (T - T0) - bT (P - P0)],   C = 1 / v,
  // with aP the isobaric expansivity [1/K] and bT the isothermal
  // compressibility [1/Pa] at the reference state. The derivatives are those
  // of this C(T, P) exactly (d ln C / dP = bT v0 / v, which is bT at the
  // reference state), so the balances conserve the moles of the closed form:
  // a closed, heated bed keeps v constant and its pressure rises by
  // dP = (aP / bT) dT.
  //
  // v does not depend on composition: every component has the solvent's v,
  // and c_i = x_i C with the mole fraction x_i in the y_i slot.
  //
  // Unlike IdealGasEOS the constants are per fluid (Fluid::LiquidEquationOfState),
  // so the functions are members. The residual functions are templates on the
  // EOS (adsorbent_equations.cpp), so the gas path calls IdealGasEOS directly.
  struct WeaklyCompressibleLiquidEOS {
    static constexpr bool kRealGas = false;
    double v0 = 1.8068e-5;  // [m3/mol] molar volume at (T0, P0)
    double T0 = 298.15;     // [K]
    double P0 = 1.0e5;      // [Pa]
    double aP = 2.57e-4;    // [1/K] isobaric expansivity
    double bT = 4.52e-10;   // [1/Pa] isothermal compressibility

    // Molar volume v(T, P) [m3/mol].
    inline double MolarVolume(double P, double T) const { return v0 * (1.0 + aP * (T - T0) - bT * (P - P0)); }

    inline double Concentration(double P, double T) const { return 1.0 / MolarVolume(P, T); }
    inline double ConcentrationOf(double P, double T, double y) const { return y / MolarVolume(P, T); }

    // x times d ln C / dP = bT v0 / v.
    inline double ApplyDlnCdP(double x, double P, double T) const { return x * bT * v0 / MolarVolume(P, T); }
    // x times -d ln C / dT = aP v0 / v.
    inline double ApplyMinusDlnCdT(double x, double T, double P) const { return x * aP * v0 / MolarVolume(P, T); }
    // x times T (d ln v / dT)_P = aP T v0 / v.
    inline double ApplyPressureWork(double x, double T, double P) const {
      return x * aP * T * v0 / MolarVolume(P, T);
    }

    // dx S / C = v dx S.
    inline double SourceOverConcentration(double T, double P, double dx, double S) const {
      return MolarVolume(P, T) * dx * S;
    }

    // C_f / C_c = v_c / v_f.
    inline double FaceRatio(double Pc, double Tc, double Pf, double Tf) const {
      return MolarVolume(Pc, Tc) / MolarVolume(Pf, Tf);
    }
    inline double ConvectiveFlux(double Pc, double Tc, double Pf, double Tf, double u_f) const {
      return FaceRatio(Pc, Tc, Pf, Tf) * u_f;
    }
    inline double ConvectiveFlux(double Pc, double Tc, double Pf, double Tf, double y_f, double u_f) const {
      return FaceRatio(Pc, Tc, Pf, Tf) * (y_f * u_f);
    }
    inline double DispersiveFlux(double Pc, double Tc, double Pf, double Tf,
                                 double a, double k, double h, double dy) const {
      return (a * k / h) * FaceRatio(Pc, Tc, Pf, Tf) * dy;
    }
    inline double DispersiveFlux(double Pc, double Tc, double Pf, double Tf, double h, double J_f) const {
      return FaceRatio(Pc, Tc, Pf, Tf) * J_f / h;
    }
  };

  // The engine's gas EOS, used where a fluid cannot be liquid (condensation).
  using EquationOfState = IdealGasEOS;

  // ---------------------------------------------------------------------------
  // The general two-parameter cubic equation of state (Peng-Robinson and
  // Soave-Redlich-Kwong in one code path):
  //
  //   P = R T / (v - b) - a(T) / ((v + d1 b)(v + d2 b))
  //
  // References:
  //   D.-Y. Peng and D. B. Robinson, A new two-constant equation of state,
  //     Ind. Eng. Chem. Fundam. 15 (1976) 59-64.
  //   G. Soave, Equilibrium constants from a modified Redlich-Kwong equation
  //     of state, Chem. Eng. Sci. 27 (1972) 1197-1203.
  //   M. L. Michelsen and J. M. Mollerup, Thermodynamic Models: Fundamentals
  //     and Computational Aspects, 2nd ed., Tie-Line Publications (2007),
  //     ch. 3 (the generic cubic, its residual Helmholtz energy and the
  //     derivatives below).
  //   B. E. Poling, J. M. Prausnitz and J. P. O'Connell, The Properties of
  //     Gases and Liquids, 5th ed., McGraw-Hill (2001), ch. 4-6.
  //
  // Pure-component parameters, with s_i = sqrt(a_i):
  //   a_i = Omega_a R^2 Tc_i^2 / Pc_i u_i^2,  u_i = 1 + kappa_i (1 - sqrt(T / Tc_i)),
  //   b_i = Omega_b R Tc_i / Pc_i,           kappa_i = k0 + k1 w_i + k2 w_i^2.
  // Mixing rules (van der Waals one-fluid, with binary parameters k_ij):
  //   a_ij = (1 - k_ij) s_i s_j,  a = sum_ij y_i y_j a_ij,  b = sum_i y_i b_i,
  //   psi_i = sum_j y_j a_ij  (so sum_i y_i psi_i = a).
  //
  // The Omega values are the exact roots of the critical conditions (the
  // papers print them rounded: 0.45724, 0.07780, 0.42748, 0.08664).
  //
  // Two evaluation forms:
  //   * explicit in (T, v = 1 / C, y): the pressure, (dP/dT)_v, (dP/dv)_T,
  //     T beta, the residual enthalpy and heat capacities (CubicCellProperties);
  //   * from (T, P, y), through the compressibility factor Z of the vapour
  //     root (CompressibilityFactor): the concentration, ln phi_i, the partial
  //     molar residual enthalpy and the partial molar volume.
  //
  // Root rule: the vapour root is the LARGEST real root with Z > B. The root
  // is never chosen by minimum Gibbs energy: that jumps to the liquid root at
  // saturation, and a time integrator needs a continuous branch.
  // MetastableVapourCheck reports when the liquid root would be the stable one.
  //
  // The closed forms are written so that Omega_a = Omega_b = 0 (a = b = 0)
  // gives the ideal gas exactly: Z = 1, T beta = 1, h^R = c_v^R = c_p^R = 0,
  // ln phi_i = 0, h_bar_i^R = 0, Z_bar_i = 1 and v_bar_i = v, with no 0 / 0.
  // The b -> 0 limit of ln((v + d1 b) / (v + d2 b)) / ((d1 - d2) b) is 1 / v
  // (LogRatioOverDelta, through log1p).
  //
  // Allocation-free and exception-free: fixed-size arrays of at most
  // kMaxComponents components. A model with more components than that is not
  // made (Make returns a CubicEOS with n == 0, valid() false); a state with
  // no vapour root gives NaN.
  // ---------------------------------------------------------------------------

  enum class CubicModel : int { PengRobinson = 0, SoaveRedlichKwong = 1 };

  // The constants of one cubic: D = (v + delta1 b)(v + delta2 b), the
  // critical-point Omega_a and Omega_b, and kappa(w) = kappa0 + kappa1 w + kappa2 w^2.
  struct CubicConstants {
    double delta1 = 0.0, delta2 = 0.0;
    double omega_a = 0.0, omega_b = 0.0;
    double kappa0 = 0.0, kappa1 = 0.0, kappa2 = 0.0;
  };

  // Peng & Robinson (1976): delta = 1 +- sqrt(2). Omega_a and Omega_b are
  // the exact solution of the critical conditions (the cubic in Z has a
  // triple root at Tc, Pc; Z_c = 0.30740130869870...).
  inline constexpr CubicConstants kPengRobinsonConstants{
      1.0 + 1.4142135623730951, 1.0 - 1.4142135623730951,
      0.4572355289213822, 0.07779607390388846,
      0.37464, 1.54226, -0.26992};

  // Soave (1972): delta = 1, 0. Omega_a = 1 / (9 (2^(1/3) - 1)),
  // Omega_b = (2^(1/3) - 1) / 3.
  inline constexpr CubicConstants kSoaveRedlichKwongConstants{
      1.0, 0.0,
      0.4274802335403414, 0.08664034996495772,
      0.480, 1.574, -0.176};

  inline constexpr const CubicConstants& CubicModelConstants(CubicModel m) {
    return m == CubicModel::PengRobinson ? kPengRobinsonConstants : kSoaveRedlichKwongConstants;
  }

  inline constexpr std::size_t kCubicMaxComponents = 20;

  // The mixture parameters at one temperature and composition: a(T, y), its
  // first two T-derivatives, b(y), psi_i = sum_j y_j a_ij and d psi_i / dT.
  // Compute once (CubicEOS::Mix) and pass to every property function.
  struct CubicMixture {
    double T = 0.0;
    double a = 0.0, da = 0.0, d2a = 0.0;  // [Pa m6/mol2], per K, per K^2
    double b = 0.0;                       // [m3/mol]
    std::size_t n = 0;
    std::array<double, kCubicMaxComponents> psi{}, dpsi{};
    std::array<double, kCubicMaxComponents> b_ratio{};  // b_i / b (0 when b = 0)
    std::array<double, kCubicMaxComponents> b_i{};      // [m3/mol]
  };

  // The cell quantities, explicit in (T, v, y).
  struct CubicCellProperties {
    double P = 0.0;       // [Pa]
    double dPdT = 0.0;    // (dP/dT)_v [Pa/K]
    double dPdv = 0.0;    // (dP/dv)_T [Pa mol/m3]
    double T_beta = 0.0;  // T times the isobaric expansivity, -T (dP/dT)_v / (v (dP/dv)_T) [-]
    double Z = 0.0;       // P v / (R T) [-]
    double h_R = 0.0;     // residual molar enthalpy [J/mol]
    double cv_R = 0.0;    // residual isochoric heat capacity [J/(mol K)]
    double cp_R = 0.0;    // residual isobaric heat capacity [J/(mol K)]
  };

  // The real roots of the cubic in Z at (T, P, y), ascending, and A, B.
  struct CubicRoots {
    int count = 0;  // 1 or 3 real roots (a double root is counted twice)
    std::array<double, 3> Z{};
    double A = 0.0, B = 0.0;
  };

  // The phase check at (T, P, y): three real roots above B, and which has the
  // lower Gibbs energy. g = G^R / (R T) = sum_i y_i ln phi_i of each root.
  struct CubicPhaseCheck {
    bool three_roots = false;   // three distinct real roots with Z > B
    double Z_vapour = 0.0;      // the largest root (the root this EOS uses)
    double Z_liquid = 0.0;      // the smallest root > B (= Z_vapour when one root)
    double g_vapour = 0.0, g_liquid = 0.0;
    bool metastable = false;    // three roots and g_liquid < g_vapour
  };

  struct CubicEOS {
    static constexpr std::size_t kMaxComponents = kCubicMaxComponents;
    static constexpr double R = constants::kIdealGasConstant;  // [J/(mol K)]
    using Array = std::array<double, kMaxComponents>;

    CubicConstants c{};
    std::size_t n = 0;
    Array T_c{}, P_c{}, omega{};  // [K], [Pa], [-]
    Array kappa{};                // kappa(omega_i)
    Array sqrt_a_c{};             // sqrt(Omega_a R^2 Tc^2 / Pc) [Pa^0.5 m3/mol]
    Array b_i{};                  // Omega_b R Tc / Pc [m3/mol]
    std::array<double, kMaxComponents * kMaxComponents> k_ij{};  // symmetric, 0 by default

    bool valid() const { return n > 0; }

    // A model of n components with critical temperatures Tc [K], critical
    // pressures Pc [Pa] and acentric factors w (ComponentProperties::acentric).
    // n > kMaxComponents gives an invalid model (n == 0).
    static CubicEOS Make(const CubicConstants& constants, std::size_t n,
                         const double* Tc, const double* Pc, const double* w) {
      CubicEOS e;
      e.c = constants;
      if (n == 0 || n > kMaxComponents) return e;
      e.n = n;
      for (std::size_t i = 0; i < n; ++i) {
        e.T_c[i] = Tc[i];
        e.P_c[i] = Pc[i];
        e.omega[i] = w[i];
        e.kappa[i] = constants.kappa0 + constants.kappa1 * w[i] + constants.kappa2 * w[i] * w[i];
        e.sqrt_a_c[i] = std::sqrt(constants.omega_a * R * R * Tc[i] * Tc[i] / Pc[i]);
        e.b_i[i] = constants.omega_b * R * Tc[i] / Pc[i];
      }
      return e;
    }
    static CubicEOS Make(CubicModel model, std::size_t n, const double* Tc, const double* Pc, const double* w) {
      return Make(CubicModelConstants(model), n, Tc, Pc, w);
    }

    // Set k_ij = k_ji = k (i != j).
    void SetBinaryInteraction(std::size_t i, std::size_t j, double k) {
      if (i >= n || j >= n || i == j) return;
      k_ij[i * kMaxComponents + j] = k;
      k_ij[j * kMaxComponents + i] = k;
    }
    double BinaryInteraction(std::size_t i, std::size_t j) const { return k_ij[i * kMaxComponents + j]; }

    // ln((u + d1 d) / (u + d2 d)) / ((d1 - d2) d), with its limit 1 / u at d = 0.
    // u is v (with d = b) or Z (with d = B).
    double LogRatioOverDelta(double u, double d) const {
      const double Dl = c.delta1 - c.delta2;
      if (d == 0.0) return 1.0 / u;
      return std::log1p(Dl * d / (u + c.delta2 * d)) / (Dl * d);
    }

    // a, a', a'', b, psi_i and psi_i' at temperature T and mole fractions y[0..n).
    CubicMixture Mix(double T, const double* y) const {
      CubicMixture m;
      m.T = T;
      m.n = n;
      Array s{}, ds{}, d2s{};
      for (std::size_t i = 0; i < n; ++i) {
        const double sTTc = std::sqrt(T * T_c[i]);
        s[i] = sqrt_a_c[i] * (1.0 + kappa[i] * (1.0 - std::sqrt(T / T_c[i])));
        ds[i] = -sqrt_a_c[i] * kappa[i] / (2.0 * sTTc);
        d2s[i] = sqrt_a_c[i] * kappa[i] / (4.0 * T * sTTc);
      }
      for (std::size_t i = 0; i < n; ++i) {
        double psi = 0.0, dpsi = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
          const double f = 1.0 - k_ij[i * kMaxComponents + j];
          const double aij = f * s[i] * s[j];
          const double daij = f * (ds[i] * s[j] + s[i] * ds[j]);
          const double d2aij = f * (d2s[i] * s[j] + 2.0 * ds[i] * ds[j] + s[i] * d2s[j]);
          psi += y[j] * aij;
          dpsi += y[j] * daij;
          m.d2a += y[i] * y[j] * d2aij;
        }
        m.psi[i] = psi;
        m.dpsi[i] = dpsi;
        m.a += y[i] * psi;
        m.da += y[i] * dpsi;
        m.b += y[i] * b_i[i];
        m.b_i[i] = b_i[i];
      }
      for (std::size_t i = 0; i < n; ++i) m.b_ratio[i] = m.b > 0.0 ? b_i[i] / m.b : 0.0;
      return m;
    }

    // ---- explicit in (T, v, y) ----

    // Pressure [Pa] at concentration C = 1 / v [mol/m3].
    double Pressure(double T, double C, const CubicMixture& m) const {
      const double v = 1.0 / C;
      return R * T / (v - m.b) - m.a / ((v + c.delta1 * m.b) * (v + c.delta2 * m.b));
    }

    // Every cell quantity at molar volume v [m3/mol]. With
    //   X = T a' (v - b) / (R T D),  Y = a (2 v + (d1 + d2) b)(v - b)^2 / (R T D^2),
    //   (dP/dT)_v = R / (v - b) (1 - X),  (dP/dv)_T = -R T / (v - b)^2 (1 - Y),
    //   T beta = (v - b) / v (1 - X) / (1 - Y),
    //   Z - 1 = b / (v - b) - a v / (R T D),
    //   h^R = R T (Z - 1) + (T a' - a) Lambda / (Delta b),
    //   c_v^R = T a'' Lambda / (Delta b),
    //   c_p^R = c_v^R - R - T (dP/dT)_v^2 / (dP/dv)_T = c_v^R + R (Y - X (2 - X)) / (1 - Y).
    CubicCellProperties Properties(double T, double v, const CubicMixture& m) const {
      const double d1 = c.delta1, d2 = c.delta2;
      const double a = m.a, b = m.b;
      const double RT = R * T;
      const double vb = v - b;
      const double D = (v + d1 * b) * (v + d2 * b);
      const double w = 2.0 * v + (d1 + d2) * b;
      const double LoDb = LogRatioOverDelta(v, b);
      const double X = T * m.da * vb / (RT * D);
      const double Y = a * w * vb * vb / (RT * D * D);
      CubicCellProperties p;
      p.P = RT / vb - a / D;
      p.dPdT = R / vb - m.da / D;
      p.dPdv = -RT / (vb * vb) + a * w / (D * D);
      p.T_beta = (vb / v) * ((1.0 - X) / (1.0 - Y));
      p.Z = v / vb - a * v / (RT * D);
      p.h_R = RT * b / vb - a * v / D + (T * m.da - a) * LoDb;
      p.cv_R = T * m.d2a * LoDb;
      p.cp_R = p.cv_R + R * (Y - X * (2.0 - X)) / (1.0 - Y);
      return p;
    }

    // Mechanical stability, (dP/dv)_T < 0 with v > b.
    bool MechanicallyStable(double T, double v, const CubicMixture& m) const {
      if (!(v > m.b)) return false;
      const double vb = v - m.b;
      const double D = (v + c.delta1 * m.b) * (v + c.delta2 * m.b);
      const double Y = m.a * (2.0 * v + (c.delta1 + c.delta2) * m.b) * vb * vb / (R * T * D * D);
      return Y < 1.0;
    }

    // ---- from (T, P, y) ----

    // The real roots of
    //   Z^3 + [(d1 + d2 - 1) B - 1] Z^2 + [A + d1 d2 B^2 - (d1 + d2) B (B + 1)] Z
    //       - [A B + d1 d2 B^2 (B + 1)] = 0,
    // A = a P / (R T)^2, B = b P / (R T): Cardano's formula for one real root,
    // the trigonometric form for three, each polished by Newton steps.
    CubicRoots Roots(double T, double P, const CubicMixture& m) const {
      const double d1 = c.delta1, d2 = c.delta2;
      const double RT = R * T;
      CubicRoots r;
      r.A = m.a * P / (RT * RT);
      r.B = m.b * P / RT;
      const double A = r.A, B = r.B;
      if (A == 0.0 && B == 0.0) {  // the ideal gas: Z^2 (Z - 1) = 0
        r.count = 3;
        r.Z = {0.0, 0.0, 1.0};
        return r;
      }
      const double c2 = (d1 + d2 - 1.0) * B - 1.0;
      const double c1 = A + d1 * d2 * B * B - (d1 + d2) * B * (B + 1.0);
      const double c0 = -(A * B + d1 * d2 * B * B * (B + 1.0));
      // Depressed cubic t^3 + p t + q = 0, Z = t - c2 / 3.
      const double shift = c2 / 3.0;
      const double p = c1 - c2 * shift;
      const double q = (2.0 * shift * shift - c1) * shift + c0;
      const double disc = 0.25 * q * q + p * p * p / 27.0;
      if (disc > 0.0) {
        const double sq = std::sqrt(disc);
        const double u = std::cbrt(q > 0.0 ? -0.5 * q - sq : -0.5 * q + sq);
        const double t = u != 0.0 ? u - p / (3.0 * u) : 0.0;
        r.count = 1;
        r.Z[0] = r.Z[1] = r.Z[2] = Polish(t - shift, c2, c1, c0);
      } else {
        const double mm = 2.0 * std::sqrt(-p / 3.0);
        double arg = mm != 0.0 ? 3.0 * q / (p * mm) : 0.0;
        arg = arg > 1.0 ? 1.0 : (arg < -1.0 ? -1.0 : arg);
        const double th = std::acos(arg) / 3.0;
        constexpr double k2pi3 = 2.0943951023931957;  // 2 pi / 3
        // cos(th) >= cos(th - 2pi/3) >= cos(th - 4pi/3) for th in [0, pi/3].
        double z2 = Polish(mm * std::cos(th) - shift, c2, c1, c0);
        double z1 = Polish(mm * std::cos(th - k2pi3) - shift, c2, c1, c0);
        double z0 = Polish(mm * std::cos(th - 2.0 * k2pi3) - shift, c2, c1, c0);
        if (z0 > z1) std::swap(z0, z1);
        if (z1 > z2) std::swap(z1, z2);
        if (z0 > z1) std::swap(z0, z1);
        r.count = 3;
        r.Z = {z0, z1, z2};
      }
      return r;
    }

    // The compressibility factor of the vapour root: the largest real root
    // with Z > B (NaN if there is none).
    double CompressibilityFactor(double T, double P, const CubicMixture& m) const {
      const CubicRoots r = Roots(T, P, m);
      const double Z = r.Z[2];
      return Z > r.B ? Z : std::numeric_limits<double>::quiet_NaN();
    }

    // Total molar concentration C = P / (Z R T) [mol/m3] on the vapour root.
    double Concentration(double T, double P, const CubicMixture& m) const {
      return P / (CompressibilityFactor(T, P, m) * R * T);
    }

    // ln phi_i at (T, P) on the root Z (from CompressibilityFactor):
    //   ln phi_i = (b_i / b)(Z - 1) - ln(Z - B)
    //              - A / (Delta B) (2 psi_i / a - b_i / b) ln((Z + d1 B) / (Z + d2 B)),
    // evaluated as (2 psi_i - a b_i / b) / (R T) Lambda / (Delta b).
    void LnFugacityCoefficients(double T, double P, double Z, const CubicMixture& m, double* out) const {
      const double RT = R * T;
      const double B = m.b * P / RT;
      const double LoDb = LogRatioOverDelta(Z, B) * (P / RT);
      const double lnZB = std::log(Z - B);
      for (std::size_t i = 0; i < m.n; ++i)
        out[i] = m.b_ratio[i] * (Z - 1.0) - lnZB - (2.0 * m.psi[i] - m.a * m.b_ratio[i]) / RT * LoDb;
    }

    // G^R / (R T) = sum_i y_i ln phi_i = Z - 1 - ln(Z - B) - a / (R T) Lambda / (Delta b).
    double ResidualGibbsOverRT(double T, double P, double Z, const CubicMixture& m) const {
      const double RT = R * T;
      const double B = m.b * P / RT;
      return (Z - 1.0) - std::log(Z - B) - m.a / RT * (LogRatioOverDelta(Z, B) * (P / RT));
    }

    // Partial molar residual enthalpy h_bar_i^R = -R T^2 (d ln phi_i / dT)_{P,y}
    // [J/mol] on the root Z. With Z_T = (Z / T)(T beta - 1), B_T = -B / T,
    // E_i = (2 psi_i - a b_i / b) / T and E_i,T = (2 psi_i' - a' b_i / b) / T - E_i / T:
    //   h_bar_i^R = -R T^2 [ (b_i / b) Z_T - (Z_T - B_T) / (Z - B)
    //                        - (E_i,T Lambda + E_i Lambda_T) / (Delta b R) ],
    // with Lambda_T / (Delta b) = -(P / (R T)) (Z / T + Z_T) / ((Z + d1 B)(Z + d2 B)).
    // sum_i y_i h_bar_i^R = h^R.
    void PartialMolarResidualEnthalpies(double T, double P, double Z, const CubicMixture& m, double* out) const {
      const double RT = R * T;
      const double B = m.b * P / RT;
      const double v = Z * RT / P;
      const double T_beta = Properties(T, v, m).T_beta;
      const double ZT = Z / T * (T_beta - 1.0);
      const double BT = -B / T;
      const double LoDb = LogRatioOverDelta(Z, B) * (P / RT);
      const double LToDb = -(P / RT) * (Z / T + ZT) / ((Z + c.delta1 * B) * (Z + c.delta2 * B));
      const double common = (ZT - BT) / (Z - B);
      for (std::size_t i = 0; i < m.n; ++i) {
        const double E = (2.0 * m.psi[i] - m.a * m.b_ratio[i]) / T;
        const double ET = (2.0 * m.dpsi[i] - m.da * m.b_ratio[i]) / T - E / T;
        out[i] = -RT * T * (m.b_ratio[i] * ZT - common - (ET * LoDb + E * LToDb) / R);
      }
    }

    // Partial molar volume v_bar_i = -(d(nP)/dn_i)_{T,V} / (dP/dv)_T [m3/mol]
    // on the root Z:
    //   v_bar_i = (v - b) N_i / (1 - Y),
    //   N_i = 1 + b_i / (v - b) - 2 psi_i (v - b) / (R T D)
    //         + a b_i ((d1 + d2) v + 2 d1 d2 b)(v - b) / (R T D^2),
    // and the partial molar compressibility Z_bar_i = P v_bar_i / (R T)
    // = Z (v - b) / v N_i / (1 - Y). sum_i y_i v_bar_i = v.
    void PartialMolarVolumes(double T, double P, double Z, const CubicMixture& m, double* vbar,
                             double* Zbar = nullptr) const {
      const double d1 = c.delta1, d2 = c.delta2;
      const double RT = R * T;
      const double v = Z * RT / P;
      const double b = m.b, a = m.a;
      const double vb = v - b;
      const double D = (v + d1 * b) * (v + d2 * b);
      const double Y = a * (2.0 * v + (d1 + d2) * b) * vb * vb / (RT * D * D);
      const double g = a * ((d1 + d2) * v + 2.0 * d1 * d2 * b) * vb / (RT * D * D);
      for (std::size_t i = 0; i < m.n; ++i) {
        const double N = 1.0 + m.b_i[i] / vb - 2.0 * m.psi[i] * vb / (RT * D) + m.b_i[i] * g;
        const double ratio = N / (1.0 - Y);
        if (vbar) vbar[i] = vb * ratio;
        if (Zbar) Zbar[i] = Z * (vb / v) * ratio;
      }
    }

    // The vapour-root phase check at (T, P): a metastable vapour has three
    // real roots above B and a liquid root of lower Gibbs energy. The EOS
    // keeps the vapour root; this is the input of a run-health warning.
    CubicPhaseCheck MetastableVapourCheck(double T, double P, const CubicMixture& m) const {
      const CubicRoots r = Roots(T, P, m);
      CubicPhaseCheck pc;
      pc.Z_vapour = r.Z[2];
      pc.Z_liquid = r.Z[2];
      if (!(pc.Z_vapour > r.B)) {
        pc.Z_vapour = pc.Z_liquid = std::numeric_limits<double>::quiet_NaN();
        pc.g_vapour = pc.g_liquid = pc.Z_vapour;
        return pc;
      }
      pc.g_vapour = ResidualGibbsOverRT(T, P, pc.Z_vapour, m);
      pc.g_liquid = pc.g_vapour;
      if (r.count == 3 && r.Z[0] > r.B && r.Z[0] < r.Z[2] && r.Z[1] < r.Z[2] && r.Z[0] < r.Z[1]) {
        pc.three_roots = true;
        pc.Z_liquid = r.Z[0];
        pc.g_liquid = ResidualGibbsOverRT(T, P, pc.Z_liquid, m);
        pc.metastable = pc.g_liquid < pc.g_vapour;
      }
      return pc;
    }

  private:
    // Newton steps on Z^3 + c2 Z^2 + c1 Z + c0, kept only while |f| falls.
    static double Polish(double z, double c2, double c1, double c0) {
      double f = ((z + c2) * z + c1) * z + c0;
      for (int k = 0; k < 3 && f != 0.0; ++k) {
        const double df = (3.0 * z + 2.0 * c2) * z + c1;
        if (df == 0.0) break;
        const double zn = z - f / df;
        const double fn = ((zn + c2) * zn + c1) * zn + c0;
        if (!(std::abs(fn) < std::abs(f))) break;
        z = zn;
        f = fn;
      }
      return z;
    }
  };

  // ---------------------------------------------------------------------------
  // A real gas in the balances.
  // ---------------------------------------------------------------------------

  // The per-cell and per-face quantities of a real gas, filled once per
  // residual evaluation from the unknowns (UpdateRealGasFields) and read by
  // the residuals, the logs and the closures. Cell i has the mixture of its
  // normalised mole fractions y^_i = y_i / sum_j y_j (the solver does not
  // impose sum y = 1), at T_i and v_i = 1 / C_i with C_i the unknown
  // concentration (so P^EOS equals P_i once the EOS residual converges).
  // Face n lies between cells n and n + 1.
  struct RealGasFields {
    // C_f = C^EOS(P_f, T_f, y^_f) on the vapour root [mol/m3], with P_f and
    // T_f the means of the two cells and y^_f their normalised mean: the one
    // face concentration of the overall, component and dispersive fluxes.
    std::vector<double> face_concentration;
    // Per cell: T beta = T (d ln v / dT)_{P,y} [-], the residual isobaric
    // heat capacity c_p^R [J/(mol K)], the residual enthalpy h^R [J/mol],
    // the compressibility factor Z = P^EOS v / (R T) [-], and the pressure of
    // the EOS at the cell state, P^EOS(T, v, y^) [Pa].
    std::vector<double> T_beta, cp_R, h_R, Z, P_eos;
    // Per cell: the derivatives of P^EOS(T, C, y) at fixed others, (dP/dT)_{C,y}
    // [Pa/K] and (dP/dC)_{T,y} [Pa m3/mol], and per component and cell
    // (dP/dy_j)_{T,C} [Pa] (through y^ = y / sum y). The energy balance's
    // pressure work takes dP/dt = P_T dT/dt + P_C dC/dt + sum_j P_yj dy_j/dt
    // from them: the pressure of a real gas is algebraic, so the integrator
    // does not control the error of its own dP/dt, and the derivatives of the
    // differential unknowns T, C and y are the accurate ones.
    std::vector<double> dPdT, dPdC;
    std::vector<std::vector<double>> dPdy;
    // Per component (in the fluid's order) and cell: the partial molar
    // compressibility Z_bar_i = P v_bar_i / (R T) and the partial molar
    // residual enthalpy h_bar_i^R [J/mol].
    std::vector<std::vector<double>> Z_bar, h_bar_R;
  };

  // The real-gas instantiation of the residual templates (kRealGas). Its
  // cell and face quantities depend on the composition and come from
  // RealGasFields; the object itself gives only what the isotherms read.
  struct RealGasEOS {
    static constexpr bool kRealGas = true;
    static constexpr double R = constants::kIdealGasConstant;  // [J/(mol K)]
    const CubicEOS* cubic = nullptr;

    // The concentration of a component as the concentration isotherms read
    // it: p_i / (R T) with the partial pressure p_i = y_i P. The isotherms
    // stay on the partial-pressure basis with a real gas (the meaning of a
    // library fit does not change), so this is the ideal-gas expression on
    // purpose, not y_i C.
    static inline double ConcentrationOf(double P, double T, double y) { return P * y / (R * T); }
  };

  // The normalised mole fractions y^_i = y_i / sum_j y_j of y[0..n), into
  // out[0..n). A non-positive sum leaves y as it is.
  inline void NormaliseMoleFractions(const double* y, std::size_t n, double* out) {
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i) sum += y[i];
    const double inv = sum > 0.0 ? 1.0 / sum : 1.0;
    for (std::size_t i = 0; i < n; ++i) out[i] = y[i] * inv;
  }

  // The EOS of a run, for the code outside the residual's cell loops (the
  // boundary conditions, the initial state, the KPIs): one branch per call.
  // The hot loops dispatch once per residual function instead (WithEquationOfState).
  //
  // The functions without a composition (Concentration(P, T),
  // ConcentrationOf(P, T, y)) are those of the ideal gas or the liquid; a
  // real gas needs the composition, so its callers use the overloads that
  // take the mole fractions y[0..n) in the order of the fluid's components
  // (normalised here).
  struct FluidEquationOfState {
    bool liquid = false;
    WeaklyCompressibleLiquidEOS liquid_eos{};
    // A cubic equation of state (fluid.equation_of_state), gas only.
    bool real_gas = false;
    CubicEOS cubic{};
    // The components of the cubic, in its index order (the fluid's order).
    std::vector<std::string> components{};

    double Concentration(double P, double T) const {
      return liquid ? liquid_eos.Concentration(P, T) : IdealGasEOS::Concentration(P, T);
    }
    double ConcentrationOf(double P, double T, double y) const {
      return liquid ? liquid_eos.ConcentrationOf(P, T, y) : IdealGasEOS::ConcentrationOf(P, T, y);
    }

    // Total concentration [mol/m3] at (P, T) and the mole fractions y (the
    // vapour root of the cubic; the two-argument value otherwise).
    // A non-positive P (a ghost cell's mirror pressure near vacuum, a
    // transient iterate) takes the ideal-gas continuation P / (R T), the
    // cubic's own P -> 0 limit.
    double Concentration(double P, double T, const double* y) const {
      if (!real_gas || !(P > 0.0)) return Concentration(P, T);
      return P / (CompressibilityFactor(P, T, y) * IdealGasEOS::R * T);
    }
    // c_i = y_i C [mol/m3] at (P, T, y), for the component of mole fraction y_i.
    double ConcentrationOf(double P, double T, double y_i, const double* y) const {
      if (!real_gas) return ConcentrationOf(P, T, y_i);
      return y_i * Concentration(P, T, y);
    }
    // The compressibility factor Z = P / (C R T) of the vapour root [-]
    // (1 without a cubic; NaN where the cubic has no vapour root).
    double CompressibilityFactor(double P, double T, const double* y) const {
      if (!real_gas || !(P > 0.0)) return 1.0;
      std::array<double, CubicEOS::kMaxComponents> y_hat{};
      NormaliseMoleFractions(y, cubic.n, y_hat.data());
      return cubic.CompressibilityFactor(T, P, cubic.Mix(T, y_hat.data()));
    }
    // Concentration(P, T, y) with y_k = y_of(components[k]) (the
    // two-argument value without a cubic, and y_of is not called).
    template <class F>
    double ConcentrationFrom(double P, double T, F&& y_of) const {
      if (!real_gas) return Concentration(P, T);
      std::array<double, CubicEOS::kMaxComponents> y{};
      for (std::size_t k = 0; k < components.size() && k < y.size(); ++k) y[k] = y_of(components[k]);
      return Concentration(P, T, y.data());
    }
    // The partial molar residual enthalpies h_bar_k^R(T, P, y) [J/mol] of the
    // components, y_k = y_of(components[k]), into out[0..n) on the vapour
    // root; false (out untouched) without a cubic or a vapour root.
    template <class F>
    bool PartialResidualEnthalpies(double P, double T, F&& y_of, double* out) const {
      if (!real_gas) return false;
      std::array<double, CubicEOS::kMaxComponents> y{}, y_hat{};
      for (std::size_t k = 0; k < components.size() && k < y.size(); ++k) y[k] = y_of(components[k]);
      NormaliseMoleFractions(y.data(), cubic.n, y_hat.data());
      const CubicMixture m = cubic.Mix(T, y_hat.data());
      const double Z = cubic.CompressibilityFactor(T, P, m);
      if (!std::isfinite(Z)) return false;
      cubic.PartialMolarResidualEnthalpies(T, P, Z, m, out);
      return true;
    }
    // The residual molar enthalpy h^R(T, P, y) [J/mol] on the vapour root
    // (0 without a cubic).
    double ResidualEnthalpy(double P, double T, const double* y) const {
      if (!real_gas) return 0.0;
      std::array<double, CubicEOS::kMaxComponents> y_hat{};
      NormaliseMoleFractions(y, cubic.n, y_hat.data());
      const CubicMixture m = cubic.Mix(T, y_hat.data());
      const double Z = cubic.CompressibilityFactor(T, P, m);
      return cubic.Properties(T, Z * IdealGasEOS::R * T / P, m).h_R;
    }
  };

  // Calls f with the EOS object of `eos`: an IdealGasEOS (static functions,
  // the gas arithmetic unchanged), the fluid's WeaklyCompressibleLiquidEOS,
  // or a RealGasEOS. f is a generic lambda or a function template, so each
  // EOS has its own instantiation and the cell loops have no branch.
  template <class F>
  inline decltype(auto) WithEquationOfState(const FluidEquationOfState& eos, F&& f) {
    if (eos.liquid) return f(eos.liquid_eos);
    if (eos.real_gas) return f(RealGasEOS{&eos.cubic});
    return f(IdealGasEOS{});
  }

} // namespace adsim
