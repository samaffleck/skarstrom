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

#include "adsim/math/constants.h"

namespace adsim {

  // The ideal-gas law, C = P / (R T).
  struct IdealGasEOS {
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

  // The EOS of a run, for the code outside the residual's cell loops (the
  // boundary conditions, the initial state, the KPIs): one branch per call.
  // The hot loops dispatch once per residual function instead (WithEquationOfState).
  struct FluidEquationOfState {
    bool liquid = false;
    WeaklyCompressibleLiquidEOS liquid_eos{};

    double Concentration(double P, double T) const {
      return liquid ? liquid_eos.Concentration(P, T) : IdealGasEOS::Concentration(P, T);
    }
    double ConcentrationOf(double P, double T, double y) const {
      return liquid ? liquid_eos.ConcentrationOf(P, T, y) : IdealGasEOS::ConcentrationOf(P, T, y);
    }
  };

  // Calls f with the EOS object of `eos`: an IdealGasEOS (static functions,
  // the gas arithmetic unchanged) or the fluid's WeaklyCompressibleLiquidEOS.
  // f is a generic lambda or a function template, so each EOS has its own
  // instantiation and the cell loops have no branch.
  template <class F>
  inline decltype(auto) WithEquationOfState(const FluidEquationOfState& eos, F&& f) {
    if (eos.liquid) return f(eos.liquid_eos);
    return f(IdealGasEOS{});
  }

  // The engine's gas EOS, used where a fluid cannot be liquid (condensation).
  using EquationOfState = IdealGasEOS;

} // namespace adsim
