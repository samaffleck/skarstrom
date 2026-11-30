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
// An EOS is a plain struct of static inline functions, chosen at compile
// time (EquationOfState below). There is no virtual call: the functions sit
// in the hot per-cell loops of the residual.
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
//   d ln C / dP                      1 / P       | bT
//   -d ln C / dT                     1 / T       | aP
//   pressure-work coefficient        1           | aP T     (T (d ln v / dT)_P)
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

    // x times d ln C / dP: x / P.
    static inline double ApplyDlnCdP(double x, double P) { return x / P; }

    // x times -d ln C / dT: x / T.
    static inline double ApplyMinusDlnCdT(double x, double T) { return x / T; }

    // x times the pressure-work coefficient T (d ln v / dT)_P of the energy
    // balance's dP/dt term: 1 for an ideal gas, so x itself.
    static inline double ApplyPressureWork(double x, double /*T*/) { return x; }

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

  // The engine's EOS. A second EOS makes this a template parameter of the
  // residual functions, or one branch hoisted out of each cell loop.
  using EquationOfState = IdealGasEOS;

} // namespace adsim
