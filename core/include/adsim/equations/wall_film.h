/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// Condensation of one vapour on the inner column wall as a static liquid
// film (Fluid::wall_film_). The film hold-up L_w [mol per m2 of inner wall]
// of each wall cell is a differential unknown (Equations::wall_liquid_film):
//
//   dL_w/dt = k_w F(c_w - c_sat, L_w),
//
//   c_w   = y P / (R T)          the vapour concentration of the gas cell
//   c_sat = p_sat(T_w) / (R T)   the saturated concentration at the wall
//                                temperature (on the gas temperature's basis)
//   k_w   = f_c h_i / (rho Cp_g Le^(2/3))   [m/s]
//
// k_w is the Chilton-Colburn heat-mass analogy, j_D = j_H (Chilton and
// Colburn 1934, doi:10.1021/ie50299a012; Incropera et al., Fundamentals of
// Heat and Mass Transfer, Sec. 6.7: h / h_m = rho c_p Le^(1-n), n = 1/3),
// applied to the bed-to-wall coefficient h_i. rho Cp_g is the gas's
// volumetric heat capacity [J/(m3 K)] and Le = Sc / Pr = k_g / (rho Cp_g D)
// with D the condensing component's mixture diffusivity.
//
// F is the driving force times a smooth switch: condensation is always
// allowed, evaporation only while a film is present,
//
//   F = d                                   for d >> eps   (phi = 1)
//   F = g(L) d,  g = L / (L + L_eps)        for d << -eps  (phi = g)
//   F = d + (1 - g) eps softplus(-d / eps)  in general,
//
// with softplus(x) = ln(1 + e^x) and eps = kSwitchWidth c_sat. Since
// softplus(x) - softplus(-x) = x, F is d + (1 - g) (d^- smoothed): it is C-inf
// in d and L, and F >= 0 on a dry wall (L = 0), so the hold-up cannot be
// driven below zero by the switch.

#include <algorithm>
#include <cmath>

namespace adsim::wall_film {

  // Width of the switch relative to the saturated concentration.
  inline constexpr double kSwitchWidth = 1e-3;

  // softplus(x) = ln(1 + e^x), without overflow.
  inline double Softplus(double x) {
    return x > 0.0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x));
  }

  // g(L) = L / (L + L_eps). L is floored at -L_eps / 2: an undershoot below
  // zero (solver tolerance only) keeps the formula finite and makes the
  // evaporation term condense instead, which pushes L back up.
  inline double EvaporationFraction(double L, double L_eps) {
    const double l = std::max(L, -0.5 * L_eps);
    return l / (l + L_eps);
  }

  // F(d, L) [mol/m3]: the switched driving force, d = c_w - c_sat.
  inline double DrivingForce(double d, double L, double L_eps, double eps) {
    const double g = EvaporationFraction(L, L_eps);
    return d + (1.0 - g) * eps * Softplus(-d / eps);
  }

  // phi = F / d (d != 0): 1 for condensation, g for evaporation.
  inline double Switch(double d, double L, double L_eps, double eps) {
    return DrivingForce(d, L, L_eps, eps) / d;
  }

  // Chilton-Colburn mass-transfer coefficient [m/s] from a heat-transfer
  // coefficient h [W/(m2 K)], the gas's volumetric heat capacity rho_cp
  // [J/(m3 K)] and the Lewis number Le [-], times the multiplier f_c.
  inline double MassTransferCoefficient(double h, double rho_cp, double Le, double f_c) {
    if (!(h > 0.0) || !(rho_cp > 0.0) || !(Le > 0.0)) return 0.0;
    return f_c * h / (rho_cp * std::cbrt(Le * Le));
  }

} // namespace adsim::wall_film
