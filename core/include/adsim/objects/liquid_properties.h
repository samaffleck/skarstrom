/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <string_view>

#include "adsim/objects/component_properties.h"
#include "adsim/objects/liquid_properties.gen.h"

// ---------------------------------------------------------------------------
// Latent heat of vaporisation and saturated-liquid properties.
//
// The latent heat comes from the vapour-pressure ancillary of
// component_properties.h. The liquid data (liquid_properties.gen.h, generated
// by scripts/gen_liquid_properties.py) hold the fits of each component that has
// a saturation curve. No solver path calls this code yet.
// ---------------------------------------------------------------------------

namespace adsim {

  // d ln p_sat / dT [1/K] of the vapour-pressure ancillary (analytic). 0 at
  // T >= T_c and below 0.75 T_triple, where SaturationPressure holds p_sat
  // constant. NaN without an ancillary or for T <= 0.
  inline double DLogSaturationPressureDT(const ComponentProperties& c, double T) {
    const VaporPressureAncillary& a = c.p_sat;
    if (!a.valid || !(T > 0.0)) return std::numeric_limits<double>::quiet_NaN();
    if (T >= c.T_critical || T < 0.75 * c.T_triple) return 0.0;
    const double theta = 1.0 - T / a.T_r;
    if (!(theta > 0.0)) return 0.0;
    double sum = 0.0, dsum = 0.0;  // S and dS/dT
    for (std::size_t i = 0; i < a.terms; ++i) {
      sum += a.n[i] * std::pow(theta, a.t[i]);
      dsum += -a.n[i] * a.t[i] * std::pow(theta, a.t[i] - 1.0) / a.T_r;
    }
    if (!a.using_tau_r) return dsum;
    return (a.T_r / T) * dsum - (a.T_r / (T * T)) * sum;
  }

  // Latent heat of vaporisation [J/mol]: R T^2 d ln p_sat / dT, ideal-gas
  // Clausius-Clapeyron on the curve the equilibrium uses (consistent with it
  // by construction). NaN without an ancillary.
  inline double LatentHeatOfVaporisation(const ComponentProperties& c, double T) {
    constexpr double R = 8.31446261815324;  // [J/(mol K)]
    return R * T * T * DLogSaturationPressureDT(c, T);
  }

  // The liquid data of `name`, or null (no saturation curve, or a liquid
  // window narrower than the generator's minimum).
  inline const LiquidProperties* FindLiquidProperties(std::string_view name) {
    for (const auto& l : kLiquidProperties)
      if (l.name == name) return &l;
    return nullptr;
  }

  namespace liquid_detail {
    inline double Clamp(const LiquidProperties& l, double T) { return std::clamp(T, l.T_lo, l.T_hi); }
    template <std::size_t N>
    double Poly(const std::array<double, N>& c, const LiquidProperties& l, double T) {
      const double x = 2.0 * (Clamp(l, T) - l.T_lo) / (l.T_hi - l.T_lo) - 1.0;
      double v = 0.0;
      for (std::size_t i = N; i-- > 0;) v = v * x + c[i];
      return v;
    }
    // S = sum n_i theta^t_i and dS/dT of the rhoL ancillary.
    inline void DensitySum(const LiquidDensityAncillary& r, double T, double& s, double& ds) {
      const double theta = 1.0 - T / r.T_r;
      s = 0.0;
      ds = 0.0;
      for (std::size_t i = 0; i < r.terms; ++i) {
        s += r.n[i] * std::pow(theta, r.t[i]);
        ds += -r.n[i] * r.t[i] * std::pow(theta, r.t[i] - 1.0) / r.T_r;
      }
    }
  } // namespace liquid_detail

  // Saturated-liquid molar density [mol/m3] (rhoL ancillary), T clamped to the window.
  inline double LiquidMolarDensitySat(const LiquidProperties& l, double T) {
    double s, ds;
    liquid_detail::DensitySum(l.rho, liquid_detail::Clamp(l, T), s, ds);
    return l.rho.reducing_value * (1.0 + s);
  }

  // Isothermal compressibility [1/Pa] of the liquid (fit to the saturated
  // liquid; ln beta_T is the fitted polynomial).
  inline double LiquidCompressibility(const LiquidProperties& l, double T) {
    return std::exp(liquid_detail::Poly(l.beta, l, T));
  }

  // Molar volume [m3/mol] at p [Pa], T [K]: the saturated volume corrected for
  // the pressure above the saturation pressure with a constant beta_T:
  // v = v_sat exp(-beta_T (p - p_sat)).
  inline double LiquidMolarVolume(const LiquidProperties& l, double p, double T) {
    const double Tc = liquid_detail::Clamp(l, T);
    const ComponentProperties* c = FindComponentProperties(l.name);
    const double psat = c ? c->p_sat.Evaluate(Tc) : p;
    return std::exp(-LiquidCompressibility(l, T) * (p - psat)) / LiquidMolarDensitySat(l, T);
  }

  // Isobaric expansivity -d ln rho / dT [1/K]: a fit to CoolProp's value at
  // saturation (ln alpha_P is the fitted polynomial), not the derivative of the
  // rhoL ancillary. Water has its density maximum at 277 K, where alpha_P is
  // zero: the fit is scored only where alpha_P >= 2 % of its maximum (water:
  // T >= 283.5 K; see max_rel_error[5]) and stays positive below that. p is
  // not used.
  inline double LiquidExpansivity(const LiquidProperties& l, double /*p*/, double T) {
    return std::exp(liquid_detail::Poly(l.alpha, l, T));
  }

  // Isobaric heat capacity [J/(mol K)].
  inline double LiquidHeatCapacity(const LiquidProperties& l, double T) { return liquid_detail::Poly(l.cp, l, T); }

  // Dynamic viscosity [Pa s].
  inline double LiquidViscosity(const LiquidProperties& l, double T) {
    return std::exp(l.vogel[0] + l.vogel[1] / (liquid_detail::Clamp(l, T) - l.vogel[2]));
  }

  // Thermal conductivity [W/(m K)].
  inline double LiquidThermalConductivity(const LiquidProperties& l, double T) {
    return liquid_detail::Poly(l.k, l, T);
  }

} // namespace adsim
