/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#include "adsim/objects/humidity.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "adsim/objects/component_properties.h"

namespace adsim::humidity {

  namespace {

    constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
    // Round-off allowance on the limits y = 1 and relative humidity = 1, so
    // that a saturated gas survives a round trip.
    constexpr double kRoundOff = 1e-12;

    const ComponentProperties& Water() {
      static const ComponentProperties& water = *FindComponentProperties("Water");
      return water;
    }

    double LiquidPressure(double T) { return Water().p_sat.Evaluate(T); }

    // IAPWS R14-08(2011), Eq. (6):
    //   ln(p / p_t) = theta^-1 sum a_i theta^b_i, theta = T / T_t.
    double IcePressure(double T) {
      constexpr std::array<double, 3> a{-0.212144006e2, 0.273203819e2, -0.610598130e1};
      constexpr std::array<double, 3> b{0.333333333e-2, 0.120666667e1, 0.170333333e1};
      const double theta = T / kTriplePointTemperature;
      double sum = 0.0;
      for (std::size_t i = 0; i < a.size(); ++i) sum += a[i] * std::pow(theta, b[i]);
      return kTriplePointPressure * std::exp(sum / theta);
    }

    // The root of f(T) = p on [lo, hi], where f increases. Bisection to the
    // last bit of T; NaN when p is outside [f(lo), f(hi)].
    template <class F>
    double Invert(F f, double p, double lo, double hi) {
      if (!(p >= f(lo) && p <= f(hi))) return kNaN;
      for (;;) {
        const double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) return hi;
        (f(mid) < p ? lo : hi) = mid;
      }
    }

    bool IsPressure(double P) { return P > 0.0 && std::isfinite(P); }

    // y, or NaN when it is not a mole fraction.
    double Checked(double y) { return y >= 0.0 && y <= 1.0 + kRoundOff ? std::min(y, 1.0) : kNaN; }

  }  // namespace

  double SaturationPressure(double T, SaturationCurve curve) {
    if (curve == SaturationCurve::AUTOMATIC)
      curve = T >= kTriplePointTemperature ? SaturationCurve::LIQUID : SaturationCurve::ICE;
    if (curve == SaturationCurve::ICE)
      return T >= kIceMinTemperature && T <= kTriplePointTemperature ? IcePressure(T) : kNaN;
    return T >= kLiquidMinTemperature && T <= Water().T_critical ? LiquidPressure(T) : kNaN;
  }

  double SaturationTemperature(double p, SaturationCurve curve) {
    if (curve == SaturationCurve::AUTOMATIC) {
      if (p > kTriplePointPressure && p < LiquidPressure(kTriplePointTemperature)) return kTriplePointTemperature;
      curve = p > kTriplePointPressure ? SaturationCurve::LIQUID : SaturationCurve::ICE;
    }
    if (curve == SaturationCurve::ICE)
      return Invert(IcePressure, p, kIceMinTemperature, kTriplePointTemperature);
    return Invert(LiquidPressure, p, kLiquidMinTemperature, Water().T_critical);
  }

  double RelativeHumidity(double y, double T, double P, SaturationCurve curve) {
    if (!IsPressure(P)) return kNaN;
    return Checked(y) * P / SaturationPressure(T, curve);
  }

  double MoleFractionFromRelativeHumidity(double relative_humidity, double T, double P, SaturationCurve curve) {
    if (!IsPressure(P) || !(relative_humidity >= 0.0 && relative_humidity <= 1.0 + kRoundOff)) return kNaN;
    return Checked(std::min(relative_humidity, 1.0) * SaturationPressure(T, curve) / P);
  }

  double DewOrFrostPoint(double y, double P, SaturationCurve curve) {
    if (!IsPressure(P)) return kNaN;
    return SaturationTemperature(Checked(y) * P, curve);
  }
  double DewPoint(double y, double P) { return DewOrFrostPoint(y, P, SaturationCurve::LIQUID); }
  double FrostPoint(double y, double P) { return DewOrFrostPoint(y, P, SaturationCurve::ICE); }

  double MoleFractionFromDewOrFrostPoint(double T, double P, SaturationCurve curve) {
    if (!IsPressure(P)) return kNaN;
    return Checked(SaturationPressure(T, curve) / P);
  }
  double MoleFractionFromDewPoint(double T, double P) {
    return MoleFractionFromDewOrFrostPoint(T, P, SaturationCurve::LIQUID);
  }
  double MoleFractionFromFrostPoint(double T, double P) {
    return MoleFractionFromDewOrFrostPoint(T, P, SaturationCurve::ICE);
  }

  double Ppmv(double y) { return 1e6 * Checked(y); }
  double MoleFractionFromPpmv(double ppmv) { return Checked(1e-6 * ppmv); }

  double GramsPerKgDryGas(double y, double dry_gas_molar_mass) {
    if (!(y >= 0.0 && y < 1.0) || !(dry_gas_molar_mass > 0.0)) return kNaN;
    return 1e3 * y * Water().molar_mass / ((1.0 - y) * dry_gas_molar_mass);
  }
  double MoleFractionFromGramsPerKgDryGas(double grams_per_kg, double dry_gas_molar_mass) {
    if (!(grams_per_kg >= 0.0) || !std::isfinite(grams_per_kg) || !(dry_gas_molar_mass > 0.0)) return kNaN;
    // Moles of water per mole of dry gas.
    const double ratio = 1e-3 * grams_per_kg * dry_gas_molar_mass / Water().molar_mass;
    return ratio / (1.0 + ratio);
  }

} // namespace adsim::humidity
