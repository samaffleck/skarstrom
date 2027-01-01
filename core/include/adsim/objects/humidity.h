/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// ---------------------------------------------------------------------------
// Humidity: conversions between the mole fraction of water in a gas and the
// units of gas drying (relative humidity, dew point, frost point, ppmv, g of
// water per kg of dry gas). Pure functions of water only. The solver does not
// call them: the condensation models keep the liquid curve at all temperatures
// (SaturationPressure, equations/isotherm.h).
//
// The gas is an ideal gas: the partial pressure of water is y P, and the
// saturation pressure is that of pure water (no enhancement factor).
//
// Units: T [K], P and p [Pa], y [mol/mol of wet gas], relative humidity [-]
// (a fraction, not %).
//
// Errors: a function returns NaN for an input that has no answer. It does not
// throw and does not clamp.
// ---------------------------------------------------------------------------

namespace adsim::humidity {

  // Triple point of water (IAPWS R14-08(2011)).
  inline constexpr double kTriplePointTemperature = 273.16;  // [K]
  inline constexpr double kTriplePointPressure = 611.657;    // [Pa]
  // Lower limit of the sublimation equation [K].
  inline constexpr double kIceMinTemperature = 50.0;
  // Lower limit of the liquid curve [K]: 0.75 times the triple point, where
  // adsim::SaturationPressure starts to hold its value constant.
  inline constexpr double kLiquidMinTemperature = 0.75 * kTriplePointTemperature;

  enum class SaturationCurve {
    AUTOMATIC,  // liquid at and above the triple point, ice below it
    LIQUID,     // liquid water; below the triple point, supercooled water
    ICE         // ice; no value above the triple point
  };

  // Saturation pressure [Pa] of water at T [K].
  //   LIQUID  the vapour-pressure curve of adsim::SaturationPressure("Water", T),
  //           for kLiquidMinTemperature <= T <= T_critical (647.096 K).
  //   ICE     the IAPWS sublimation equation (Wagner, Riethmann, Feistel and
  //           Harvey, J. Phys. Chem. Ref. Data 40 (2011) 043103,
  //           doi:10.1063/1.3657937), for 50 K <= T <= 273.16 K.
  // NaN outside the range of the curve.
  double SaturationPressure(double T, SaturationCurve curve = SaturationCurve::AUTOMATIC);

  // The inverse: the temperature [K] at which the saturation pressure is p
  // [Pa]. NaN outside the range of the curve (also for p <= 0). AUTOMATIC is
  // continuous: the two curves differ by 0.007 % at the triple point, and a
  // pressure between them gives the triple point temperature.
  double SaturationTemperature(double p, SaturationCurve curve = SaturationCurve::AUTOMATIC);

  // Relative humidity y P / p_sat(T). The default is relative to liquid water,
  // also below the triple point (the meteorological convention, and the
  // relative humidity that the isotherms use). A result above 1 is a
  // supersaturated gas. NaN if y is not in [0, 1] or T is not on the curve.
  double RelativeHumidity(double y, double T, double P, SaturationCurve curve = SaturationCurve::LIQUID);
  // NaN also if the relative humidity is not in [0, 1], or if it needs a mole
  // fraction above 1 (T above the boiling point at P).
  double MoleFractionFromRelativeHumidity(double relative_humidity, double T, double P,
                                          SaturationCurve curve = SaturationCurve::LIQUID);

  // Dew or frost point [K] at the pressure P: the temperature at which the gas
  // is saturated when it is cooled at P. DewPoint is over liquid (supercooled)
  // water at all temperatures, FrostPoint is over ice (NaN above the triple
  // point), and DewOrFrostPoint takes the curve.
  double DewOrFrostPoint(double y, double P, SaturationCurve curve = SaturationCurve::AUTOMATIC);
  double DewPoint(double y, double P);
  double FrostPoint(double y, double P);
  // The mole fraction of water from a dew or frost point T [K] at the pressure
  // P. NaN also for a dew point above the boiling point at P.
  double MoleFractionFromDewOrFrostPoint(double T, double P, SaturationCurve curve = SaturationCurve::AUTOMATIC);
  double MoleFractionFromDewPoint(double T, double P);
  double MoleFractionFromFrostPoint(double T, double P);

  // Parts per million by volume of the wet gas: 1e6 y. NaN if y is not in [0, 1].
  double Ppmv(double y);
  double MoleFractionFromPpmv(double ppmv);

  // g of water per kg of dry gas: 1000 y M_w / ((1 - y) M_dry). M_dry [kg/mol]
  // is the mean molar mass of the gas without its water. NaN if y is not in
  // [0, 1) or M_dry is not positive.
  double GramsPerKgDryGas(double y, double dry_gas_molar_mass);
  double MoleFractionFromGramsPerKgDryGas(double grams_per_kg, double dry_gas_molar_mass);

} // namespace adsim::humidity
