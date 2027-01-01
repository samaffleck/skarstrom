// Humidity conversions and the saturation curves of water over liquid and over
// ice (objects/humidity.h).

// STL includes
#include <cmath>
#include <limits>

// AdSim includes
#include "adsim/equations/isotherm.h"
#include "adsim/objects/humidity.h"

// GTest includes
#include <gtest/gtest.h>

namespace adsim {
namespace {

  namespace h = humidity;
  using Curve = h::SaturationCurve;

  constexpr double kAtm = 101325.0;
  constexpr double kCelsius = 273.15;
  constexpr double kAirMolarMass = 0.0289647;  // dry air [kg/mol]

  // IAPWS R14-08(2011): the check value of the sublimation equation at 230 K
  // (8.94735e-6 MPa), and the triple point.
  TEST(HumidityTest, IceCurveGivesTheIapwsCheckValues) {
    EXPECT_NEAR(h::SaturationPressure(230.0, Curve::ICE), 8.94735, 5e-6);
    EXPECT_NEAR(h::SaturationPressure(273.16, Curve::ICE), 611.657, 1e-6);
  }

  // IAPWS SR1-86(1992), vapour pressure: 611.657 Pa at 273.16 K, 0.101325 MPa
  // at 373.1243 K, 22.064 MPa at 647.096 K.
  TEST(HumidityTest, LiquidCurveIsTheEngineCurve) {
    for (double T : {205.0, 233.15, 273.16, 298.15, 373.15, 600.0, 647.096})
      EXPECT_DOUBLE_EQ(h::SaturationPressure(T, Curve::LIQUID), SaturationPressure("Water", T)) << T;
    EXPECT_NEAR(h::SaturationPressure(273.16, Curve::LIQUID), 611.657, 2e-4 * 611.657);
    EXPECT_NEAR(h::SaturationPressure(373.1243), 101325.0, 2e-4 * 101325.0);
    EXPECT_NEAR(h::SaturationPressure(647.096), 22.064e6, 1.0);
  }

  TEST(HumidityTest, AutomaticCurveIsContinuousAtTheTriplePoint) {
    const double T_t = h::kTriplePointTemperature;
    EXPECT_DOUBLE_EQ(h::SaturationPressure(T_t), h::SaturationPressure(T_t, Curve::LIQUID));
    EXPECT_DOUBLE_EQ(h::SaturationPressure(T_t - 1e-3), h::SaturationPressure(T_t - 1e-3, Curve::ICE));
    EXPECT_NEAR(h::SaturationPressure(T_t) / h::SaturationPressure(T_t, Curve::ICE), 1.0, 1e-4);
    // The dew or frost point does not jump or go down as the pressure goes up.
    double previous = h::SaturationTemperature(611.0);
    for (double p = 611.0; p < 612.5; p += 0.002) {
      const double T = h::SaturationTemperature(p);
      EXPECT_GE(T, previous) << p;
      EXPECT_LT(T - previous, 1e-3) << p;
      previous = T;
    }
  }

  TEST(HumidityTest, SaturationTemperatureInvertsEachCurve) {
    for (double T : {50.0, 100.0, 193.15, 233.15, 273.15, 273.16})
      EXPECT_NEAR(h::SaturationTemperature(h::SaturationPressure(T, Curve::ICE), Curve::ICE), T, 1e-9) << T;
    for (double T : {h::kLiquidMinTemperature, 233.15, 273.16, 298.15, 500.0, 647.0, 647.096})
      EXPECT_NEAR(h::SaturationTemperature(h::SaturationPressure(T, Curve::LIQUID), Curve::LIQUID), T, 1e-9) << T;
    for (double T : {60.0, 233.15, 273.15, 273.16, 274.0, 400.0})
      EXPECT_NEAR(h::SaturationTemperature(h::SaturationPressure(T)), T, 1e-9) << T;
  }

  TEST(HumidityTest, FrostPointIsAboveTheDewPoint) {
    // A dew point of -40 C over supercooled water is a frost point of -36.4 C,
    // and a frost point of -40 C is a dew point of -43.8 C.
    const double y_dew = h::MoleFractionFromDewPoint(233.15, kAtm);
    EXPECT_NEAR(h::FrostPoint(y_dew, kAtm) - 233.15, 3.56, 0.05);
    const double y_frost = h::MoleFractionFromFrostPoint(233.15, kAtm);
    EXPECT_NEAR(h::DewPoint(y_frost, kAtm) - 233.15, -3.79, 0.05);
    EXPECT_NEAR(h::Ppmv(y_frost), 126.7, 0.1);
    EXPECT_DOUBLE_EQ(h::DewOrFrostPoint(y_frost, kAtm), h::FrostPoint(y_frost, kAtm));
    // Above the triple point the automatic curve is the dew point.
    EXPECT_DOUBLE_EQ(h::DewOrFrostPoint(0.02, kAtm), h::DewPoint(0.02, kAtm));
  }

  TEST(HumidityTest, RoundTrips) {
    for (double P : {kAtm, 7e5}) {
      for (double y : {1e-6, 1e-4, 5e-3}) {
        const double tol = 1e-10 * y;
        for (Curve c : {Curve::AUTOMATIC, Curve::LIQUID, Curve::ICE}) {
          const double T = h::DewOrFrostPoint(y, P, c);
          if (std::isnan(T)) continue;  // not on this curve (EdgesOfTheCurves)
          EXPECT_NEAR(h::MoleFractionFromDewOrFrostPoint(T, P, c), y, tol);
        }
        EXPECT_FALSE(std::isnan(h::DewOrFrostPoint(y, P)));
        EXPECT_NEAR(h::MoleFractionFromRelativeHumidity(h::RelativeHumidity(y, 308.15, P), 308.15, P), y, tol);
        EXPECT_NEAR(h::MoleFractionFromPpmv(h::Ppmv(y)), y, tol);
        EXPECT_NEAR(h::MoleFractionFromGramsPerKgDryGas(h::GramsPerKgDryGas(y, kAirMolarMass), kAirMolarMass), y, tol);
      }
    }
    // A saturated gas and pure water stay valid through a round trip.
    for (double T = 280.0; T < 373.0; T += 0.7) {
      const double y = h::MoleFractionFromRelativeHumidity(1.0, T, kAtm);
      EXPECT_NEAR(h::MoleFractionFromRelativeHumidity(h::RelativeHumidity(y, T, kAtm), T, kAtm), y, 1e-12) << T;
      const double P = h::SaturationPressure(T);
      EXPECT_NEAR(h::MoleFractionFromDewPoint(h::DewPoint(1.0, P), P), 1.0, 1e-12) << T;
    }
  }

  TEST(HumidityTest, KnownValues) {
    // Air at 25 C, 1 atm and 50 % relative humidity: 1.56 mol% water, a dew
    // point of 13.9 C and 9.9 g/kg.
    const double y = h::MoleFractionFromRelativeHumidity(0.5, kCelsius + 25.0, kAtm);
    EXPECT_NEAR(y, 0.01564, 2e-5);
    EXPECT_NEAR(h::DewPoint(y, kAtm) - kCelsius, 13.9, 0.1);
    EXPECT_NEAR(h::GramsPerKgDryGas(y, kAirMolarMass), 9.88, 0.02);
    // Compression at constant y raises the dew point.
    EXPECT_GT(h::DewPoint(y, 7e5), h::DewPoint(y, kAtm) + 25.0);
    // Below 0 C the relative humidity over ice is above that over water.
    EXPECT_GT(h::RelativeHumidity(1e-4, 250.0, kAtm, Curve::ICE), h::RelativeHumidity(1e-4, 250.0, kAtm));
    // A supersaturated gas gives its value.
    EXPECT_NEAR(h::RelativeHumidity(2.0 * y, kCelsius + 25.0, kAtm), 1.0, 1e-12);
    EXPECT_GT(h::RelativeHumidity(0.05, kCelsius + 25.0, kAtm), 1.5);
  }

  TEST(HumidityTest, EdgesOfTheCurves) {
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    // Temperature: above critical, ice above the triple point, below each floor.
    EXPECT_TRUE(std::isnan(h::SaturationPressure(647.2)));
    EXPECT_TRUE(std::isnan(h::SaturationPressure(274.0, Curve::ICE)));
    EXPECT_TRUE(std::isnan(h::SaturationPressure(49.9)));
    EXPECT_TRUE(std::isnan(h::SaturationPressure(204.0, Curve::LIQUID)));
    for (double T : {0.0, -10.0, inf, nan}) EXPECT_TRUE(std::isnan(h::SaturationPressure(T))) << T;
    for (double p : {0.0, -1.0, 23e6, inf, nan}) EXPECT_TRUE(std::isnan(h::SaturationTemperature(p))) << p;
    // No frost point for a gas that is wetter than the triple point, and no
    // dew point below the floor of the liquid curve.
    EXPECT_TRUE(std::isnan(h::FrostPoint(0.02, kAtm)));
    EXPECT_TRUE(std::isnan(h::DewPoint(1e-6, kAtm)));
    EXPECT_FALSE(std::isnan(h::FrostPoint(1e-6, kAtm)));
    EXPECT_TRUE(std::isnan(h::DewOrFrostPoint(0.0, kAtm)));  // dry gas
  }

  TEST(HumidityTest, ImpossibleInputsGiveNaN) {
    const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_TRUE(std::isnan(h::MoleFractionFromRelativeHumidity(1.01, 298.15, kAtm)));
    EXPECT_TRUE(std::isnan(h::MoleFractionFromRelativeHumidity(-0.1, 298.15, kAtm)));
    EXPECT_TRUE(std::isnan(h::MoleFractionFromRelativeHumidity(0.5, 700.0, kAtm)));
    // Above the boiling point a relative humidity is possible while p_w <= P.
    EXPECT_NEAR(h::MoleFractionFromRelativeHumidity(0.1, 400.0, kAtm), 0.1 * h::SaturationPressure(400.0) / kAtm, 1e-12);
    EXPECT_TRUE(std::isnan(h::MoleFractionFromRelativeHumidity(0.9, 400.0, kAtm)));
    // A dew point above the boiling point at the stated pressure.
    EXPECT_TRUE(std::isnan(h::MoleFractionFromDewPoint(380.0, kAtm)));
    EXPECT_FALSE(std::isnan(h::MoleFractionFromDewPoint(380.0, 2.0 * kAtm)));
    EXPECT_TRUE(std::isnan(h::MoleFractionFromFrostPoint(280.0, kAtm)));
    for (double P : {0.0, -1.0, inf, nan}) {
      EXPECT_TRUE(std::isnan(h::MoleFractionFromDewPoint(280.0, P))) << P;
      EXPECT_TRUE(std::isnan(h::MoleFractionFromRelativeHumidity(0.5, 280.0, P))) << P;
      EXPECT_TRUE(std::isnan(h::RelativeHumidity(0.01, 280.0, P))) << P;
      EXPECT_TRUE(std::isnan(h::DewPoint(0.01, P))) << P;
    }
    for (double y : {-1e-3, 1.01, nan}) {
      EXPECT_TRUE(std::isnan(h::RelativeHumidity(y, 298.15, kAtm))) << y;
      EXPECT_TRUE(std::isnan(h::DewPoint(y, kAtm))) << y;
      EXPECT_TRUE(std::isnan(h::Ppmv(y))) << y;
      EXPECT_TRUE(std::isnan(h::GramsPerKgDryGas(y, kAirMolarMass))) << y;
    }
    EXPECT_TRUE(std::isnan(h::MoleFractionFromPpmv(1.1e6)));
    EXPECT_TRUE(std::isnan(h::GramsPerKgDryGas(1.0, kAirMolarMass)));  // no dry gas
    EXPECT_TRUE(std::isnan(h::GramsPerKgDryGas(0.01, 0.0)));
    EXPECT_TRUE(std::isnan(h::MoleFractionFromGramsPerKgDryGas(-1.0, kAirMolarMass)));
    EXPECT_DOUBLE_EQ(h::MoleFractionFromRelativeHumidity(0.0, 298.15, kAtm), 0.0);
  }

}  // namespace
}  // namespace adsim
