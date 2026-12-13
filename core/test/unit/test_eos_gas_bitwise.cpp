/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The ideal-gas EOS object (equation_of_state.h) against the expressions it
// replaced in the balances and the concentration isotherms, bit for bit on a
// (T, P, y) grid, and its derivatives against central differences of C(T, P).

#include <gtest/gtest.h>

#include "adsim/equations/equation_of_state.h"
#include "adsim/math/constants.h"

#include <bit>
#include <cmath>
#include <cstdint>
#include <string>
#include <type_traits>
#include <vector>

namespace {

  using adsim::IdealGasEOS;

  // Bit pattern of a double: equal patterns are equal results to the last bit.
  std::uint64_t Bits(double x) { return std::bit_cast<std::uint64_t>(x); }

  const std::vector<double>& Temperatures() {
    static const std::vector<double> v = {1e-6, 77.0, 233.15, 298.15, 300.0, 373.15, 412.7, 650.0, 1000.0};
    return v;
  }
  const std::vector<double>& Pressures() {
    static const std::vector<double> v = {1e-6, 1.0, 523.4, 1.0e4, 101325.0, 1.0e5, 3.3e5, 1.5e6, 1.0e7};
    return v;
  }
  const std::vector<double>& Fractions() {
    static const std::vector<double> v = {0.0, 1e-9, 0.0004, 0.1, 0.15, 1.0 / 3.0, 0.85, 0.999, 1.0};
    return v;
  }
  // Generic multiplicands: cell widths, velocities, rates, differences.
  const std::vector<double>& Multiplicands() {
    static const std::vector<double> v = {-3.7e-2, -1e-9, 0.0, 1e-12, 0.0123, 0.085, 1.0, 7.31, 2.5e4};
    return v;
  }

  TEST(EosGasBitwise, ConcentrationsMatchTheOldExpressions) {
    const double R = adsim::constants::kIdealGasConstant;
    for (double T : Temperatures())
      for (double P : Pressures()) {
        // UpdateConcentration, UpdateMolarFlowRate: P / (R T).
        EXPECT_EQ(Bits(IdealGasEOS::Concentration(P, T)), Bits(P / (R * T))) << "T=" << T << " P=" << P;
        for (double y : Fractions()) {
          // The concentration isotherms: P y / (R T).
          EXPECT_EQ(Bits(IdealGasEOS::ConcentrationOf(P, T, y)), Bits(P * y / (R * T)));
          // The condensation c_w: y P / (R T) (the product commutes exactly).
          EXPECT_EQ(Bits(IdealGasEOS::ConcentrationOf(P, T, y)), Bits(y * P / (R * T)));
        }
      }
  }

  TEST(EosGasBitwise, BalanceTermsMatchTheOldExpressions) {
    const double R = adsim::constants::kIdealGasConstant;
    const auto& m = Multiplicands();
    for (double Tc : Temperatures())
      for (double Pc : Pressures())
        for (double x : m) {
          // dP = dx et dP/dt / P and dT = dx et dT/dt / T (overall balance);
          // (y / P) dP/dt and (y / T) dT/dt (component balance).
          EXPECT_EQ(Bits(IdealGasEOS::ApplyDlnCdP(x, Pc, 300.0)), Bits(x / Pc));
          EXPECT_EQ(Bits(IdealGasEOS::ApplyMinusDlnCdT(x, Tc, 1e5)), Bits(x / Tc));
          // The energy balance's work term dV dP/dt et.
          EXPECT_EQ(Bits(IdealGasEOS::ApplyPressureWork(x, Tc, 1e5)), Bits(x));
          for (double dx : {1e-3, 0.0125, 0.3}) {
            // The sources: R T dx S / P.
            EXPECT_EQ(Bits(IdealGasEOS::SourceOverConcentration(Tc, Pc, dx, x)), Bits(R * Tc * dx * x / Pc));
          }
        }
  }

  TEST(EosGasBitwise, FaceFluxesMatchTheOldExpressions) {
    const auto& m = Multiplicands();
    const std::vector<double> T = {233.15, 298.15, 373.15, 650.0};
    const std::vector<double> P = {1.0e4, 101325.0, 3.3e5, 1.5e6};
    for (double Tc : T)
      for (double Pc : P)
        for (double Tf : T)
          for (double Pf : P)
            for (double u : m) {
              // Overall balance: (Tc / Pc) (Pe u_e / Te).
              EXPECT_EQ(Bits(IdealGasEOS::ConvectiveFlux(Pc, Tc, Pf, Tf, u)), Bits((Tc / Pc) * (Pf * u / Tf)));
              for (double y : Fractions()) {
                // Component balance: Tc / Pc (y_e Pe u_e / Te).
                EXPECT_EQ(Bits(IdealGasEOS::ConvectiveFlux(Pc, Tc, Pf, Tf, y, u)), Bits(Tc / Pc * (y * Pf * u / Tf)));
              }
              for (double h : {1e-3, 0.0125}) {
                // Dispersion, one D_ax: ((eb Tc d) / (Pc h)) (Pe / Te dy).
                const double a = 0.41, k = 2.3e-4;
                EXPECT_EQ(Bits(IdealGasEOS::DispersiveFlux(Pc, Tc, Pf, Tf, a, k, h, u)),
                          Bits(((a * Tc * k) / (Pc * h)) * (Pf / Tf * u)));
                // Dispersion, one D_ax per component: (Tc / (Pc h)) (Pe / Te) J.
                EXPECT_EQ(Bits(IdealGasEOS::DispersiveFlux(Pc, Tc, Pf, Tf, h, u)),
                          Bits((Tc / (Pc * h)) * (Pf / Tf) * u));
              }
            }
  }

  // The run's EOS dispatch (WithEquationOfState, FluidEquationOfState) of a
  // gas deck calls IdealGasEOS: the same bits as the old expressions.
  TEST(EosGasBitwise, GasDispatchMatchesTheOldExpressions) {
    const double R = adsim::constants::kIdealGasConstant;
    const adsim::FluidEquationOfState gas{};
    ASSERT_FALSE(gas.liquid);
    for (double T : Temperatures())
      for (double P : Pressures()) {
        EXPECT_EQ(Bits(gas.Concentration(P, T)), Bits(P / (R * T)));
        for (double y : Fractions()) {
          EXPECT_EQ(Bits(gas.ConcentrationOf(P, T, y)), Bits(P * y / (R * T)));
          const double c = adsim::WithEquationOfState(gas, [&](const auto& eos) { return eos.ConcentrationOf(P, T, y); });
          EXPECT_EQ(Bits(c), Bits(P * y / (R * T)));
        }
        for (double x : Multiplicands()) {
          // The real-gas instantiation has its own residual branches (it
          // takes C and C_f from RealGasFields), so these terms exist only
          // for the ideal gas and the liquid.
          const double flux = adsim::WithEquationOfState(gas, [&](const auto& eos) {
            if constexpr (std::decay_t<decltype(eos)>::kRealGas) return std::nan("");
            else return eos.ConvectiveFlux(P, T, 1.01 * P, 0.99 * T, x);
          });
          EXPECT_EQ(Bits(flux), Bits((T / P) * (1.01 * P * x / (0.99 * T))));
          const double src = adsim::WithEquationOfState(gas, [&](const auto& eos) {
            if constexpr (std::decay_t<decltype(eos)>::kRealGas) return std::nan("");
            else return eos.SourceOverConcentration(T, P, 0.0125, x);
          });
          EXPECT_EQ(Bits(src), Bits(R * T * 0.0125 * x / P));
        }
      }
  }

  // The real-gas additions leave the ideal gas's arithmetic unchanged: the
  // composition overloads of FluidEquationOfState (used by the boundaries,
  // the logs and the closures) return the two-argument value without a cubic,
  // Z = 1 and h^R = 0, and a run's EOS of a gas deck is not a real gas.
  TEST(EosGasBitwise, RealGasOverloadsKeepTheIdealGas) {
    const double R = adsim::constants::kIdealGasConstant;
    const adsim::FluidEquationOfState gas{};
    ASSERT_FALSE(gas.real_gas);
    const double y[2] = {0.15, 0.85};
    for (double T : Temperatures())
      for (double P : Pressures()) {
        EXPECT_EQ(Bits(gas.Concentration(P, T, y)), Bits(P / (R * T)));
        EXPECT_EQ(Bits(gas.ConcentrationOf(P, T, 0.15, y)), Bits(P * 0.15 / (R * T)));
        EXPECT_EQ(gas.CompressibilityFactor(P, T, y), 1.0);
        EXPECT_EQ(gas.ResidualEnthalpy(P, T, y), 0.0);
        bool called = false;
        EXPECT_EQ(Bits(gas.ConcentrationFrom(P, T, [&](const std::string&) { called = true; return 1.0; })),
                  Bits(P / (R * T)));
        EXPECT_FALSE(called);
      }
    // The suction volume flow Z_1 R T_1 n / P_1 of the devices with Z_1 = 1
    // (no cubic): the same bits as R T_1 n / P_1.
    for (double T : Temperatures())
      for (double P : Pressures())
        for (double n : Multiplicands()) EXPECT_EQ(Bits(1.0 * R * T * n / P), Bits(R * T * n / P));
  }

  // d ln C / dP, -d ln C / dT and the work coefficient T (d ln v / dT)_P
  // (v = 1 / C) against central differences of C(T, P).
  TEST(EosGasBitwise, DerivativesMatchCentralDifferences) {
    for (double T : {233.15, 298.15, 373.15, 650.0})
      for (double P : {1.0e3, 1.0e5, 1.5e6}) {
        const double C = IdealGasEOS::Concentration(P, T);
        const double hP = 1e-4 * P, hT = 1e-5 * T;
        const double dlnC_dP = (IdealGasEOS::Concentration(P + hP, T) - IdealGasEOS::Concentration(P - hP, T)) / (2 * hP) / C;
        const double dlnC_dT = (IdealGasEOS::Concentration(P, T + hT) - IdealGasEOS::Concentration(P, T - hT)) / (2 * hT) / C;
        const double exact_dP = IdealGasEOS::ApplyDlnCdP(1.0, P, T);
        const double exact_dT = IdealGasEOS::ApplyMinusDlnCdT(1.0, T, P);
        const double work = IdealGasEOS::ApplyPressureWork(1.0, T, P);
        EXPECT_NEAR(dlnC_dP, exact_dP, 1e-8 * std::abs(exact_dP)) << "T=" << T << " P=" << P;
        EXPECT_NEAR(-dlnC_dT, exact_dT, 1e-8 * std::abs(exact_dT)) << "T=" << T << " P=" << P;
        // T (d ln v / dT)_P = -T d ln C / dT.
        EXPECT_NEAR(-T * dlnC_dT, work, 1e-8 * std::abs(work)) << "T=" << T << " P=" << P;
        // c_i = y_i C.
        EXPECT_NEAR(IdealGasEOS::ConcentrationOf(P, T, 0.3), 0.3 * C, 1e-14 * C);
      }
  }

} // namespace
