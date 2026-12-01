/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The liquid valve law (Valve::LIQUID_ISA) and the liquid pump (LiquidPump):
//   * the ISA flow by hand at 1, 10 and 100 kPa;
//   * the smoothed square root: continuous through 0 with the slope
//     delta^(-1/2) without a check valve, and C1 with a zero slope and no
//     reverse flow with one;
//   * a valve saved before the law existed (version 2) loads as LINEAR;
//   * the pump power W = Q dp / eta by hand, and 0 without a pressure rise.

#include <cmath>
#include <memory>
#include <sstream>
#include <string>

#include <cereal/archives/json.hpp>
#include <gtest/gtest.h>

#include "../src/pch.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/equations/equation_of_state.h"
#include "adsim/objects/compressor.h"
#include "adsim/objects/valve.h"

namespace adsim {

  namespace {
    // A water-like liquid EOS.
    FluidEquationOfState Water() {
      FluidEquationOfState eos;
      eos.liquid = true;
      eos.liquid_eos.v0 = 1.8068e-5;
      eos.liquid_eos.T0 = 298.15;
      eos.liquid_eos.P0 = 1e5;
      eos.liquid_eos.aP = 2.57e-4;
      eos.liquid_eos.bT = 4.52e-10;
      return eos;
    }
    constexpr double kM = 0.018015;  // [kg/mol]
    constexpr double kT = 298.15;    // [K]

    Valve LiquidValve(double cv) {
      Valve v;
      v.law_ = ValveLaw::LIQUID_ISA;
      v.cv_ = cv;
      return v;
    }
  }  // namespace

  // Q = N cv sqrt(dp / (SG p_u)), n = Q C at the upstream state, against a
  // hand calculation in US units: gpm = cv sqrt(dp_psi / SG).
  TEST(LiquidValveLaw, IsaFlowByHand) {
    const auto eos = Water();
    const double cv = 2.5;
    const Valve valve = LiquidValve(cv);
    const double P_down = 1.2e5;
    for (double dp : {1e3, 1e4, 1e5}) {
      const double P_up = P_down + dp;
      const double C = 1.0 / (eos.liquid_eos.v0 * (1.0 + eos.liquid_eos.aP * (kT - eos.liquid_eos.T0) -
                                                    eos.liquid_eos.bT * (P_up - eos.liquid_eos.P0)));
      const double sg = C * kM / 999.0;
      const double gpm = cv * std::sqrt((dp / 6894.757293168) / sg);
      const double expected = gpm * 3.785411784e-3 / 60.0 * C;  // [mol/s]
      const double n = valve.GetLiquidMolarFlowRate(P_up, P_down, kT, kM, eos, false);
      EXPECT_NEAR(n / expected, 1.0, 1e-4) << "dp = " << dp;
      // A check valve passes the same flow beyond its band.
      EXPECT_NEAR(valve.GetLiquidMolarFlowRate(P_up, P_down, kT, kM, eos, true) / expected, 1.0, 1e-4);
      // Through the law dispatch, and reverse flow (sign) without a check valve.
      EXPECT_EQ(valve.GetFlow(P_up, P_down, kM, kT, 0.0, eos, false), n);
      EXPECT_LT(valve.GetLiquidMolarFlowRate(P_down, P_up, kT, kM, eos, false), 0.0);
    }
    // The linear law is unchanged by the dispatch.
    Valve linear;
    linear.cv_ = cv;
    EXPECT_EQ(linear.GetFlow(2e5, 1e5, kM, kT, 1000.0, eos, false), linear.GetMolarFlowRate(2e5, 1e5, kM, kT, 1000.0));
  }

  // f(g) = g / (g^2 + d^2)^(1/4): sign(g) sqrt|g| far from 0.
  TEST(LiquidValveLaw, SmoothedRootMatchesTheSquareRootAwayFromZero) {
    const double d = Valve::kCheckValveBand;
    for (double g : {100.0 * d, 1e3, 1e5}) {
      EXPECT_NEAR(Valve::IsaPressureFactor(g) / std::sqrt(g), 1.0, 3e-5) << g;
      EXPECT_EQ(Valve::IsaPressureFactor(-g), -Valve::IsaPressureFactor(g));
    }
    EXPECT_EQ(Valve::IsaPressureFactor(0.0), 0.0);
  }

  // Without a check valve the flow is odd and smooth through dp = 0 with the
  // finite slope N cv C / sqrt(SG p_u) / sqrt(delta).
  TEST(LiquidValveLaw, ContinuousWithAFiniteSlopeThroughZero) {
    const auto eos = Water();
    const Valve valve = LiquidValve(1.0);
    const double P = 1.5e5;
    auto n = [&](double dp) { return valve.GetLiquidMolarFlowRate(P + dp, P, kT, kM, eos, false); };
    const double C = eos.Concentration(P, kT);
    const double slope0 =
        Valve::kIsaFlowUnit * 1.0 * C / std::sqrt(C * kM / Valve::kIsaReferenceDensity * Valve::kIsaPressureUnit) /
        std::sqrt(Valve::kCheckValveBand);
    const double h = 1e-4;
    EXPECT_NEAR((n(h) - n(-h)) / (2.0 * h) / slope0, 1.0, 1e-5);
    EXPECT_NEAR(n(1e-9), -n(-1e-9), 1e-20);
    // Continuous slope on a grid across the band.
    for (double x : {-20.0, -10.0, -1.0, 0.0, 1.0, 10.0, 20.0}) {
      const double left = (n(x) - n(x - h)) / h;
      const double right = (n(x + h) - n(x)) / h;
      EXPECT_NEAR(left, right, 1e-3 * std::abs(right) + 1e-12) << "dp = " << x;
    }
  }

  // With a check valve: no flow for dp <= 0, a zero slope at 0 from both
  // sides, and a continuous slope across the band edge.
  TEST(LiquidValveLaw, CheckValveIsZeroBackwardsAndC1) {
    const auto eos = Water();
    const Valve valve = LiquidValve(1.0);
    const double P = 1.5e5;
    auto n = [&](double dp) { return valve.GetLiquidMolarFlowRate(P + dp, P, kT, kM, eos, true); };
    for (double dp : {0.0, -1e-9, -1.0, -5.0, -1e3, -1e5}) EXPECT_EQ(n(dp), 0.0) << dp;
    const double h = 1e-6;
    const double scale = (n(Valve::kCheckValveBand) - n(0.0)) / Valve::kCheckValveBand;  // a typical slope
    EXPECT_NEAR((n(h) - n(0.0)) / h, 0.0, 1e-3 * scale);
    EXPECT_NEAR((n(0.0) - n(-h)) / h, 0.0, 1e-12);
    const double b = Valve::kCheckValveBand;
    EXPECT_NEAR((n(b) - n(b - h)) / h, (n(b + h) - n(b)) / h, 1e-4 * scale);
    // Monotonic through the band.
    double previous = 0.0;
    for (int k = 1; k <= 200; ++k) {
      const double v = n(2.0 * b * k / 200.0);
      EXPECT_GE(v, previous);
      previous = v;
    }
  }

  // A valve of version 2 (before the law) loads as LINEAR, whatever the
  // object held before; version 3 keeps the law.
  TEST(LiquidValveLaw, VersionTwoValvesLoadAsLinear) {
    Valve saved = LiquidValve(3.0);
    std::stringstream ss;
    {
      cereal::JSONOutputArchive ar(ss);
      ar(cereal::make_nvp("valve", saved));
    }
    std::string json = ss.str();
    {
      Valve loaded;
      std::stringstream in(json);
      cereal::JSONInputArchive ar(in);
      ar(cereal::make_nvp("valve", loaded));
      EXPECT_EQ(loaded.law_, ValveLaw::LIQUID_ISA);
      EXPECT_EQ(loaded.cv_.Get(), 3.0);
    }
    const auto version = json.find("\"cereal_class_version\": 3");
    ASSERT_NE(version, std::string::npos) << json;
    json.replace(version, std::string("\"cereal_class_version\": 3").size(), "\"cereal_class_version\": 2");
    Valve loaded = LiquidValve(1.0);
    std::stringstream in(json);
    cereal::JSONInputArchive ar(in);
    ar(cereal::make_nvp("valve", loaded));
    EXPECT_EQ(loaded.law_, ValveLaw::LINEAR);
    EXPECT_EQ(loaded.cv_.Get(), 3.0);
  }

  // ---- the liquid pump ------------------------------------------------------

  // W = |n| v(T_in, P_in) (P_out - P_in) / eta, both sides of the bed.
  TEST(LiquidPump, PowerByHand) {
    const auto eos = Water();
    LiquidPump pump;
    pump.use_pump_ = true;
    pump.suction_pressure_ = 1.0e5;
    pump.discharge_pressure_ = 3.0e5;
    static_cast<ConstantPumpEfficiencyModel*>(pump.efficiency_model_.get())->efficiency_ = 0.6;
    const double n = 5.0;  // [mol/s]

    // An inlet: the pump feeds the bed at 2.5 bar from 1 bar.
    pump.BindRun(eos, true);
    const double v_in = eos.liquid_eos.MolarVolume(1.0e5, kT);
    EXPECT_NEAR(pump.CalculatePower(2.5e5, n, kT) / (n * v_in * 1.5e5 / 0.6), 1.0, 1e-14);
    EXPECT_EQ(pump.CalculatePower(2.5e5, -n, kT), pump.CalculatePower(2.5e5, n, kT));  // |n|
    // An outlet: the pump draws from the bed at 1.2 bar to 3 bar.
    pump.BindRun(eos, false);
    const double v_bed = eos.liquid_eos.MolarVolume(1.2e5, kT);
    EXPECT_NEAR(pump.CalculatePower(1.2e5, n, kT) / (n * v_bed * 1.8e5 / 0.6), 1.0, 1e-14);
    // The outlet temperature is the inlet's (no viscous heating in v1).
    EXPECT_EQ(pump.CalculateOutletTemperature(2e5, 301.0), 301.0);
    // Off: no power.
    pump.use_pump_ = false;
    EXPECT_EQ(pump.CalculatePower(1.2e5, n, kT), 0.0);
  }

  // No power without a pressure rise; C1 through the start of the rise.
  TEST(LiquidPump, NoPowerWithoutAPressureRise) {
    const auto eos = Water();
    LiquidPump pump;
    pump.use_pump_ = true;
    pump.suction_pressure_ = 2.0e5;
    pump.BindRun(eos, true);
    for (double P_bed : {2.0e5, 2.0e5 - 1.0, 1.0e5}) EXPECT_EQ(pump.CalculatePower(P_bed, 3.0, kT), 0.0) << P_bed;
    const double h = 1e-6;
    EXPECT_NEAR((pump.CalculatePower(2.0e5 + h, 3.0, kT) - pump.CalculatePower(2.0e5, 3.0, kT)) / h, 0.0, 1e-9);
    EXPECT_GT(pump.CalculatePower(2.0e5 + 100.0, 3.0, kT), 0.0);
  }

  // The kind, the polymorphic round trip, the checks and the direction helper.
  TEST(LiquidPump, KindSaveLoadAndChecks) {
    auto pump = CreatePump(PumpType::LIQUID_PUMP);
    ASSERT_NE(pump, nullptr);
    EXPECT_EQ(pump->GetType(), PumpType::LIQUID_PUMP);
    pump->use_pump_ = true;
    pump->poly_index_ = 1.0;  // not used by a liquid pump: no polytropic check
    std::string error;
    EXPECT_TRUE(pump->PerformChecks(error)) << error;
    static_cast<LiquidPump*>(pump.get())->discharge_pressure_ = 4e5;

    std::stringstream ss;
    {
      cereal::JSONOutputArchive ar(ss);
      ar(cereal::make_nvp("pump", pump));
    }
    std::unique_ptr<IPump> loaded;
    {
      cereal::JSONInputArchive ar(ss);
      ar(cereal::make_nvp("pump", loaded));
    }
    ASSERT_NE(loaded, nullptr);
    EXPECT_EQ(loaded->GetType(), PumpType::LIQUID_PUMP);
    EXPECT_EQ(static_cast<LiquidPump*>(loaded.get())->discharge_pressure_.Get(), 4e5);

    // A liquid pump serves both directions: the direction helper keeps it.
    EXPECT_FALSE(EnsurePumpMatchesDirection(loaded, BoundaryDirection::OUTLET));
    EXPECT_FALSE(EnsurePumpMatchesDirection(loaded, BoundaryDirection::INLET));
    EXPECT_EQ(loaded->GetType(), PumpType::LIQUID_PUMP);
  }

} // namespace adsim
