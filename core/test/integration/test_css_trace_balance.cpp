/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The per-component CSS mass balance (CSSMethod::MASS_BALANCE_COMPONENT) on a
// liquid deck with a trace solute. A user component (PFOA) with a linear Henry
// isotherm is fed at 1 ng/L into a water-filled bed, then rinsed out
// counter-current with clean water (the deck of test_css_trace_weights.cpp and
// test_trace_mass_balance.cpp). The rinse is too short to clear the bed, so
// the solute builds up over many cycles and its cycle balance closes slowly.
//
// The solute supplies about 1e-16 mol per cycle against about 10 mol of water:
// below 1e-12 of the feed, so before the trace floor the CSS test skipped it,
// and the water balance (closed from the first cycle) declared CSS at once.
// With the trace floor of the run-health cycle balance (TraceBalanceFloor,
// 1e-6 x_ref of all that was fed) the solute is tested: CSS comes only once
// its own balance is within the tolerance. A leak of the solute alone, at the
// 1 ng/L level, keeps CSS away. With trace scaling off the deck has no
// reference, and the old rule stays.

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "../src/pch.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/flow_boundary_value.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/heat_transfer_model.h"
#include "adsim/equations/isotherm.h"
#include "adsim/objects/deck_edit.h"

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"

namespace adsim {

  class CSSTraceBalanceTest : public UserDataTest {
  protected:
    static constexpr const char* kWater = "Water";
    static constexpr const char* kSolute = "PFOA";
    static constexpr double kMolarMass = 0.41407;  // [kg/mol]
    static constexpr double kV0 = 1.8068e-5;       // [m3/mol]
    static constexpr double kT = 298.15;
    static constexpr double kP = 1.0e5;
    static constexpr double kU = 1.0e-3;           // [m/s]
    static constexpr double kFeedTime = 60.0;      // [s]
    static constexpr double kRinseTime = 40.0;     // [s]
    static constexpr double kLength = 0.1;         // [m]
    static constexpr double kVoid = 0.4;
    static constexpr double kHenry = 2.0e-3;       // [m3/kg]: retention factor 4
    static constexpr double kSolidDensity = 1000.0;
    static constexpr double kBalanceTolerance = 1e-2;

    // 1 ng/L as a mole fraction in water.
    static double FeedX() { return 1e-9 * kV0 / kMolarMass; }

    std::vector<std::unique_ptr<IBoundaryStream>> Inlet(double x) {
      std::vector<std::unique_ptr<IBoundaryStream>> streams;
      streams.push_back(CreateNoValveInletStream(CreateVelocityBC(kU), { {kWater, 1.0 - x}, {kSolute, x} }, kT));
      return streams;
    }

    void Build(int cycles) {
      AddComponents({ kWater });
      data.fluid.phase_ = FluidPhase::LIQUID;
      data.fluid.liquid_molar_volume_ = kV0;
      data.fluid.liquid_expansivity_ = 2.57e-4;
      data.fluid.liquid_compressibility_ = 4.52e-10;

      auto [layer_id, ads_id] = AddLayer("Bed");
      auto& layer = GetLayer(layer_id);
      layer.domain_.n_cells = 20;
      layer.domain_.length = kLength;
      layer.eb_ = kVoid;
      layer.particle_diameter_ = 1.0e-3;
      std::get<CylinderBed>(data.bed.shape_).diameter = 0.05;
      auto& ads = GetAdsorbent(ads_id);
      ads.solid_density_ = kSolidDensity;
      ads.heat_capacity_ = 800.0;
      ads.thermal_conductivity_ = 0.5;
      ads.ep_ = 0.0;
      AddIsotherm({ kWater }, ads_id, std::make_unique<InertIsotherm>(kWater));
      AddLinearDrivingForceModel(ads_id, kWater, 1.0);
      SetHOA(ads_id, kWater, 0.0);
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      AddInitialConditions(kP, kT, kT, { {kWater, 1.0} });

      std::string err;
      ASSERT_TRUE(DefineUserComponent(data, {kSolute, kMolarMass, "C8HF15O2", 0.0, 5e-10}, err)) << err;
      auto henry = std::make_unique<HenryIsotherm>(kSolute);
      henry->params_[kSolute].k = kHenry;
      henry->params_[kSolute].Q = 0.0;
      AddIsotherm({ kSolute }, ads_id, std::move(henry));
      AddLinearDrivingForceModel(ads_id, kSolute, 0.05);
      SetHOA(ads_id, kSolute, 0.0);

      AddStep("Feed", kFeedTime);
      AddFlowBC(Inlet(FeedX()), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(kP), BoundaryLocation::TOP, "Feed", { {kWater, 1.0} });
      AddStep("Rinse", kRinseTime);
      AddFlowBC(Inlet(0.0), BoundaryLocation::TOP, BoundaryDirection::INLET, "Rinse");
      AddPressureOutletBC(CreateConstantBoundaryValue(kP), BoundaryLocation::BOTTOM, "Rinse", { {kWater, 1.0} });

      ConfigureCycle(cycles);
      // The per-component balance alone decides: no state test, one cycle.
      data.settings.css.method_ = CSSMethod::MASS_BALANCE_COMPONENT;
      data.settings.css.mass_balance_tolerance_ = kBalanceTolerance;
      data.settings.css.state_tolerance_ = 0.0;
      data.settings.css.min_cycles_ = 1;
      data.settings.css.consecutive_cycles_ = 1;
      data.settings.max_cycles_to_keep_ = cycles;
    }

    struct Outcome {
      int css_cycle = -1;
      std::vector<CSSResult> checks;  // the single-cycle test of each logged cycle
    };

    Outcome Run(int cycles) {
      Outcome out;
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      CoupledSolver solver{ data };
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      out.css_cycle = solver.GetCSSCycleIndex();
      const int last = out.css_cycle >= 0 ? out.css_cycle : cycles - 1;
      for (int c = 0; c <= last; ++c) out.checks.push_back(data.settings.css.CheckCycle(solver.GetLog(), c));
      return out;
    }

    static bool Untested(const CSSResult& r) {
      for (const auto& c : r.untested_components)
        if (c == kSolute) return true;
      return false;
    }

    static void Print(const char* label, const Outcome& o) {
      std::cout << "[CSSTraceBalance] " << label << ": CSS cycle " << o.css_cycle << std::endl;
      for (size_t c = 0; c < o.checks.size(); ++c)
        std::cout << "[CSSTraceBalance] " << label << ", cycle " << c << ": balance error " << o.checks[c].error
                  << (Untested(o.checks[c]) ? " (solute untested)" : "") << std::endl;
    }
  };

  TEST_F(CSSTraceBalanceTest, NanogramSoluteBalanceDecidesCSS) {
    constexpr int kCycles = 40;
    Build(kCycles);
    const Outcome o = Run(kCycles);
    Print("1 ng/L", o);
    ASSERT_GE(o.css_cycle, 0) << "no CSS in " << kCycles << " cycles";
    // The water balance closes from the first cycle; the solute builds up over
    // several, so CSS is not declared at once.
    EXPECT_GE(o.css_cycle, 3);
    // The solute is tested on every cycle, and CSS comes at the first cycle
    // whose balance (the solute's, the worst) is within the tolerance.
    for (int c = 0; c <= o.css_cycle; ++c) {
      EXPECT_FALSE(Untested(o.checks[c])) << "cycle " << c;
      if (c < o.css_cycle) EXPECT_GT(o.checks[c].error, kBalanceTolerance) << "cycle " << c;
    }
    EXPECT_LE(o.checks[o.css_cycle].error, kBalanceTolerance);
  }

  TEST_F(CSSTraceBalanceTest, NanogramLeakKeepsCSSAway) {
    // The solute alone leaks out of the bed at about 5 % of its feed rate,
    // 1e-15 mol/(m3 s): about 8 % of what the cycle feeds, so its balance
    // never closes. No other balance can see it.
    constexpr int kCycles = 12;
    Build(kCycles);
    const double C = 1.0 / kV0;
    const double leak = -0.05 * kU * C * FeedX() / kLength;
    data.model_options_.manufactured_sources.species[kSolute] = [leak](double, double) { return leak; };
    data.model_options_.manufactured_sources.total = [leak](double, double) { return leak; };
    const Outcome o = Run(kCycles);
    Print("1 ng/L leak", o);
    EXPECT_EQ(o.css_cycle, -1);
    ASSERT_EQ(o.checks.size(), static_cast<size_t>(kCycles));
    EXPECT_FALSE(Untested(o.checks.back()));
    EXPECT_GT(o.checks.back().error, 0.05);
  }

  TEST_F(CSSTraceBalanceTest, ScalingOffKeepsTheOldRule) {
    // No trace reference: the solute is round-off against the feed, as before,
    // and the water balance declares CSS at the first cycle.
    constexpr int kCycles = 3;
    Build(kCycles);
    data.settings.trace_tolerance_factor = ExpressionParam{0.0};
    const Outcome o = Run(kCycles);
    Print("scaling off", o);
    EXPECT_EQ(o.css_cycle, 0);
    ASSERT_FALSE(o.checks.empty());
    EXPECT_TRUE(Untested(o.checks.front()));
  }

}  // namespace adsim
