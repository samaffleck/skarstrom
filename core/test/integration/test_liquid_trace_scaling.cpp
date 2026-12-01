/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Trace solutes on a liquid deck (Equations::ScaleTraceTolerances). A user
// component (PFOA, not in the component table) with a linear Henry isotherm
// breaks through a water-filled bed at 1 mg/L and at 1 ng/L. The balances
// are linear in a trace solute, so the normalised outlet c/c0 must be the
// same curve at both feeds. With the per-component tolerances scaled to the
// feed it is: 2e-5 apart with a short max step that logs the front densely
// (s from 1e-3 to 1e-8 all give about 1e-4, the time integration's own
// error at reltol 1e-6). With the scalar 1e-8 of a gas deck (s large enough
// to hit the cap) and the default free step control, the 1 ng/L solute,
// x ~ 4e-17, sits far below its absolute tolerance: the error test ignores
// it and the curve is off by 0.4.
//
// The front also matches the equilibrium (Henry) retention time
// t = L / v (1 + (1 - eb) rho_s k / eb) at c/c0 = 1/2.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>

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

  class LiquidTraceScalingTest : public UserDataTest {
  protected:
    static constexpr const char* kWater = "Water";
    static constexpr const char* kSolute = "PFOA";
    static constexpr double kMolarMass = 0.41407;  // [kg/mol]
    static constexpr double kV0 = 1.8068e-5;       // [m3/mol]
    static constexpr double kT = 298.15;
    static constexpr double kP = 1.0e5;
    static constexpr double kU = 1.0e-3;           // [m/s]
    static constexpr double kStep = 150.0;         // [s]
    static constexpr double kLength = 0.1;         // [m]
    static constexpr double kVoid = 0.4;
    static constexpr double kHenry = 2.0e-4;       // [m3/kg]
    static constexpr double kSolidDensity = 1000.0;

    // The feed mole fraction of a mass concentration [kg/m3] at (T0, P0).
    // A short maximum step: both runs log the front densely, so comparing
    // them by linear interpolation adds no error of its own.
    double max_step_ = 0.25;

    static double FeedX(double c_mass) { return c_mass * kV0 / kMolarMass; }

    void Build(double feed_x, double factor) {
      AddComponents({ kWater });
      data.fluid.phase_ = FluidPhase::LIQUID;
      data.fluid.liquid_molar_volume_ = kV0;
      data.fluid.liquid_expansivity_ = 2.57e-4;
      data.fluid.liquid_compressibility_ = 4.52e-10;
      data.settings.trace_tolerance_factor = factor;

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
      AddStep("Feed", kStep);
      std::vector<std::unique_ptr<IBoundaryStream>> streams;
      streams.push_back(CreateNoValveInletStream(CreateVelocityBC(kU), { {kWater, 1.0} }, kT));
      AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(kP), BoundaryLocation::TOP, "Feed", { {kWater, 1.0} });
      ConfigureCycle(1);
      data.settings.css.method_ = CSSMethod::NONE;
      data.settings.max_step = max_step_;

      std::string err;
      ASSERT_TRUE(DefineUserComponent(data, {kSolute, kMolarMass, "C8HF15O2", 0.0, 5e-10}, err)) << err;
      auto henry = std::make_unique<HenryIsotherm>(kSolute);
      henry->params_[kSolute].k = kHenry;
      henry->params_[kSolute].Q = 0.0;
      AddIsotherm({ kSolute }, ads_id, std::move(henry));
      AddLinearDrivingForceModel(ads_id, kSolute, 0.5);
      SetHOA(ads_id, kSolute, 0.0);
      auto* flow = dynamic_cast<FlowBoundaryCondition*>(data.cycle.step_list_[0].bottom_boundary_condition_.get());
      ASSERT_NE(flow, nullptr);
      flow->streams_[0]->mole_fraction[kSolute] = feed_x;
      flow->streams_[0]->mole_fraction[kWater] = 1.0 - feed_x;
    }

    struct Curve {
      std::vector<double> t, ratio;  // outlet c/c0
      double At(double time) const {
        if (time <= t.front()) return ratio.front();
        for (size_t k = 1; k < t.size(); ++k)
          if (t[k] >= time) {
            const double w = (time - t[k - 1]) / (t[k] - t[k - 1]);
            return ratio[k - 1] + w * (ratio[k] - ratio[k - 1]);
          }
        return ratio.back();
      }
    };

    // The outlet mole fraction over the feed's, through the run.
    Curve Run(double feed_x, double factor) {
      Build(feed_x, factor);
      Curve out;
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      CoupledSolver solver{data};
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      const auto x_log = solver.GetLog().GetComponentVariable(0, 0, ComponentVariableType::MOLE_FRACTION, kSolute);
      const size_t N = x_log.values.front().size();
      for (size_t k = 0; k < x_log.times.size(); ++k) {
        out.t.push_back(x_log.times[k]);
        out.ratio.push_back(x_log.values[k][N - 2] / feed_x);
      }
      // The mass series of a liquid deck: c_m = x C M at the outlet cell.
      const auto c_log = solver.GetLog().GetComponentVariable(0, 0, ComponentVariableType::MASS_CONCENTRATION, kSolute);
      EXPECT_EQ(c_log.values.size(), x_log.values.size());
      if (!c_log.values.empty()) {
        const double C = data.fluid.LiquidEquationOfState().Concentration(kP, kT);
        EXPECT_NEAR(c_log.values.back()[N - 2], x_log.values.back()[N - 2] * C * kMolarMass,
                    1e-4 * feed_x * C * kMolarMass);
      }
      return out;
    }

    // max |a - b| over the step.
    static double Gap(const Curve& a, const Curve& b) {
      double worst = 0.0;
      for (int i = 1; i <= 200; ++i) {
        const double t = kStep * i / 200.0;
        worst = std::max(worst, std::abs(a.At(t) - b.At(t)));
      }
      return worst;
    }
  };

  TEST_F(LiquidTraceScalingTest, MilligramAndNanogramFeedsGiveTheSameNormalisedCurve) {
    const Curve mg = Run(FeedX(1e-3), IDASettings::kDefaultTraceToleranceFactor);   // 1 mg/L
    data = UserData{};
    SetUp();
    const Curve ng = Run(FeedX(1e-9), IDASettings::kDefaultTraceToleranceFactor);   // 1 ng/L
    const double gap = Gap(mg, ng);
    std::cout << "[LiquidTraceScaling] max |c/c0 (1 mg/L) - c/c0 (1 ng/L)| = " << gap << std::endl;
    // The two runs take different steps; their difference is the time
    // integration's own (reltol 1e-6), about 1e-4 for any s from 1e-3 to 1e-8.
    EXPECT_LT(gap, 2e-4);

    // The front at the equilibrium retention time.
    const double retention = 1.0 + (1.0 - kVoid) * kSolidDensity * kHenry / kVoid;
    const double t_eq = kLength * kVoid * retention / kU;
    double t_half = -1.0;
    for (size_t k = 1; k < mg.t.size(); ++k)
      if (mg.ratio[k] >= 0.5 && mg.ratio[k - 1] < 0.5) {
        t_half = mg.t[k - 1] + (0.5 - mg.ratio[k - 1]) / (mg.ratio[k] - mg.ratio[k - 1]) * (mg.t[k] - mg.t[k - 1]);
        break;
      }
    std::cout << "[LiquidTraceScaling] half breakthrough " << t_half << " s, equilibrium " << t_eq << " s"
              << std::endl;
    ASSERT_GT(t_half, 0.0);
    EXPECT_NEAR(t_half, t_eq, 0.05 * t_eq);
    EXPECT_NEAR(mg.ratio.back(), 1.0, 1e-3);
  }

  TEST_F(LiquidTraceScalingTest, TheScalarGasToleranceFailsAtOneNanogramPerLitre) {
    // Free step control, the default of a deck (no max step): the error test
    // alone sets the step, and it no longer sees the 1 ng/L solute. With a
    // capped step the scalar tolerance would ride along unharmed.
    max_step_ = 0.0;
    const Curve mg = Run(FeedX(1e-3), IDASettings::kDefaultTraceToleranceFactor);
    data = UserData{};
    SetUp();
    // s = 1e30: every tolerance hits the cap, the gas decks' scalar 1e-8.
    const Curve ng = Run(FeedX(1e-9), 1e30);
    const double gap = Gap(mg, ng);
    std::cout << "[LiquidTraceScaling] scalar 1e-8 at 1 ng/L: max |c/c0 error| = " << gap << std::endl;
    EXPECT_GT(gap, 1e-1);
    // The scaled tolerances with the same free step control stay close
    // (the gap is then mostly the linear interpolation between the runs'
    // different log points on the front).
    data = UserData{};
    SetUp();
    const Curve ng_scaled = Run(FeedX(1e-9), IDASettings::kDefaultTraceToleranceFactor);
    const double scaled_gap = Gap(mg, ng_scaled);
    std::cout << "[LiquidTraceScaling] scaled tolerances, free steps: max |c/c0 error| = " << scaled_gap << std::endl;
    EXPECT_LT(scaled_gap, 1e-2);
  }

}  // namespace adsim
