/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The CSS state test on a liquid deck with a trace solute
// (CyclicSteadyState::EndOfCycleStateChange). A user component (PFOA) with a
// linear Henry isotherm is fed into a water-filled bed, then rinsed out
// counter-current with clean water. The rinse is too short to clear the bed,
// so the solute builds up over many cycles. The balances are linear in a
// trace solute, so the approach to the cyclic steady state is the same curve
// at 1 mg/L and at 1 ng/L: CSS must be declared at about the same cycle for
// both, and only once the solute's own end-of-cycle state changes by less
// than the state tolerance relative to its scale.
//
// With the gas decks' weights (mole fraction weight 1, loadings over the
// total loading floored at 1e-8 mol/kg) the 1 ng/L solute (x ~ 4e-17,
// q ~ 1e-11 mol/kg) is invisible to the state test, and it passes at once.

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

  class CSSTraceWeightsTest : public UserDataTest {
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
    static constexpr int kCycles = 40;
    static constexpr double kStateTolerance = 1e-3;

    static double FeedX(double c_mass) { return c_mass * kV0 / kMolarMass; }

    std::vector<std::unique_ptr<IBoundaryStream>> Inlet(double x) {
      std::vector<std::unique_ptr<IBoundaryStream>> streams;
      streams.push_back(CreateNoValveInletStream(CreateVelocityBC(kU), { {kWater, 1.0 - x}, {kSolute, x} }, kT));
      return streams;
    }

    void Build(double feed_x) {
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

      // Feed bottom to top, then a counter-current rinse with clean water.
      AddStep("Feed", kFeedTime);
      AddFlowBC(Inlet(feed_x), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(kP), BoundaryLocation::TOP, "Feed", { {kWater, 1.0} });
      AddStep("Rinse", kRinseTime);
      AddFlowBC(Inlet(0.0), BoundaryLocation::TOP, BoundaryDirection::INLET, "Rinse");
      AddPressureOutletBC(CreateConstantBoundaryValue(kP), BoundaryLocation::BOTTOM, "Rinse", { {kWater, 1.0} });

      ConfigureCycle(kCycles);
      // The total balance is all water, so the state test alone decides.
      data.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
      data.settings.css.state_tolerance_ = kStateTolerance;
      data.settings.css.min_cycles_ = 1;
      data.settings.css.consecutive_cycles_ = 1;
      data.settings.max_cycles_to_keep_ = kCycles;
    }

    struct Outcome {
      int css_cycle = -1;
      // The solute's own end-of-cycle change, relative to its feed scale,
      // per cycle (index 0 unused).
      std::vector<double> solute_change;
      // The same change in the gas decks' weights.
      std::vector<double> gas_weight_change;
    };

    Outcome Run(double feed_x) {
      Build(feed_x);
      Outcome out;
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      CoupledSolver solver{data};
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      out.css_cycle = solver.GetCSSCycleIndex();
      const EquationLog& log = solver.GetLog();
      const int last = out.css_cycle >= 0 ? out.css_cycle : kCycles - 1;
      // The scales: the feed mole fraction and the loading in equilibrium with it.
      const double C = data.fluid.LiquidEquationOfState().Concentration(kP, kT);
      const double q_ref = kHenry * feed_x * C;
      auto end_row = [&](int cycle, ComponentVariableType type) {
        return log.GetComponentVariable(cycle, 1, type, kSolute).values.back();
      };
      auto rms_diff = [](const std::vector<double>& a, const std::vector<double>& b) {
        double s = 0.0;
        for (size_t i = 0; i < a.size(); ++i) s += (a[i] - b[i]) * (a[i] - b[i]);
        return std::sqrt(s / static_cast<double>(a.size()));
      };
      auto rms = [](const std::vector<double>& a) {
        double s = 0.0;
        for (double v : a) s += v * v;
        return std::sqrt(s / static_cast<double>(a.size()));
      };
      out.solute_change.assign(last + 1, 0.0);
      out.gas_weight_change.assign(last + 1, 0.0);
      for (int c = 1; c <= last; ++c) {
        const auto x1 = end_row(c, ComponentVariableType::MOLE_FRACTION);
        const auto x0 = end_row(c - 1, ComponentVariableType::MOLE_FRACTION);
        const auto q1 = end_row(c, ComponentVariableType::ADSORBED_CONCENTRATION);
        const auto q0 = end_row(c - 1, ComponentVariableType::ADSORBED_CONCENTRATION);
        out.solute_change[c] = std::max(rms_diff(x1, x0) / feed_x, rms_diff(q1, q0) / q_ref);
        out.gas_weight_change[c] = std::max(rms_diff(x1, x0), rms_diff(q1, q0) / std::max(rms(q1), 1e-8));
      }
      return out;
    }
  };

  TEST_F(CSSTraceWeightsTest, NanogramAndMilligramFeedsReachCSSAtTheSameCycle) {
    const Outcome mg = Run(FeedX(1e-3));   // 1 mg/L
    data = UserData{};
    SetUp();
    const Outcome ng = Run(FeedX(1e-9));   // 1 ng/L
    std::cout << "[CSSTraceWeights] CSS cycle: 1 mg/L " << mg.css_cycle << ", 1 ng/L " << ng.css_cycle << std::endl;
    for (size_t c = 1; c < ng.solute_change.size(); ++c)
      std::cout << "[CSSTraceWeights] cycle " << c << ": solute change (1 ng/L) " << ng.solute_change[c]
                << ", in the gas weights " << ng.gas_weight_change[c] << std::endl;

    ASSERT_GE(mg.css_cycle, 0);
    ASSERT_GE(ng.css_cycle, 0);
    // Not at once: the solute builds up over several cycles.
    EXPECT_GE(ng.css_cycle, 5);
    EXPECT_LE(std::abs(mg.css_cycle - ng.css_cycle), 1);
    // CSS only once the solute's own relative change is within the tolerance,
    // and not while it was above it.
    for (const Outcome* o : { &mg, &ng }) {
      EXPECT_LE(o->solute_change[o->css_cycle], kStateTolerance * 1.01);
      for (int c = 1; c < o->css_cycle; ++c) EXPECT_GT(o->solute_change[c], kStateTolerance) << "cycle " << c;
    }
    // The gas decks' weights would have passed the 1 ng/L deck at cycle 1.
    ASSERT_GT(ng.gas_weight_change.size(), 1u);
    EXPECT_LT(ng.gas_weight_change[1], kStateTolerance);
  }

}  // namespace adsim
