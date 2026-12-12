/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The cycle mole balance of a trace solute on a liquid deck
// (CycleMassBalanceError, CycleBalanceFloor; the MASS_BALANCE_STUCK run-health
// check). A user component (PFOA) with a linear Henry isotherm is fed at
// 1 ng/L into a water-filled bed, then rinsed out counter-current with clean
// water (the deck of test_css_trace_weights.cpp).
//
// The solute supplies about 1e-16 mol per cycle against a column inventory of
// about 4 mol: below the inventory floor (1e-12 of the inventory), so before
// the trace floor its balance was NaN and never checked. With the trace floor
// (1e-6 x_ref of all that entered) the balance is computed: it closes on a
// correct run, and a leak of the solute alone, at the 1 ng/L level, keeps it
// open and raises MASS_BALANCE_STUCK. With trace scaling off the deck has no
// reference, and the inventory rule stays.

#include <cmath>
#include <limits>
#include <iostream>
#include <string>

#include "../src/pch.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/run_health.h"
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

  class TraceMassBalanceTest : public UserDataTest {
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
      data.settings.css.method_ = CSSMethod::NONE;
    }

    // The solute's cycle balance per cycle, from the run-health report.
    static std::vector<double> SoluteBalance(const RunHealthReport& report) {
      std::vector<double> out;
      size_t c = report.components.size();
      for (size_t i = 0; i < report.components.size(); ++i)
        if (report.components[i] == kSolute) c = i;
      for (const auto& cycle : report.cycles)
        out.push_back(c < cycle.mass_balance_error.size() ? cycle.mass_balance_error[c]
                                                          : std::numeric_limits<double>::quiet_NaN());
      return out;
    }

    static const RunHealthWarning* Find(const RunHealthReport& r, RunHealthCheck check) {
      for (const auto& w : r.warnings)
        if (w.check == check) return &w;
      return nullptr;
    }

    static std::string Codes(const RunHealthReport& r) {
      std::string out;
      for (const auto& w : r.warnings) out += w.code + " " + w.component + " (" + std::to_string(w.value) + ") ";
      return out;
    }

    void Run(CoupledSolver& solver) {
      std::string error;
      ASSERT_TRUE(data.PerformChecks(error)) << error;
      ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    }
  };

  TEST_F(TraceMassBalanceTest, NanogramSoluteBalanceIsCheckedAndCloses) {
    Build(6);
    CoupledSolver solver{ data };
    Run(solver);
    const RunHealthReport& report = solver.GetRunHealth();
    EXPECT_TRUE(report.Healthy()) << Codes(report);
    const auto e = SoluteBalance(report);
    ASSERT_EQ(e.size(), 6u);
    for (size_t c = 0; c < e.size(); ++c) {
      std::cout << "[TraceMassBalance] cycle " << c << ": solute balance " << e[c] << std::endl;
      ASSERT_TRUE(std::isfinite(e[c])) << "cycle " << c;
      EXPECT_LT(std::abs(e[c]), 1e-3) << "cycle " << c;
    }
    // The solute is far below the inventory floor: only the trace floor checks it.
    const EquationLog& log = solver.GetLog();
    const int last = static_cast<int>(e.size()) - 1;
    const StepBalance* b = solver.GetBoundaryLog().GetStepBalance(last, 0);
    ASSERT_NE(b, nullptr);
    double inventory = 0.0;
    for (double v : b->inventory_start) inventory += std::abs(v);
    const double area = 3.141592653589793 * 0.025 * 0.025;                // [m2]
    const double fed = kU * area * kFeedTime / kV0 * FeedX();  // [mol]
    EXPECT_LT(fed, kCycleBalanceInventoryFloor * inventory);
    EXPECT_LT(CycleBalanceFloor(log, solver.GetBoundaryLog(), last, kSolute, inventory), 1e-3 * fed);
  }

  TEST_F(TraceMassBalanceTest, NanogramLeakIsCaught) {
    // The solute alone leaks out of the bed at about 5 % of its feed rate,
    // 1e-15 mol/(m3 s): no other balance can see it.
    Build(16);
    const double C = 1.0 / kV0;
    const double leak = -0.05 * kU * C * FeedX() / kLength;
    data.model_options_.manufactured_sources.species[kSolute] = [leak](double, double) { return leak; };
    data.model_options_.manufactured_sources.total = [leak](double, double) { return leak; };
    CoupledSolver solver{ data };
    Run(solver);
    const RunHealthReport& report = solver.GetRunHealth();
    const auto e = SoluteBalance(report);
    for (size_t c = 0; c < e.size(); ++c)
      std::cout << "[TraceMassBalance] leak, cycle " << c << ": solute balance " << e[c] << ", state change "
                << report.cycles[c].state_change << std::endl;
    const RunHealthWarning* w = Find(report, RunHealthCheck::MassBalanceStuck);
    ASSERT_NE(w, nullptr) << Codes(report);
    EXPECT_EQ(w->component, kSolute);
    EXPECT_GT(w->value, RunHealthThresholds::kStuckBalance);
  }

  TEST_F(TraceMassBalanceTest, ScalingOffKeepsTheInventoryRule) {
    // No trace reference: the solute is round-off against the inventory, as before.
    Build(2);
    data.settings.trace_tolerance_factor = ExpressionParam{0.0};
    CoupledSolver solver{ data };
    Run(solver);
    EXPECT_TRUE(solver.GetLog().sys_data.reference_mole_fraction.empty());
    for (double e : SoluteBalance(solver.GetRunHealth())) EXPECT_TRUE(std::isnan(e));
  }

}  // namespace adsim
