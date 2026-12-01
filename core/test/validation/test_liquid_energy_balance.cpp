/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The cycle energy balance (kpi_history.h: CycleEnergyBalance) on a liquid
// deck (fluid.phase = liquid, the weakly compressible liquid of
// equation_of_state.h).
//
// The liquid's stored energy is eps C u with u = h - P v and
//   h = int C_p dT + v0 [(1 - aP T0)(P - P0) - bT (P - P0)^2 / 2],
// the enthalpy whose differential, dh - v dP = C_p dT - aP v0 T dP, is the
// temperature-form balance with the aP T pressure work. Two cases:
//
//  1. a closed bed of water heated by an energy source: the pressure rises
//     by aP / bT per kelvin (about 5.7 bar/K), and the change of stored
//     energy must equal the heater's heat. The bed is rigid and closed, so
//     the balance is exact up to the solver's tolerance at every heating.
//  2. a liquid breakthrough with a temperature step at the inlet: the net
//     enthalpy in is stored as sensible heat, and the closure (a
//     discretisation error of the temperature form, as on a gas) stays far
//     below the ENERGY_BALANCE threshold, with no run-health warning.

#include "validation_helpers.h"

#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/flow_boundary_value.h"
#include "adsim/equations/isotherm.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpi_quadrature.h"
#include "adsim/solver/run_health.h"

namespace adsim {

  namespace {
    constexpr double kT0 = 298.15, kP0 = 1.0e5;
    constexpr double kV0 = 1.8068e-5, kAlpha = 2.57e-4, kBeta = 4.52e-10;
  }  // namespace

  class LiquidEnergyBalanceTest : public UserDataTest {
  protected:
    LayerID layer_id{};
    AdsorbentID ads_id{};

    void BuildWaterBed(int cells, const std::vector<std::string>& components) {
      AddComponents(components);
      data.fluid.phase_ = FluidPhase::LIQUID;
      data.fluid.liquid_molar_volume_ = kV0;
      data.fluid.liquid_expansivity_ = kAlpha;
      data.fluid.liquid_compressibility_ = kBeta;
      auto ids = AddLayer("Bed");
      layer_id = ids.first;
      ads_id = ids.second;
      auto& layer = GetLayer(layer_id);
      layer.momentum_model_ = MomentumModel::Ergun;
      layer.domain_.n_cells = cells;
      layer.domain_.length = 0.2;
      layer.eb_ = 0.4;
      layer.particle_diameter_ = 1.0e-3;
      std::get<CylinderBed>(data.bed.shape_).diameter = 0.05;
      auto& ads = GetAdsorbent(ads_id);
      ads.solid_density_ = 1000.0;
      ads.heat_capacity_ = 800.0;
      ads.thermal_conductivity_ = 0.5;
      ads.ep_ = 0.0;
      for (const auto& c : components) {
        AddIsotherm({c}, ads_id, std::make_unique<InertIsotherm>(c));
        AddLinearDrivingForceModel(ads_id, c, 1.0);
        SetHOA(ads_id, c, 0.0);
      }
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      data.settings.reltol = 1e-8;
    }

    CycleEnergyBalance Balance(const CoupledSolver& solver) {
      return ComputeCycleEnergyBalance(solver.GetLog(), solver.GetBoundaryLog(), 0, KPIIntegration::QUADRATURE);
    }

    void Run(CoupledSolver& solver) {
      std::string error;
      ASSERT_TRUE(data.PerformChecks(error)) << error;
      ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "solver did not complete";
    }
  };

  // 1. A closed heated bed of water. Heater power for a rise of about dT
  // over the step; at 20 K the pressure rises by about 110 bar, so a stored
  // energy that is only first order in aP (T - T0) or bT (P - P0) would show.
  class LiquidClosedHeating : public LiquidEnergyBalanceTest, public ::testing::WithParamInterface<double> {};

  TEST_P(LiquidClosedHeating, StoredEnergyEqualsTheHeat) {
    const double dT = GetParam();
    data.info.title = "Validation: cycle energy balance, closed heated liquid bed";
    BuildWaterBed(10, {"Water"});
    AddInitialConditions(kP0, kT0, kT0, {{"Water", 1.0}});
    constexpr double kTime = 60.0;
    AddStep("Heat", kTime);
    AddClosedBC(BoundaryLocation::TOP, "Heat");
    AddClosedBC(BoundaryLocation::BOTTOM, "Heat");
    EnergySource& src = data.cycle.GetStep("Heat").energy_sources_[layer_id];
    src.enabled_ = true;
    src.power_ = 14.0 * dT;  // [W]: about 14 W per kelvin over the step
    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;
    CoupledSolver solver{data};
    Run(solver);

    const auto& log = solver.GetLog();
    const auto T_log = log.GetVariable(0, 0, VariableType::TEMPERATURE);
    const auto P_log = log.GetVariable(0, 0, VariableType::PRESSURE);
    const auto& T = T_log.values.back();
    const auto& P = P_log.values.back();
    const size_t mid = T.size() / 2;
    const double rise = T[mid] - kT0;
    const CycleEnergyBalance e = Balance(solver);
    std::cout << "[LiquidClosedHeating] dT = " << rise << " K, dP = " << (P[mid] - kP0) / 1e5
              << " bar, heat = " << e.heat_exchanged << " J, stored = " << e.stored_change
              << " J, closure = " << e.error << std::endl;
    ASSERT_GT(rise, 0.5 * dT) << "the bed barely heated; the test proves nothing";
    ASSERT_TRUE(std::isfinite(e.error));
    EXPECT_NEAR(e.heat_exchanged, src.power_.Get() * kTime, 1e-9 * src.power_.Get() * kTime);
    EXPECT_EQ(e.energy_in, 0.0);
    EXPECT_EQ(e.energy_out, 0.0);
    // Exact for the rigid closed bed: the solver's tolerance only (measured
    // 2e-9 at 2 K and 1e-9 at 20 K). The earlier stored energy,
    // h = int C_p dT + v0 (1 - aP T)(P - P0), was first order only and gave
    // 1.4e-5 at 2 K and 1.4e-4 at 20 K (about 7e-6 per kelvin here).
    EXPECT_LT(std::abs(e.error), 1e-7);
    const auto& health = solver.GetRunHealth();
    ASSERT_FALSE(health.cycles.empty());
    EXPECT_LT(std::abs(health.cycles.back().energy_balance_error), RunHealthThresholds::kEnergyBalance);
  }
  INSTANTIATE_TEST_SUITE_P(CycleEnergyBalance, LiquidClosedHeating, ::testing::Values(2.0, 20.0),
                           [](const auto& info) { return "dT" + std::to_string(static_cast<int>(info.param)) + "K"; });

  // 2. A liquid breakthrough with a temperature step: water with 1 % methanol
  // fed 10 K above the bed. The hot liquid's enthalpy is stored as sensible
  // heat; the closure is the temperature form's discretisation error.
  TEST_F(LiquidEnergyBalanceTest, BreakthroughWithATemperatureStepCloses) {
    data.info.title = "Validation: cycle energy balance, liquid breakthrough with a temperature step";
    BuildWaterBed(20, {"Water", "Methanol"});
    AddInitialConditions(kP0, kT0, kT0, {{"Water", 1.0}, {"Methanol", 0.0}});
    AddStep("Feed", 600.0);
    std::vector<std::unique_ptr<IBoundaryStream>> streams;
    streams.push_back(CreateNoValveInletStream(CreateVelocityBC(1.0e-3), {{"Water", 0.99}, {"Methanol", 0.01}},
                                               kT0 + 10.0));
    AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
    AddPressureOutletBC(CreateConstantBoundaryValue(kP0), BoundaryLocation::TOP, "Feed",
                        {{"Water", 1.0}, {"Methanol", 0.0}});
    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;
    CoupledSolver solver{data};
    Run(solver);

    const CycleEnergyBalance e = Balance(solver);
    std::cout << "[LiquidBreakthroughEnergy] in = " << e.energy_in << " J, out = " << e.energy_out
              << " J, stored = " << e.stored_change << " J, closure = " << e.error << std::endl;
    ASSERT_TRUE(std::isfinite(e.error));
    ASSERT_GT(e.stored_change, 1000.0) << "the bed barely heated; the test proves nothing";
    EXPECT_EQ(e.conversion, 0.0);
    // Measured -1.6e-5 on 20 cells (the gas inert flow-through of
    // test_cycle_energy_balance.cpp gives 1.7e-2 there: the liquid front is
    // spread by the solid's heat capacity, which is close to the liquid's).
    EXPECT_LT(std::abs(e.error), 1e-4);
    const auto& health = solver.GetRunHealth();
    ASSERT_FALSE(health.cycles.empty());
    EXPECT_LT(std::abs(health.cycles.back().energy_balance_error), RunHealthThresholds::kEnergyBalance);
    for (const auto& w : health.warnings) EXPECT_NE(w.check, RunHealthCheck::EnergyBalance) << w.message;
  }

}  // namespace adsim
