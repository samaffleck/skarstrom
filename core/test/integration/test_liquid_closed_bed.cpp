/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// A bed full of water with both ends closed, heated by an energy source
// (fluid.phase = liquid). A closed liquid keeps its molar volume, so with
// v = v0 [1 + aP (T - T0) - bT (P - P0)] the pressure must follow
// P - P0 = (aP / bT)(T - T0) in every cell (about 11 bar for 2 K), and the
// moles of liquid in the column must not change. aP and bT are set here.

#include <cmath>
#include <string>

#include "../src/pch.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/kpi_quadrature.h"
#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/isotherm.h"

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"

namespace adsim {

  class LiquidClosedBedTest : public UserDataTest {};

  TEST_F(LiquidClosedBedTest, HeatingRaisesThePressureByTheExpansivityOverTheCompressibility) {
    constexpr double kT0 = 298.15, kP0 = 1.0e5;
    constexpr double kV0 = 1.8068e-5, kAlpha = 2.57e-4, kBeta = 4.52e-10;
    AddComponents({ "Water" });
    data.fluid.phase_ = FluidPhase::LIQUID;
    data.fluid.liquid_molar_volume_ = kV0;
    data.fluid.liquid_expansivity_ = kAlpha;
    data.fluid.liquid_compressibility_ = kBeta;

    auto [layer_id, ads_id] = AddLayer("Bed");
    auto& layer = GetLayer(layer_id);
    layer.domain_.n_cells = 10;
    layer.domain_.length = 0.2;
    layer.eb_ = 0.4;
    layer.particle_diameter_ = 1.0e-3;
    std::get<CylinderBed>(data.bed.shape_).diameter = 0.05;
    auto& ads = GetAdsorbent(ads_id);
    ads.solid_density_ = 1000.0;
    ads.heat_capacity_ = 800.0;
    ads.ep_ = 0.0;
    AddIsotherm({ "Water" }, ads_id, std::make_unique<InertIsotherm>("Water"));
    AddLinearDrivingForceModel(ads_id, "Water", 1.0);
    SetHOA(ads_id, "Water", 0.0);
    AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
    AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
    AddInitialConditions(kP0, kT0, kT0, { {"Water", 1.0} });

    AddStep("Heat", 60.0);
    AddClosedBC(BoundaryLocation::TOP, "Heat");
    AddClosedBC(BoundaryLocation::BOTTOM, "Heat");
    EnergySource& src = data.cycle.GetStep("Heat").energy_sources_[layer_id];
    src.enabled_ = true;
    src.power_ = 28.0;  // [W], about 2 K over the step
    ConfigureCycle(1);
    data.settings.css.method_ = CSSMethod::NONE;

    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    CoupledSolver solver{data};
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "the closed liquid bed did not complete";
    const Equations& eq = solver.GetEquations();

    const auto& log = solver.GetLog();
    const auto P_log = log.GetVariable(0, 0, VariableType::PRESSURE);
    const auto T_log = log.GetVariable(0, 0, VariableType::TEMPERATURE);
    const auto& P = P_log.values.back();
    const auto& T = T_log.values.back();
    const size_t N = P.size();
    double rise = 0.0;
    for (size_t i = 1; i + 1 < N; ++i) {
      const double dT = T[i] - kT0;
      const double expected = kAlpha / kBeta * dT;
      EXPECT_NEAR(P[i] - kP0, expected, 1e-5 * std::abs(expected)) << "cell " << i;
      rise = std::max(rise, dT);
    }
    std::cout << "[LiquidClosedBed] dT = " << rise << " K, dP = " << (P[N / 2] - kP0) / 1e5 << " bar" << std::endl;
    EXPECT_GT(rise, 1.0);
    EXPECT_GT(P[N / 2] - kP0, 5.0e5);

    // The moles of liquid: sum V eps C at the end against sum V eps / v0 at the start.
    const auto& dv = eq.domain_vectors;
    double start = 0.0;
    for (size_t n = 1; n + 1 < N; ++n) start += dv.volume[n] * dv.et[n] / kV0;
    const auto inventory = ColumnInventory(data, eq);
    ASSERT_EQ(inventory.size(), 1u);
    EXPECT_NEAR(inventory[0], start, 1e-9 * start);
  }

} // namespace adsim
