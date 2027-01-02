/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The cycle energy balance (kpi_history.h: CycleEnergyBalance, and the
// column block of the KPI quadratures, kpi_quadrature.h).
//
// The closure compares the enthalpy through the endpoints, the heat the
// column exchanges and the heats of adsorption and condensation released
// with the change of the energy stored in the gas, the solid, the adsorbed
// phase, the wall and the liquid. Each case drives one mechanism:
//
//  1. a closed adiabatic bed with Langmuir adsorption, heated and then cooled
//     by an energy source (LTE and LTNE): the heat of adsorption and the
//     sensible heat of every phase must close the cycle;
//  2. a heated closed bed coupled to its wall, a jacket and the surroundings:
//     the heat of each step equals the change of stored energy, and the
//     quadrature heats equal the logged duties;
//  3. an inert flow-through bed with an inlet temperature step: the net
//     enthalpy in equals the stored sensible energy, and the closure (a
//     measure of how far the temperature-form balance is from conservative)
//     falls with the grid;
//  4. condensation (the wall film and the liquid hold-up): the latent terms
//     are in the closure; without them it opens by the latent heat;
//  5. an energy source the closure does not see (a manufactured source)
//     raises the ENERGY_BALANCE warning.

#include "validation_helpers.h"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <limits>
#include <string>
#include <vector>

#include "adsim/simulation.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpi_quadrature.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/run_health.h"

namespace adsim {

  using namespace adsim::validation;

  namespace {
    constexpr double kLength = 0.3;    // [m]
    constexpr double kDiameter = 0.03; // [m]
    constexpr double kBedVoidFraction = 0.4;

    CycleEnergyBalance Balance(const CoupledSolver& solver, int cycle = 0,
                               KPIIntegration integration = KPIIntegration::QUADRATURE) {
      return ComputeCycleEnergyBalance(solver.GetLog(), solver.GetBoundaryLog(), cycle, integration);
    }

    // Energy terms of one step [J]: heat, conversions, net endpoint enthalpy
    // and the change of stored energy.
    struct StepEnergy {
      double heat = 0.0, conversion = 0.0, net_in = 0.0, stored = 0.0;
      double Residual() const { return net_in + heat + conversion - stored; }
    };
    StepEnergy OfStep(const StepBalance& b) {
      using L = KpiQuadratureLayout;
      StepEnergy e;
      const auto& c = b.column;
      e.heat = c[L::kHeater] + c[L::kExchanger] + c[L::kJacket] + c[L::kAmbient] + c[L::kWallEnds];
      e.conversion = c[L::kAdsorptionHeat] + c[L::kAdsorptionTransfer] + c[L::kLatentHeat] + c[L::kLatentTransfer];
      e.net_in = b.enthalpy_in - b.enthalpy_out;
      e.stored = b.energy_end.Total() - b.energy_start.Total();
      return e;
    }

    const std::filesystem::path kExamples = std::filesystem::current_path() / ".." / "examples" / "decks";
  }  // namespace

  class CycleEnergyBalanceTest : public UserDataTest {
  protected:
    LayerID layer_id{};
    AdsorbentID ads_id{};

    // A bed of `cells` cells: nitrogen with a Langmuir isotherm (heat of
    // adsorption 20 kJ/mol) or an inert packing.
    void BuildBed(int cells, bool adsorbing, bool ltne = false, bool humid = false) {
      AddComponents({"Nitrogen", humid ? "Water" : "Oxygen"});
      auto ids = AddLayer("Packing");
      layer_id = ids.first;
      ads_id = ids.second;
      auto& layer = GetLayer(layer_id);
      layer.domain_.length = kLength;
      layer.domain_.n_cells = cells;
      layer.eb_ = kBedVoidFraction;
      layer.particle_diameter_ = 0.002;
      std::get<CylinderBed>(data.bed.shape_).diameter = kDiameter;
      auto& ads = GetAdsorbent(ads_id);
      ads.solid_density_ = 1100.0;
      ads.heat_capacity_ = 400.0;
      ads.thermal_conductivity_ = 0.0;
      ads.ep_ = 0.3;
      if (adsorbing) {
        auto iso = std::make_unique<LangmuirIsotherm>();
        iso->params_["Nitrogen"].m1 = 3.0;     // [mol/kg]
        iso->params_["Nitrogen"].b1 = 5.0e-8;  // [1/Pa]
        iso->params_["Nitrogen"].q1 = 20000.0; // [J/mol]
        AddIsotherm({"Nitrogen"}, ads_id, std::move(iso));
        AddLinearDrivingForceModel(ads_id, "Nitrogen", 0.2);
        SetHOA(ads_id, "Nitrogen", 20000.0);
      }
      data.bed.wall_.thickness_ = 0.002;
      data.bed.wall_.density_ = 7900.0;
      data.bed.wall_.heat_capacity_ = 500.0;
      data.bed.wall_.thermal_conductivity_ = 16.2;
      data.bed.equations_.wall_temperature_boundary_condition_ =
          CreateWallTemperatureBoundaryCondition(WallTemperatureBoundaryConditionType::ZERO_FLUX);
      if (ltne) {
        data.bed.equations_.thermal_equilibrium_mode_ = ThermalEquilibriumMode::NON_LOCAL;
        auto php = std::make_unique<ConstantParticleHeatTransferModel>();
        php->heat_transfer_coefficient_ = 2.0e4;  // [W/(m3 K)]
        data.bed.equations_.particle_heat_transfer_model_ = std::move(php);
      }
      data.bed.ambient_temperature_ = 300.0;
      data.settings.reltol = 1e-8;
      data.settings.max_step = 1.0;
    }

    void Seal(const std::string& step) {
      AddClosedBC(BoundaryLocation::BOTTOM, step);
      AddClosedBC(BoundaryLocation::TOP, step);
    }

    void Heater(const std::string& step, double power) {
      EnergySource heater;
      heater.enabled_ = true;
      heater.power_ = power;
      data.cycle.GetStep(step).energy_sources_[layer_id] = heater;
    }

    // Runs one cycle; fails the test when the solver does not complete.
    void Run(CoupledSolver& solver) {
      std::string error;
      ASSERT_TRUE(data.PerformChecks(error)) << error;
      ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0) << "solver did not complete";
    }
  };

  // 1. A closed adiabatic bed with Langmuir adsorption: the heater desorbs,
  // the cooler re-adsorbs. Nothing crosses the boundary but the heater's
  // heat, so the stored energy (gas, solid, adsorbed, wall) must change by
  // exactly that, with the heat of adsorption converted inside.
  class ClosedAdiabaticLangmuir : public CycleEnergyBalanceTest, public ::testing::WithParamInterface<bool> {};

  TEST_P(ClosedAdiabaticLangmuir, ClosesTheCycle) {
    const bool ltne = GetParam();
    data.info.title = "Validation: cycle energy balance, closed adiabatic Langmuir bed";
    BuildBed(20, true, ltne);
    AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
    AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
    AddInitialConditions(3e5, 300.0, 300.0, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
    AddStep("Heat", 150.0);
    Seal("Heat");
    Heater("Heat", 20.0);
    AddStep("Cool", 150.0);
    Seal("Cool");
    Heater("Cool", -20.0);
    ConfigureCycle(1);
    CoupledSolver solver{data};
    Run(solver);

    const CycleEnergyBalance e = Balance(solver);
    ASSERT_TRUE(std::isfinite(e.error));
    // Measured: 3e-9 (LTE), 3e-9 (LTNE).
    EXPECT_LT(std::abs(e.error), 1e-6) << "residual " << e.error * e.scale << " J of " << e.scale << " J";
    // The heat of adsorption moved energy: desorption absorbed it while
    // heating, adsorption released it while cooling.
    const auto* heat = solver.GetBoundaryLog().GetStepBalance(0, 0);
    ASSERT_NE(heat, nullptr);
    EXPECT_LT(heat->column[KpiQuadratureLayout::kAdsorptionHeat], -50.0) << "the bed barely desorbed";
    EXPECT_NEAR(e.heater, 0.0, 1e-9 * 3000.0);
    EXPECT_EQ(e.energy_in, 0.0);
    EXPECT_EQ(e.energy_out, 0.0);
    // Each step closes on its own.
    for (int s = 0; s < 2; ++s) {
      const auto* b = solver.GetBoundaryLog().GetStepBalance(0, s);
      ASSERT_NE(b, nullptr);
      const StepEnergy se = OfStep(*b);
      EXPECT_NEAR(se.heat, s == 0 ? 3000.0 : -3000.0, 1e-9 * 3000.0);
      EXPECT_LT(std::abs(se.Residual()), 1e-6 * 3000.0) << "step " << s;
    }
  }
  INSTANTIATE_TEST_SUITE_P(CycleEnergyBalance, ClosedAdiabaticLangmuir, ::testing::Values(false, true),
                           [](const auto& info) { return info.param ? "LTNE" : "LTE"; });

  // 2. A heated closed bed coupled to its wall: the heater, the jacket of a
  // heating medium and the surroundings are the only heat. Over every step
  // their heat equals the change of the stored energy, and the quadrature
  // heats agree with the logged duties (StepHeatDuty).
  TEST_F(CycleEnergyBalanceTest, HeatedClosedBedStepEnergyEqualsHeat) {
    data.info.title = "Validation: cycle energy balance, heated closed bed with wall, jacket and surroundings";
    BuildBed(20, true);
    AddConstantInternalHeatTransferCoefficientModel(60.0, layer_id);
    AddConstantExternalHeatTransferCoefficientModel(8.0, layer_id);
    AddInitialConditions(2e5, 300.0, 300.0, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
    AddStep("Heat", 200.0);
    Seal("Heat");
    Heater("Heat", 30.0);
    AddStep("Jacket", 200.0);
    Seal("Jacket");
    auto& medium = data.cycle.GetStep("Jacket").heating_medium_;
    medium.enabled_ = true;
    medium.heat_transfer_coefficient_ = 200.0;
    medium.temperature_ = 280.0;
    AddStep("Rest", 200.0);
    Seal("Rest");
    ConfigureCycle(1);
    CoupledSolver solver{data};
    Run(solver);

    const auto& b_log = solver.GetBoundaryLog();
    const auto& log = solver.GetLog();
    for (int s = 0; s < 3; ++s) {
      SCOPED_TRACE(s);
      const auto* b = b_log.GetStepBalance(0, s);
      ASSERT_NE(b, nullptr);
      ASSERT_TRUE(b->EnergyValid());
      const StepEnergy se = OfStep(*b);
      ASSERT_GT(std::abs(se.stored), 100.0) << "the column barely changed; the test proves nothing";
      // Measured: below 1e-8 of the heat.
      EXPECT_LT(std::abs(se.Residual()), 1e-6 * (std::abs(se.heat) + std::abs(se.stored)));
      EXPECT_EQ(se.net_in, 0.0);
    }
    using L = KpiQuadratureLayout;
    // The heater: constant power over the step.
    const auto* heat = b_log.GetStepBalance(0, 0);
    EXPECT_NEAR(heat->column[L::kHeater], 30.0 * 200.0, 1e-9 * 6000.0);
    EXPECT_NEAR(heat->column[L::kHeater], log.GetLog(0, 0).heat_duty.heating_power * 200.0, 1e-9 * 6000.0);
    EXPECT_LT(heat->column[L::kAmbient], 0.0) << "the warm wall loses heat to the surroundings";
    // The jacket replaces the surroundings in its step and agrees with the
    // logged medium duty (the trapezoid over the logged points).
    const auto* jacket = b_log.GetStepBalance(0, 1);
    EXPECT_EQ(jacket->column[L::kAmbient], 0.0);
    const StepHeatDuty& duty = log.GetLog(0, 1).heat_duty;
    const double logged = duty.medium_heat_in - duty.medium_heat_out;
    EXPECT_LT(logged, 0.0);
    EXPECT_NEAR(jacket->column[L::kJacket], logged, 1e-3 * std::abs(logged));

    // The cycle closes too.
    const CycleEnergyBalance e = Balance(solver);
    ASSERT_TRUE(std::isfinite(e.error));
    EXPECT_LT(std::abs(e.error), 1e-6);
    EXPECT_NEAR(e.heat_exchanged, e.heater + e.medium + e.ambient + e.wall_ends, 1e-12 * e.scale);
  }

  // The fixed wall-end condition conducts heat out of the wall's end faces:
  // the closure counts it.
  TEST_F(CycleEnergyBalanceTest, FixedWallEndsConductIntoTheClosure) {
    data.info.title = "Validation: cycle energy balance, fixed wall-end temperature";
    BuildBed(20, false);
    data.bed.equations_.wall_temperature_boundary_condition_ =
        CreateWallTemperatureBoundaryCondition(WallTemperatureBoundaryConditionType::FIXED);
    static_cast<WallTemperatureBoundaryConditionFixed*>(data.bed.equations_.wall_temperature_boundary_condition_.get())
        ->temperature_ = 280.0;
    AddConstantInternalHeatTransferCoefficientModel(60.0, layer_id);
    AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
    AddInitialConditions(1e5, 320.0, 320.0, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
    AddStep("Hold", 300.0);
    Seal("Hold");
    ConfigureCycle(1);
    CoupledSolver solver{data};
    Run(solver);
    const CycleEnergyBalance e = Balance(solver);
    ASSERT_TRUE(std::isfinite(e.error));
    EXPECT_LT(e.wall_ends, -10.0) << "the cold wall ends drew no heat";
    EXPECT_LT(std::abs(e.error), 1e-6);
  }

  // 3. An inert bed fed nitrogen 50 K above its temperature: the net enthalpy
  // in is stored as sensible heat. The temperature-form balance
  // (rho Cp u dT/dz) is not conservative, so the closure is a discretisation
  // error: it must fall when the grid is refined.
  class InertFlowThrough : public CycleEnergyBalanceTest {
  protected:
    CycleEnergyBalance RunFeed(int cells) {
      BuildBed(cells, false);
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      AddInitialConditions(1e5, 300.0, 300.0, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
      AddStep("Feed", 60.0);
      std::vector<std::unique_ptr<IBoundaryStream>> feed;
      feed.push_back(CreateNoValveInletStream(CreateVelocityBC(0.05), {{"Nitrogen", 1.0}, {"Oxygen", 0.0}}, 350.0));
      AddFlowBC(std::move(feed), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(1e5), BoundaryLocation::TOP, "Feed",
                          {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
      ConfigureCycle(1);
      CoupledSolver solver{data};
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      return Balance(solver);
    }
  };

  TEST_F(InertFlowThrough, ClosureFallsWithTheGrid) {
    data.info.title = "Validation: cycle energy balance, inert flow-through";
    const CycleEnergyBalance coarse = RunFeed(10);
    data = UserData{};
    const CycleEnergyBalance fine = RunFeed(40);
    ASSERT_TRUE(std::isfinite(coarse.error));
    ASSERT_TRUE(std::isfinite(fine.error));
    // The hot gas entered and was stored as sensible heat.
    EXPECT_GT(fine.energy_in, 0.0);
    EXPECT_GT(fine.stored_change, 100.0);
    EXPECT_EQ(fine.conversion, 0.0);
    // First order in the cell width (measured: 10 cells -3.0e-2, 20 -1.7e-2,
    // 40 -9.9e-3, 80 -5.3e-3, 160 -2.8e-3): the temperature form convects
    // with the cell's rho Cp, so a front opens the closure by O(dz).
    EXPECT_LT(std::abs(fine.error), 1.2e-2);
    EXPECT_LT(std::abs(fine.error), 0.6 * std::abs(coarse.error));
  }

  // 4. Condensation: the latent terms are in the closure. A closed cell of
  // supersaturated humid nitrogen condenses on the solid (the hold-up) or on
  // a cold wall (the wall film): the heat of condensation is a large part of
  // the energy moved, the closure holds with it, and removing it from the
  // closure (the model's own source term) opens the closure by that heat.
  class ClosedCondensation : public CycleEnergyBalanceTest,
                             public ::testing::WithParamInterface<std::tuple<const char*, bool>> {};

  TEST_P(ClosedCondensation, LatentHeatIsInTheClosure) {
    const std::string where = std::get<0>(GetParam());
    const bool ltne = std::get<1>(GetParam());
    data.info.title = "Validation: cycle energy balance with condensation";
    BuildBed(10, false, ltne, true);
    GetAdsorbent(ads_id).heat_capacity_ = 10.0;
    if (where == "holdup") {
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      data.fluid.holdup_.SetEnabled("Water", true);
      AddInitialConditions(1e5, 300.0, 300.0, {{"Nitrogen", 0.94}, {"Water", 0.06}});
    } else {
      AddConstantInternalHeatTransferCoefficientModel(20.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      data.fluid.wall_film_.SetEnabled("Water", true);
      AddInitialConditions(1e5, 330.0, 290.0, {{"Nitrogen", 0.95}, {"Water", 0.05}});
    }
    AddStep("Hold", 200.0);
    Seal("Hold");
    ConfigureCycle(1);
    CoupledSolver solver{data};
    Run(solver);
    const CycleEnergyBalance e = Balance(solver);
    ASSERT_TRUE(std::isfinite(e.error));
    ASSERT_GT(e.latent_heat, 0.1 * e.scale) << "too little condensed: the test proves nothing";
    // Measured: below 1e-8.
    EXPECT_LT(std::abs(e.error), 1e-6) << "latent heat " << e.latent_heat << " J of " << e.scale << " J";
    const double without = e.error - e.latent_heat / e.scale;
    EXPECT_GT(std::abs(without), 0.1);
  }
  INSTANTIATE_TEST_SUITE_P(CycleEnergyBalance, ClosedCondensation,
                           ::testing::Combine(::testing::Values("holdup", "film"), ::testing::Bool()),
                           [](const auto& info) {
                             return std::string(std::get<0>(info.param)) + (std::get<1>(info.param) ? "_LTNE" : "_LTE");
                           });

  // The two condensing example decks close within the warning threshold
  // over their first cycle.
  class CondensationDeck : public ::testing::TestWithParam<const char*> {};

  TEST_P(CondensationDeck, ClosesItsFirstCycle) {
    Simulation sim = Simulation::FromFile((kExamples / (std::string(GetParam()) + ".json")).string());
    sim.SetParameter("cycle.number_of_cycles", 1);
    sim.SetParameter("css.method", 0);
    const RunResult r = sim.Run();
    ASSERT_TRUE(r.Ok()) << r.message;
    const CycleEnergyBalance e =
        ComputeCycleEnergyBalance(sim.Log(), sim.Boundaries(), 0, KPIIntegration::QUADRATURE);
    ASSERT_TRUE(std::isfinite(e.error));
    // Measured: -2.6e-6 (wall film), -2.6e-4 (hold-up).
    EXPECT_LT(std::abs(e.error), 1e-3);
  }
  INSTANTIATE_TEST_SUITE_P(CycleEnergyBalance, CondensationDeck,
                           ::testing::Values("Illustrative_Humid_DAC_TVSA_Wall_Film",
                                             "Illustrative_Humid_DAC_TVSA_Holdup"));

  // 5. A heat source the closure does not see: a manufactured energy source
  // in a closed bed held at its steady state against the surroundings. The
  // state does not change, the surroundings take the source's heat, and the
  // closure misses it: ENERGY_BALANCE fires.
  TEST_F(CycleEnergyBalanceTest, UnseenSourceRaisesTheWarning) {
    data.info.title = "Validation: an unseen energy source raises ENERGY_BALANCE";
    BuildBed(10, false);
    const double h_i = 50.0, h_o = 20.0, T_amb = 300.0, Q = 2000.0;  // Q [W/m3]
    AddConstantInternalHeatTransferCoefficientModel(h_i, layer_id);
    AddConstantExternalHeatTransferCoefficientModel(h_o, layer_id);
    // Steady state: Q V = h_o A_o (T_w - T_amb) = h_i A_i (T - T_w) per length.
    const double d_i = kDiameter, d_o = kDiameter + 2 * data.bed.wall_.thickness_;
    const double q_len = Q * 0.25 * M_PI * d_i * d_i;  // [W/m]
    const double Tw = T_amb + q_len / (h_o * M_PI * d_o);
    const double T = Tw + q_len / (h_i * M_PI * d_i);
    AddInitialConditions(1e5, T, Tw, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
    AddStep("Hold", 100.0);
    Seal("Hold");
    data.model_options_.manufactured_sources.energy = [Q](double, double) { return Q; };
    ConfigureCycle(8);
    data.settings.css.method_ = CSSMethod::NONE;  // run every cycle
    CoupledSolver solver{data};
    Run(solver);
    const auto& health = solver.GetRunHealth();
    ASSERT_GE(health.cycles.size(), 8u);
    const double e = health.cycles.back().energy_balance_error;
    EXPECT_LT(e, -0.3) << "the closure saw the unseen source";
    bool fired = false;
    for (const auto& w : health.warnings) fired = fired || w.check == RunHealthCheck::EnergyBalance;
    EXPECT_TRUE(fired);
    // The switch turns it off.
    data.settings.warnings_.energy_balance = false;
    CoupledSolver quiet{data};
    Run(quiet);
    for (const auto& w : quiet.GetRunHealth().warnings) EXPECT_NE(w.check, RunHealthCheck::EnergyBalance);
  }

  // No closure without an energy balance: an isothermal run is NaN.
  TEST_F(CycleEnergyBalanceTest, IsothermalRunHasNoClosure) {
    BuildBed(10, true);
    data.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;
    AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
    AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
    AddInitialConditions(1e5, 300.0, 300.0, {{"Nitrogen", 1.0}, {"Oxygen", 0.0}});
    AddStep("Hold", 10.0);
    Seal("Hold");
    ConfigureCycle(1);
    CoupledSolver solver{data};
    Run(solver);
    EXPECT_TRUE(std::isnan(Balance(solver).error));
  }

  // Every shipped deck, run for two cycles from its initial state (no CSS):
  // the second cycle's energy balance against a regression table. The bounds
  // are the measured errors with margin; they are not physical limits. A deck
  // with reactions has no closure (NaN), as has an isothermal deck. That no
  // shipped deck raises ENERGY_BALANCE at its own CSS or cycle count is
  // checked where the suites save the decks (user_data_test.h). Runs every
  // deck (several minutes): in the slow tier. Bound = max(2 |measured|, 1e-5).
  // ADSIM_ENERGY_BALANCE_SURVEY=1 prints the measured values instead.
  // Perez 2019, Streb 2021 and Ward 2022 re-measured 2026-12-05 with their
  // re-built decks. The Perez decks now start from the rig's N2-saturated bed,
  // so their first two cycles are a large transient (cycle-2 errors 4e-5 to
  // 1.4e-3, against 4e-5 to 8e-5 from the feed-loaded start).
  // The measured values are from Linux (GCC). Where another platform measures
  // more, the bound applies the same rule to the worst platform: macOS arm64
  // (Apple clang) gives Streb2021_A4 1.078e-5 and Streb2021_B1 1.962e-5, the
  // same on every run. These decks sit at the integrator noise floor.
  // Nguyen 2022 re-measured 2026-12-18: its wall ends are now held at
  // ambient, an extra heat path, as on the Haghpanah decks. macOS arm64 gives
  // Nguyen2022_Fig4_100pct 1.688e-4; its bound uses that value.
  // Nguyen 2024 (A0, B0) re-measured 2026-12-19: molar feed, check-valved
  // vents and gas in the bed voids only (paper README).
  namespace {
    struct DeckBound {
      const char* deck;
      double measured;  // cycle 2; NaN: no closure expected
      double bound;     // |error| at cycle 2
    };
    constexpr double kNoClosure = std::numeric_limits<double>::quiet_NaN();
    // clang-format off
    const DeckBound kShippedDecks[] = {
      {"Arora2021_LiLSX_PSA", -2.272e-05, 4.5e-05},
      {"Arora2021_LiLSX_PVSA", 6.680e-05, 1.3e-04},
      {"Casas2012_Fig4_50_50_15bar_25C", -4.343e-08, 1.0e-05},
      {"Casas2012_Fig6_25_75_15bar_25C", -5.355e-07, 1.0e-05},
      {"Casas2012_Fig6_75_25_15bar_25C", -4.955e-07, 1.0e-05},
      {"Dolat2025_DFM_Cycle", kNoClosure, 0.0},  // reactions
      {"Fernandez2015_LightOff", kNoClosure, 0.0},  // reactions
      {"Fernandez2015_RFR_Dry", kNoClosure, 0.0},  // reactions
      {"Ferre2026_NaYF", 6.099e-04, 1.2e-03},
      {"Ferreira2015_O2_VPSA_run31", 2.195e-04, 4.4e-04},
      {"FiveStepProductPurge", -3.338e-05, 6.7e-05},
      {"Haghpanah2013_Fig5Benchmark", -2.489e-03, 5.0e-03},
      {"Haghpanah2013_PL002", -2.045e-03, 4.1e-03},
      {"Haghpanah2013_PL003", -2.060e-03, 4.1e-03},
      {"Haghpanah2013_PL005", -1.163e-03, 2.3e-03},
      {"Haghpanah2013_PL007", -8.967e-04, 1.8e-03},
      {"Haghpanah2013_PL010", -6.666e-04, 1.3e-03},
      {"Haghpanah2013_Sec61", -3.742e-03, 7.5e-03},
      {"Henrotin2024_13X_Breakthrough", -2.403e-09, 1.0e-05},
      // The fitted bed voids of the Henrotin cycle decks are one well-mixed cell each, 10 and
      // 25 cm long: the closure opens with the cell width (docs/energy-balance.md).
      {"Henrotin2024_13X_Exp23", -4.402e-03, 8.8e-03},
      {"Henrotin2024_MIL160_Breakthrough", -2.899e-08, 1.0e-05},
      {"Henrotin2024_MIL160_Exp27", -6.746e-03, 1.35e-02},
      {"Illustrative_DAC_Breakthrough", kNoClosure, 0.0},  // isothermal
      {"Illustrative_DAC_TVSA_Degradation", -6.485e-04, 1.3e-03},
      {"Illustrative_Diluted_Bed", -2.558e-04, 5.1e-04},
      {"Illustrative_Heatless_Dryer", -1.333e-04, 2.7e-04},
      {"Illustrative_Humid_DAC_Breakthrough", 2.956e-08, 1.0e-05},
      {"Illustrative_Humid_DAC_TVSA", -1.823e-06, 1.0e-05},
      {"Illustrative_Humid_DAC_TVSA_Holdup", -2.764e-04, 5.5e-04},
      {"Illustrative_Humid_DAC_TVSA_Wall_Film", -1.405e-06, 1.0e-05},
      {"Illustrative_TSA_13X", -2.919e-06, 1.0e-05},
      {"Nguyen2022_Fig4", 1.143e-04, 2.3e-04},
      {"Nguyen2022_Fig4_100pct", 1.682e-04, 3.4e-04},
      {"Nguyen2022_Fig4_50pct", -2.645e-05, 5.3e-05},
      {"Nguyen2022_Fig5", -2.774e-07, 1.0e-05},
      {"Nguyen2022_Fig5_30pct", 9.140e-08, 1.0e-05},
      {"Nguyen2022_Fig5_5pct", -1.963e-08, 1.0e-05},
      {"Nguyen2023_Exp_I", 1.195e-04, 2.4e-04},
      {"Nguyen2023_Exp_II", 8.504e-05, 1.7e-04},
      {"Nguyen2023_Exp_III", 7.247e-05, 1.4e-04},
      {"Nguyen2023_Exp_IV", 6.605e-05, 1.3e-04},
      {"Nguyen2023_Exp_IX", -1.347e-04, 2.7e-04},
      {"Nguyen2023_Exp_V", 5.059e-05, 1.0e-04},
      {"Nguyen2023_Exp_VI", -1.854e-05, 3.7e-05},
      {"Nguyen2023_Exp_VII", -9.475e-05, 1.9e-04},
      {"Nguyen2023_Exp_VIII", -1.153e-04, 2.3e-04},
      {"Nguyen2023_Exp_X", -1.289e-04, 2.6e-04},
      {"Nguyen2024_A0", 1.722e-05, 3.5e-05},
      {"Nguyen2024_B0", -4.273e-05, 8.6e-05},
      {"Perez2019_A", 4.268e-05, 8.6e-05},
      {"Perez2019_B", -1.648e-04, 3.3e-04},
      {"Perez2019_C1", -5.628e-04, 1.2e-03},
      {"Perez2019_CaseStudy_Base", -4.208e-05, 8.4e-05},
      {"Perez2019_CaseStudy_Base_LPP", -2.154e-05, 4.3e-05},
      {"Perez2019_D1", -8.939e-04, 1.8e-03},
      {"Perez2019_E", -1.310e-03, 2.7e-03},
      {"Perez2019_F", -1.438e-03, 2.9e-03},
      {"Schell2013_20bar_40s", -3.184e-04, 6.4e-04},
      {"Streb2021_A1", -1.405e-06, 1.0e-05},
      {"Streb2021_A2", 4.319e-06, 1.0e-05},
      {"Streb2021_A3", -2.829e-10, 1.0e-05},
      {"Streb2021_A4", -2.893e-06, 2.2e-05},
      {"Streb2021_A5", 7.623e-07, 1.0e-05},
      {"Streb2021_A6", 2.619e-06, 1.0e-05},
      {"Streb2021_A7", 7.439e-07, 1.0e-05},
      {"Streb2021_B1", 1.462e-06, 4.0e-05},
      {"Streb2021_B2", -1.296e-05, 2.6e-05},
      {"Vysyaraju2024_PSA_exp1", 2.500e-03, 5.0e-03},
      {"Ward2022_Q100ccm", 1.168e-07, 1.0e-05},
      {"Ward2022_Q200ccm", 2.464e-07, 1.0e-05},
      {"Ward2022_Q50ccm", 9.636e-05, 2.0e-04},
      {"Ward2024", -1.589e-04, 3.2e-04},
      {"WardPini2022_13X_PL003", -1.396e-02, 2.8e-02},
      {"WardPini2022_ZIF36FRL_PL007", -2.427e-03, 4.9e-03},
      {"Yanez2020_H2_PSA_8bar", 1.608e-04, 3.2e-04},
    };
    // clang-format on
  }  // namespace

  TEST(CycleEnergyBalanceDecks, ShortRunMatchesTheRegressionTable) {
    const std::filesystem::path dir = std::filesystem::current_path() / ".." / "examples" / "decks";
    std::vector<std::string> decks;
    for (const auto& e : std::filesystem::directory_iterator(dir))
      if (e.path().extension() == ".json") decks.push_back(e.path().stem().string());
    std::sort(decks.begin(), decks.end());
    const bool survey = std::getenv("ADSIM_ENERGY_BALANCE_SURVEY") != nullptr;
    for (const auto& deck : decks) {
      SCOPED_TRACE(deck);
      const DeckBound* row = nullptr;
      for (const auto& r : kShippedDecks)
        if (deck == r.deck) row = &r;
      if (!survey && !row) {
        ADD_FAILURE() << deck << ": not in the regression table";
        continue;
      }
      Simulation sim = Simulation::FromFile((dir / (deck + ".json")).string());
      sim.Data().settings.css.method_ = CSSMethod::NONE;
      RunOptions options;
      options.cycles = 2;
      sim.Run(options);
      ASSERT_TRUE(sim.HasResults());
      const int cycle = sim.LastCycle();
      const double e = ComputeCycleEnergyBalance(sim.Log(), sim.Boundaries(), cycle, KPIIntegration::QUADRATURE).error;
      if (survey) {
        std::printf("      {\"%s\", %.3e, ...},\n", deck.c_str(), e);
        continue;
      }
      if (std::isnan(row->measured)) {
        EXPECT_TRUE(std::isnan(e)) << "error " << e;
      } else {
        ASSERT_TRUE(std::isfinite(e));
        EXPECT_LE(std::abs(e), row->bound) << "measured " << row->measured;
      }
      for (const auto& c : sim.KPIs(cycle)) {
        if (std::isnan(e)) EXPECT_TRUE(std::isnan(c.energy_balance_error));
        else EXPECT_DOUBLE_EQ(c.energy_balance_error, e);
      }
    }
  }

}  // namespace adsim
