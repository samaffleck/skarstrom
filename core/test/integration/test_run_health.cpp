// test_run_health.cpp
//
// Run-health checks (run_health.h): a healthy two-step cycle is silent, and
// deliberately broken runs raise each warning: a component source with no
// matching overall source (MOLE_FRACTION_SUM), a leak of one component
// (MASS_BALANCE_STUCK) and an absurd nonlinear tolerance (STEP_RETRIES). A log
// that keeps one cycle of a longer run (the default) is healthy. The broken runs use the
// manufactured-source verification hook (manufactured_sources.h), which no
// deck can set.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iterator>
#include <unordered_map>
#include <string>
#include <vector>

#include "../src/pch.h"
#include "adsim/solver/run_health.h"
#include "adsim/equations/isotherm.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/objects/manifests.h"
#include "adsim/simulation.h"
#include "adsim/boundary_conditions/boundary_conditions.h"
#include "adsim/boundary_conditions/boundary_stream.h"
#include "adsim/boundary_conditions/step.h"

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"

namespace adsim {

  class RunHealthTest : public UserDataTest {
  protected:
    static constexpr double kAtm = 101325.0;
    // Manufactured CO2 sink with no overall sink [mol/(m3 s)]: strong
    // enough to break the sum, weak enough for the run to finish (a source of the
    // same size fails the run).
    static constexpr double kSumSource = -0.02;
    const std::unordered_map<std::string, double> feed{ {"CarbonDioxide", 0.15}, {"Nitrogen", 0.85} };

    void SetUp() override {
      UserDataTest::SetUp();
      AddComponents({ "CarbonDioxide", "Nitrogen" });
      AddInitialConditions(kAtm, 293, 293, { {"CarbonDioxide", 0.15}, {"Nitrogen", 0.85} });
      auto [layer_id, ads_id] = AddLayer("Adsorbent");
      GetLayer(layer_id).domain_.n_cells = 10;
      AddIsotherm({ "Nitrogen" }, ads_id, std::make_unique<HenryIsotherm>("Nitrogen"));
      AddIsotherm({ "CarbonDioxide" }, ads_id, std::make_unique<LangmuirIsotherm>("CarbonDioxide"));
      AddLinearDrivingForceModel(ads_id, "CarbonDioxide", 0.5);
      AddLinearDrivingForceModel(ads_id, "Nitrogen", 0.5);
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);

      // Upward feed, then a downward purge at a slightly lower pressure.
      AddStep("Feed", 20.0);
      {
        std::vector<std::unique_ptr<IBoundaryStream>> streams;
        streams.push_back(CreateNoValveInletStream(CreateVelocityBC(0.05), feed, 293));
        AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Feed");
      }
      AddPressureOutletBC(CreateConstantBoundaryValue(kAtm), BoundaryLocation::TOP, "Feed");
      AddStep("Purge", 10.0);
      {
        std::vector<std::unique_ptr<IBoundaryStream>> streams;
        streams.push_back(CreateNoValveInletStream(CreateVelocityBC(0.02), feed, 293));
        AddFlowBC(std::move(streams), BoundaryLocation::TOP, BoundaryDirection::INLET, "Purge");
      }
      AddPressureOutletBC(CreateConstantBoundaryValue(0.95 * kAtm), BoundaryLocation::BOTTOM, "Purge");
      ConfigureCycle(8);
      data.settings.css.method_ = CSSMethod::NONE;
    }

    // Runs the cycle; returns the solver's LOW-level messages.
    std::vector<std::string> Run(CoupledSolver& solver) {
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      std::vector<std::string> messages;
      solver.SetLogLevel(LogLevel::LOW);
      solver.SetMessageCallback([&messages](LogLevel, const std::string& msg) { messages.push_back(msg); });
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      return messages;
    }

    static const RunHealthWarning* Find(const RunHealthReport& r, RunHealthCheck check) {
      for (const auto& w : r.warnings)
        if (w.check == check) return &w;
      return nullptr;
    }

    static std::string Codes(const RunHealthReport& r) {
      std::string out;
      for (const auto& w : r.warnings) out += w.code + " (" + std::to_string(w.value) + ") ";
      return out;
    }
  };

  TEST_F(RunHealthTest, HealthyCycleIsSilent) {
    CoupledSolver solver{ data };
    const auto messages = Run(solver);
    const auto& report = solver.GetRunHealth();
    EXPECT_TRUE(report.Healthy()) << Codes(report);
    ASSERT_EQ(report.cycles.size(), 8u);
    ASSERT_EQ(report.components.size(), 2u);
    for (const auto& c : report.cycles) {
      EXPECT_LT(c.mole_fraction_sum_error, 1e-6) << "cycle " << c.cycle;
      EXPECT_GT(c.steps, 0) << "cycle " << c.cycle;
      ASSERT_EQ(c.mass_balance_error.size(), 2u);
      for (double e : c.mass_balance_error) EXPECT_LT(std::abs(e), 1e-3) << "cycle " << c.cycle;
    }
    EXPECT_TRUE(std::isnan(report.cycles.front().state_change));  // no previous cycle
    EXPECT_GE(report.cycles.back().state_change, 0.0);
    for (const auto& m : messages) EXPECT_EQ(m.find("mole fractions sum"), std::string::npos) << m;
  }

  TEST_F(RunHealthTest, ComponentSourceBreaksTheMoleFractionSum) {
    // CO2 is removed from its own balance but not from the overall one: the mole
    // fractions no longer sum to 1.
    data.model_options_.manufactured_sources.species["CarbonDioxide"] = [](double, double) { return kSumSource; };
    ConfigureCycle(2);
    CoupledSolver solver{ data };
    const auto messages = Run(solver);
    const auto& report = solver.GetRunHealth();
    const RunHealthWarning* w = Find(report, RunHealthCheck::MoleFractionSum);
    ASSERT_NE(w, nullptr) << Codes(report);
    EXPECT_EQ(w->code, "MOLE_FRACTION_SUM");
    EXPECT_GT(w->value, RunHealthThresholds::kMoleFractionSum);
    EXPECT_EQ(w->threshold, RunHealthThresholds::kMoleFractionSum);
    EXPECT_GE(w->cycle, 0);
    EXPECT_GE(w->step, 0);
    EXPECT_FALSE(w->step_name.empty());
    ASSERT_FALSE(w->suspects.empty());
    EXPECT_NE(w->suspects.front().find("advection scheme"), std::string::npos);
    EXPECT_NE(w->hint.find("upwind"), std::string::npos);
    // Logged once at the end of the run, at LOW.
    EXPECT_EQ(std::count(messages.begin(), messages.end(), w->message), 1);
  }

  TEST_F(RunHealthTest, SwitchedOffCheckIsNotReported) {
    data.model_options_.manufactured_sources.species["CarbonDioxide"] = [](double, double) { return kSumSource; };
    data.settings.warnings_.mole_fraction_sum = false;
    ConfigureCycle(2);
    CoupledSolver solver{ data };
    Run(solver);
    EXPECT_EQ(Find(solver.GetRunHealth(), RunHealthCheck::MoleFractionSum), nullptr);
    // The measure is still recorded.
    ASSERT_FALSE(solver.GetRunHealth().cycles.empty());
    EXPECT_GT(solver.GetRunHealth().cycles.back().mole_fraction_sum_error, RunHealthThresholds::kMoleFractionSum);
  }

  TEST_F(RunHealthTest, LeakKeepsTheMassBalanceOpen) {
    // CO2 disappears at a constant rate from its own and the overall balance:
    // the composition stays consistent, but the cycle balance never closes.
    data.model_options_.manufactured_sources.species["CarbonDioxide"] = [](double, double) { return -0.02; };
    data.model_options_.manufactured_sources.total = [](double, double) { return -0.02; };
    ConfigureCycle(12);
    CoupledSolver solver{ data };
    Run(solver);
    const auto& report = solver.GetRunHealth();
    EXPECT_EQ(Find(report, RunHealthCheck::MoleFractionSum), nullptr) << Codes(report);
    const RunHealthWarning* w = Find(report, RunHealthCheck::MassBalanceStuck);
    ASSERT_NE(w, nullptr) << Codes(report);
    EXPECT_EQ(w->code, "MASS_BALANCE_STUCK");
    EXPECT_EQ(w->component, "CarbonDioxide");
    EXPECT_GT(w->value, RunHealthThresholds::kStuckBalance);
    EXPECT_GE(w->cycle, RunHealthThresholds::kStuckWindow - 1);
    EXPECT_LE(report.cycles[w->cycle].state_change, RunHealthThresholds::kStuckStateChange);
  }

  TEST_F(RunHealthTest, AbsurdNonlinearToleranceRaisesStepRetries) {
    // An absurd nonlinear tolerance (1e-6 of the error-test tolerance) with
    // at most two Newton iterations per step: most attempts fail to
    // converge, yet the run finishes. (A tight or loose relative tolerance
    // alone does not do it: IDA adapts its step and stays at or below 0.15.)
    data.settings.nonlin_conv_coef = ExpressionParam{1e-6};
    data.settings.max_nonlin_iters = 2;
    ConfigureCycle(1);
    CoupledSolver solver{ data };
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    solver.IntegrateCycle(data.cycle, false);
    const auto& report = solver.GetRunHealth();
    const RunHealthWarning* w = Find(report, RunHealthCheck::StepRetries);
    ASSERT_NE(w, nullptr) << Codes(report);
    EXPECT_EQ(w->code, "STEP_RETRIES");
    EXPECT_GT(w->value, RunHealthThresholds::kStepRetryRatio);
  }

  // The log keeps settings.max_cycles_to_keep cycles of series and profiles
  // (default 1); the checks run as each cycle completes, so a log of one cycle
  // of an eight-cycle run is not a run-health problem.
  TEST_F(RunHealthTest, ALogOfOneCycleIsHealthy) {
    EXPECT_EQ(IDASettings{}.max_cycles_to_keep_, 1);
    data.settings.max_cycles_to_keep_ = 1;
    Simulation sim;
    sim.SetData(std::move(data));
    const RunResult r = sim.Run();
    EXPECT_TRUE(r.Ok()) << r.message;
    EXPECT_EQ(r.status, RunStatus::Completed);
    EXPECT_TRUE(r.healthy);
    EXPECT_TRUE(r.health_warnings.empty());
    EXPECT_EQ(sim.RunHealth().cycles.size(), 8u);
  }

  TEST_F(RunHealthTest, ChunkedRunWithALogOfOneCycleIsHealthy) {
    data.settings.max_cycles_to_keep_ = 1;
    Simulation sim;
    sim.SetData(std::move(data));
    ASSERT_TRUE(sim.Start(LogLevel::LOW));
    RunStatus st = RunStatus::Running;
    while (st == RunStatus::Running) st = sim.Advance(1000);
    EXPECT_EQ(st, RunStatus::Completed);
    const RunResult& r = sim.LastResult();
    EXPECT_TRUE(r.healthy);
    EXPECT_TRUE(r.health_warnings.empty());
  }

  // SUPERSATURATION: a small humid breakthrough (water in nitrogen) through a
  // bed that takes up little water (Henry), so the bed fills with the feed gas
  // within the first step. At 293 K p_sat(water) = 2337 Pa.
  class SupersaturationRunTest : public UserDataTest {
  protected:
    static constexpr double kAtm = 101325.0;
    // y_methanol > 0 adds methanol, a second condensable (p_sat(293 K) is
    // about 12.9 kPa), to the feed.
    void Build(double y_water, double T_wall, double y_methanol = 0.0) {
      const bool methanol = y_methanol > 0.0;
      if (methanol) AddComponents({ "Water", "Nitrogen", "Methanol" });
      else AddComponents({ "Water", "Nitrogen" });
      std::unordered_map<std::string, double> y0{ {"Water", 0.0}, {"Nitrogen", 1.0} };
      std::unordered_map<std::string, double> y_feed{ {"Water", y_water}, {"Nitrogen", 1.0 - y_water - y_methanol} };
      if (methanol) {
        y0["Methanol"] = 0.0;
        y_feed["Methanol"] = y_methanol;
      }
      AddInitialConditions(kAtm, 293, T_wall, y0);
      auto [layer_id, ads_id] = AddLayer("Adsorbent");
      GetLayer(layer_id).domain_.n_cells = 10;
      AddIsotherm({ "Nitrogen" }, ads_id, std::make_unique<HenryIsotherm>("Nitrogen"));
      AddIsotherm({ "Water" }, ads_id, std::make_unique<HenryIsotherm>("Water"));
      AddLinearDrivingForceModel(ads_id, "Water", 0.5);
      AddLinearDrivingForceModel(ads_id, "Nitrogen", 0.5);
      if (methanol) {
        AddIsotherm({ "Methanol" }, ads_id, std::make_unique<HenryIsotherm>("Methanol"));
        AddLinearDrivingForceModel(ads_id, "Methanol", 0.5);
      }
      // No heat exchange with the wall: it stays at its initial temperature.
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      AddStep("Humid feed", 30.0);
      std::vector<std::unique_ptr<IBoundaryStream>> streams;
      streams.push_back(CreateNoValveInletStream(CreateVelocityBC(0.1), y_feed, 293));
      AddFlowBC(std::move(streams), BoundaryLocation::BOTTOM, BoundaryDirection::INLET, "Humid feed");
      AddPressureOutletBC(CreateConstantBoundaryValue(kAtm), BoundaryLocation::TOP, "Humid feed");
      ConfigureCycle(2);
      data.settings.css.method_ = CSSMethod::NONE;
    }
    std::vector<std::string> Run(CoupledSolver& solver) {
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      std::vector<std::string> messages;
      solver.SetLogLevel(LogLevel::LOW);
      solver.SetMessageCallback([&messages](LogLevel, const std::string& msg) { messages.push_back(msg); });
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      return messages;
    }
    static const RunHealthWarning* Find(const RunHealthReport& r) {
      for (const auto& w : r.warnings)
        if (w.check == RunHealthCheck::Supersaturation) return &w;
      return nullptr;
    }
  };

  TEST_F(SupersaturationRunTest, HumidFeedBelowSaturationIsSilent) {
    Build(0.02, 293);  // 2027 Pa: 0.87
    CoupledSolver solver{ data };
    Run(solver);
    const auto& report = solver.GetRunHealth();
    EXPECT_EQ(Find(report), nullptr);
    ASSERT_EQ(report.cycles.size(), 2u);
    EXPECT_NEAR(report.cycles.back().supersaturation_gas, 0.87, 0.02);
    EXPECT_NEAR(report.cycles.back().supersaturation_wall, 0.87, 0.02);
  }

  TEST_F(SupersaturationRunTest, SupersaturatedFeedFiresInTheGas) {
    Build(0.03, 293);  // 3040 Pa: 1.30
    CoupledSolver solver{ data };
    const auto messages = Run(solver);
    const auto& report = solver.GetRunHealth();
    const RunHealthWarning* w = Find(report);
    ASSERT_NE(w, nullptr);
    EXPECT_EQ(w->code, "SUPERSATURATION");
    EXPECT_EQ(w->component, "Water");
    EXPECT_NEAR(w->value, 1.30, 0.03);
    EXPECT_EQ(w->threshold, RunHealthThresholds::kSupersaturation);
    EXPECT_GE(w->cycle, 0);
    EXPECT_EQ(w->step, 0);
    EXPECT_EQ(w->step_name, "Humid feed");
    EXPECT_NE(w->message.find("supersaturated in the gas"), std::string::npos) << w->message;
    EXPECT_NE(w->message.find("cell "), std::string::npos) << w->message;
    EXPECT_NE(w->hint.find("not physical"), std::string::npos) << w->hint;
    EXPECT_FALSE(solver.GetRunHealth().Healthy());
    EXPECT_EQ(std::count(messages.begin(), messages.end(), w->message), 1);
    // The start-of-run deck warning names the feed too.
    EXPECT_TRUE(std::any_of(messages.begin(), messages.end(), [](const std::string& m) {
      return m.find("inlet stream") != std::string::npos && m.find("is supersaturated") != std::string::npos;
    }));
  }

  TEST_F(SupersaturationRunTest, ColdWallFiresAtTheWallTemperature) {
    Build(0.02, 283);  // 0.87 in the gas at 293 K; p_sat(283 K) = 1228 Pa: 1.65 at the wall
    CoupledSolver solver{ data };
    Run(solver);
    const auto& report = solver.GetRunHealth();
    const RunHealthWarning* w = Find(report);
    ASSERT_NE(w, nullptr);
    EXPECT_NEAR(w->value, 1.65, 0.05);
    EXPECT_NE(w->message.find("at the wall temperature"), std::string::npos) << w->message;
    EXPECT_NE(w->message.find("(in the gas: 0.8"), std::string::npos) << w->message;
    EXPECT_LT(report.cycles.back().supersaturation_gas, 1.0);
  }

  TEST_F(SupersaturationRunTest, SwitchedOffIsNotReportedOrLogged) {
    Build(0.03, 293);
    data.settings.warnings_.supersaturation = false;
    CoupledSolver solver{ data };
    const auto messages = Run(solver);
    EXPECT_EQ(Find(solver.GetRunHealth()), nullptr);
    for (const auto& m : messages) EXPECT_EQ(m.find("supersaturated"), std::string::npos) << m;
  }

  // Condensation modelled (issue #386): the hold-up or the wall film on for
  // water removes the excess at a finite rate, so the peak measures are not
  // judged for water; the gas at the end of the step is, against
  // kSupersaturationCondensing. The reported measures still cover water.
  class CondensingSupersaturationTest : public SupersaturationRunTest {
  protected:
    void Holdup(double rate_multiplier) {
      data.fluid.holdup_.SetEnabled("Water", true);
      data.fluid.holdup_.rate_multiplier = rate_multiplier;
      // The Henry packing has no pore volume for the liquid (auto L_max = 0).
      data.settings.warnings_.liquid_holdup = false;
    }
  };

  TEST_F(CondensingSupersaturationTest, HoldupAbsorbsASupersaturatedFeed) {
    Build(0.03, 293);  // 1.30 in the feed
    Holdup(100.0);
    CoupledSolver solver{ data };
    const auto messages = Run(solver);
    const auto& report = solver.GetRunHealth();
    const RunHealthWarning* w = Find(report);
    EXPECT_EQ(w, nullptr) << w->message;
    std::printf("hold-up x100: S_gas %.4f S_wall %.4f S_step_end %.4f\n", report.cycles.back().supersaturation_gas,
                report.cycles.back().supersaturation_wall, report.cycles.back().supersaturation_step_end);
    EXPECT_GT(report.cycles.back().supersaturation_gas, 1.0);  // still reported
    EXPECT_LT(report.cycles.back().supersaturation_step_end, RunHealthThresholds::kSupersaturationCondensing);
    // No start-of-run warning for the feed either.
    for (const auto& m : messages) EXPECT_EQ(m.find("supersaturated"), std::string::npos) << m;
  }

  TEST_F(CondensingSupersaturationTest, SlowCondensationFiresAtTheStepEnd) {
    Build(0.03, 293);
    Holdup(1e-3);
    CoupledSolver solver{ data };
    Run(solver);
    const auto& report = solver.GetRunHealth();
    const RunHealthWarning* w = Find(report);
    std::printf("hold-up x0.001: S_gas %.4f S_step_end %.4f\n", report.cycles.back().supersaturation_gas,
                report.cycles.back().supersaturation_step_end);
    ASSERT_NE(w, nullptr);
    EXPECT_EQ(w->component, "Water");
    EXPECT_EQ(w->threshold, RunHealthThresholds::kSupersaturationCondensing);
    EXPECT_GT(w->value, RunHealthThresholds::kSupersaturationCondensing);
    EXPECT_NE(w->message.find("at the end of step \"Humid feed\""), std::string::npos) << w->message;
    EXPECT_NE(w->hint.find("rate multiplier"), std::string::npos) << w->hint;
  }

  TEST_F(CondensingSupersaturationTest, WallFilmCoversTheColdWall) {
    Build(0.02, 283);  // 0.87 in the gas, 1.65 at the cold wall
    data.fluid.wall_film_.SetEnabled("Water", true);
    CoupledSolver solver{ data };
    Run(solver);
    const auto& report = solver.GetRunHealth();
    const RunHealthWarning* w = Find(report);
    EXPECT_EQ(w, nullptr) << w->message;
    EXPECT_GT(report.cycles.back().supersaturation_wall, 1.0);  // still reported
  }

  TEST_F(CondensingSupersaturationTest, AnUncondensedSecondVapourStillFires) {
    Build(0.03, 293, 0.15);  // water 1.30, methanol about 1.18
    Holdup(100.0);
    CoupledSolver solver{ data };
    const auto messages = Run(solver);
    const RunHealthWarning* w = Find(solver.GetRunHealth());
    ASSERT_NE(w, nullptr);
    EXPECT_EQ(w->component, "Methanol");
    EXPECT_EQ(w->threshold, RunHealthThresholds::kSupersaturation);
    EXPECT_NE(w->message.find("supersaturated in the gas"), std::string::npos) << w->message;
    // The start-of-run warning names methanol and not water.
    bool methanol = false;
    for (const auto& m : messages) {
      if (m.find("is supersaturated") == std::string::npos) continue;
      EXPECT_EQ(m.find("Water at"), std::string::npos) << m;
      methanol = methanol || m.find("Methanol at") != std::string::npos;
    }
    EXPECT_TRUE(methanol);
  }

  // LIQUID_HOLDUP: a closed bed of saturated humid nitrogen on an inert
  // packing that starts wet (initial.liquid_holdup): the hold-up stays near
  // its initial value, so the measures are set by L0, L_max and the pore
  // volume. At 300 K rho_L,sat(water) = 55.3 kmol/m3.
  class LiquidHoldupRunTest : public UserDataTest {
  protected:
    void Build(double L0, double max_holdup, double ep) {
      AddComponents({ "Water", "Nitrogen" });
      const double y_sat = SaturationPressure("Water", 300.0) / 1.0e5;
      AddInitialConditions(1.0e5, 300, 300, { {"Water", y_sat}, {"Nitrogen", 1.0 - y_sat} });
      auto [layer_id, ads_id] = AddLayer("Inert");
      GetLayer(layer_id).domain_.n_cells = 10;
      GetLayer(layer_id).domain_.length = 0.2;
      GetAdsorbent(ads_id).ep_ = ep;
      AddConstantInternalHeatTransferCoefficientModel(0.0, layer_id);
      AddConstantExternalHeatTransferCoefficientModel(0.0, layer_id);
      data.fluid.holdup_.SetEnabled("Water", true);
      data.fluid.holdup_.max_holdup = max_holdup;
      data.ic.liquid_holdup = L0;
      AddStep("Hold", 10.0);
      AddClosedBC(BoundaryLocation::BOTTOM, "Hold");
      AddClosedBC(BoundaryLocation::TOP, "Hold");
      ConfigureCycle(2);
      data.settings.css.method_ = CSSMethod::NONE;
    }
    std::vector<std::string> Run(CoupledSolver& solver) {
      std::string error;
      EXPECT_TRUE(data.PerformChecks(error)) << error;
      std::vector<std::string> messages;
      solver.SetLogLevel(LogLevel::LOW);
      solver.SetMessageCallback([&messages](LogLevel, const std::string& msg) { messages.push_back(msg); });
      EXPECT_GE(solver.IntegrateCycle(data.cycle, false), 0);
      return messages;
    }
    static const RunHealthWarning* Find(const RunHealthReport& r) {
      for (const auto& w : r.warnings)
        if (w.check == RunHealthCheck::LiquidHoldup) return &w;
      return nullptr;
    }
  };

  TEST_F(LiquidHoldupRunTest, SmallHoldupIsSilent) {
    Build(1.0, 0.0, 0.37);  // auto L_max = 0.63 * 0.37 * 55.3e3 = 12.9e3 mol/m3
    CoupledSolver solver{ data };
    Run(solver);
    const auto& report = solver.GetRunHealth();
    EXPECT_EQ(Find(report), nullptr);
    ASSERT_EQ(report.cycles.size(), 2u);
    EXPECT_NEAR(report.cycles.back().liquid_holdup_ratio, 1.0 / 12.9e3, 1e-5);
    EXPECT_LT(report.cycles.back().liquid_volume_fraction, 1e-4);
  }

  TEST_F(LiquidHoldupRunTest, HoldupOverTheMaximumFires) {
    Build(5.0, 1.0, 0.37);
    CoupledSolver solver{ data };
    const auto messages = Run(solver);
    const RunHealthWarning* w = Find(solver.GetRunHealth());
    ASSERT_NE(w, nullptr);
    EXPECT_EQ(w->code, "LIQUID_HOLDUP");
    EXPECT_EQ(w->component, "Water");
    EXPECT_NEAR(w->value, 5.0, 0.05);
    EXPECT_EQ(w->threshold, RunHealthThresholds::kLiquidHoldupRatio);
    EXPECT_EQ(w->step_name, "Hold");
    EXPECT_NE(w->message.find("times its maximum"), std::string::npos) << w->message;
    EXPECT_NE(w->message.find("cell "), std::string::npos) << w->message;
    EXPECT_FALSE(solver.GetRunHealth().Healthy());
    EXPECT_EQ(std::count(messages.begin(), messages.end(), w->message), 1);
  }

  TEST_F(LiquidHoldupRunTest, AutoMaximumIsTheFreePoreVolume) {
    Build(50.0, 0.0, 0.001);  // auto L_max = 0.63 * 0.001 * 55.3e3 = 34.9 mol/m3
    CoupledSolver solver{ data };
    Run(solver);
    const RunHealthWarning* w = Find(solver.GetRunHealth());
    ASSERT_NE(w, nullptr);
    EXPECT_NEAR(w->value, 50.0 / 34.9, 0.03);
    EXPECT_NE(w->message.find("auto"), std::string::npos) << w->message;
  }

  TEST_F(LiquidHoldupRunTest, LiquidFillingTheVoidFires) {
    Build(500.0, 1e5, 0.37);  // 500 / 55.3e3 / 0.603 = 1.5 % of the void
    CoupledSolver solver{ data };
    Run(solver);
    const RunHealthWarning* w = Find(solver.GetRunHealth());
    ASSERT_NE(w, nullptr);
    EXPECT_EQ(w->threshold, RunHealthThresholds::kLiquidVolumeFraction);
    EXPECT_NEAR(w->value, 0.015, 0.001);
    EXPECT_NE(w->message.find("of the bed's void"), std::string::npos) << w->message;
  }

  TEST_F(LiquidHoldupRunTest, SwitchedOffIsNotReported) {
    Build(5.0, 1.0, 0.37);
    data.settings.warnings_.liquid_holdup = false;
    CoupledSolver solver{ data };
    Run(solver);
    EXPECT_EQ(Find(solver.GetRunHealth()), nullptr);
    EXPECT_TRUE(std::isnan(solver.GetRunHealth().cycles.back().liquid_holdup_ratio));
  }

  TEST(RunHealth, EveryCodeHasASwitchedManifestEntry) {
    for (int i = 0; i < static_cast<int>(std::size(kRunHealthCodeList)); ++i) {
      const auto check = static_cast<RunHealthCheck>(i);
      EXPECT_STREQ(RunHealthCode(check), kRunHealthCodeList[i]);
      const auto& defs = WarningDefinitions();
      const auto it = std::find_if(defs.begin(), defs.end(),
                                   [&](const WarningDefinition& w) { return w.code == RunHealthCode(check); });
      ASSERT_NE(it, defs.end()) << RunHealthCode(check);
      EXPECT_TRUE(it->default_on);
    }
  }

} // namespace adsim
