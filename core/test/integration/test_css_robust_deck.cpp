// End-to-end check of the cyclic-steady-state stopping rule on a bundled deck.
//
// Perez2019_A (examples/decks) uses End-of-cycle state with the default state
// tolerance and consecutive cycles (its fixture below was saved with Mass
// Balance (Per-Component) and the state test, and loads as End-of-cycle
// state). Under the balance-only,
// single-cycle rule it stops at cycle 42 (0-based) with the CO2 recovery
// 1.4e-3 short of its converged value (2026-12-03, 298 K ambient; 43 and
// 1.3e-3 at 293 K); with the robust rule it must stop close to the
// 1000-cycle values below (a run with the CSS check off, measured for this
// test; it stops at cycle 67, 1e-6 and 3.6e-5 from them). Loading pre-rule decks is covered in test_css_stopping_rule.cpp.

#include <cmath>
#include <string>

#include <gtest/gtest.h>

#include "adsim/simulation.h"

namespace adsim {

  namespace {
    // CO2, cycle 1000 (0-based 999), re-measured with the gas held in the bed
    // voids only (particle_void_fraction 0, as the paper's balances), and again
    // with each component's own dispersion coefficient (2026-11-17; 0.9953381
    // and 0.5959616 with one D_m for every component), and again with the
    // ambient and wall ends at 298 K (2026-12-03; 0.9951911 and 0.5932204 at
    // 293 K). Cycle 699 agrees to 1e-9 in purity and 2.4e-7 in recovery.
    constexpr double kConvergedPurity = 0.9956901;
    constexpr double kConvergedRecovery = 0.5997262;

    // The converged values above, and the cycle counts the tests expect, are
    // those of the deck's earlier form: upwind on 30 cells from a clean N2 bed.
    // The test is about the stopping rule, not the grid or the start, so it
    // keeps that form (the shipped deck now runs WENO on 80 cells from a
    // feed-loaded bed and reaches CSS sooner).
    Simulation LoadPerez2019A() {
      // The deck before 2026-12-05 (N2 start, measured adsorption pressures): the
      // test checks the CSS rule, not the paper.
      Simulation sim = Simulation::FromFile("test/fixtures/legacy/Perez2019_A_feed_loaded.json");
      sim.Data().settings.advection_scheme_ = AdvectionScheme::Upwind;
      for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = 30;
      sim.Data().ic.mole_fraction["CarbonDioxide"] = ExpressionParam{0.0};
      sim.Data().ic.mole_fraction["Nitrogen"] = ExpressionParam{1.0};
      return sim;
    }

    // Returns a pointer into `kpis`: keep the vector alive while it is used
    // (a temporary from sim.KPIs() is freed at the end of the statement).
    const KPIRecord* CarbonDioxide(const std::vector<KPIRecord>& kpis) {
      for (const auto& k : kpis)
        if (k.component == "CarbonDioxide") return &k;
      return nullptr;
    }
  }  // namespace

  TEST(CSSRobustDeck, Perez2019AStopsNearTheConvergedKPIs) {
    Simulation sim = LoadPerez2019A();
    auto& css = sim.Data().settings.css;
    ASSERT_EQ(css.method_, CSSMethod::END_OF_CYCLE_STATE);
    EXPECT_DOUBLE_EQ(css.state_tolerance_.Get(), CyclicSteadyState::kDefaultStateTolerance);
    EXPECT_EQ(css.consecutive_cycles_, CyclicSteadyState::kDefaultConsecutiveCycles);

    sim.Data().cycle.number_of_cycles_ = 300;
    RunResult run = sim.Run();
    ASSERT_TRUE(run.Ok()) << run.message;
    ASSERT_TRUE(run.css_reached);
    EXPECT_GT(run.css_cycle, 50);

    // On failure, say which cycles are logged and what each one's KPIs are.
    std::string diag = "css_cycle " + std::to_string(run.css_cycle) + ", last logged " +
                       std::to_string(sim.LastCycle()) + "; KPI config:";
    for (const auto& cfg : sim.Data().kpi_config.per_component)
      diag += " [" + cfg.product_component + " tracked " + std::to_string(cfg.tracked) + " feed " +
              std::to_string(cfg.feed_endpoints.size()) + " product " +
              std::to_string(cfg.product_endpoints.size()) + "]";
    diag += "; log molar masses:";
    for (const auto& [name, m] : sim.Log().sys_data.molar_mass) diag += " " + name + "=" + std::to_string(m);
    diag += "; logged cycles:";
    for (int c : sim.Cycles()) {
      const auto cycle_kpis = sim.KPIs(c);  // keep the vector alive: CarbonDioxide points into it
      const KPIRecord* k = CarbonDioxide(cycle_kpis);
      diag += " " + std::to_string(c);
      if (k) diag += "(valid " + std::to_string(k->valid) + ", purity " + std::to_string(k->purity) +
                     ", recovery " + std::to_string(k->recovery) + ")";
    }

    const auto kpis = sim.KPIs(-1);  // keep the vector alive: CarbonDioxide points into it
    const KPIRecord* co2 = CarbonDioxide(kpis);
    ASSERT_NE(co2, nullptr) << diag;
    EXPECT_NEAR(co2->purity, kConvergedPurity, 1e-4) << diag;
    EXPECT_NEAR(co2->recovery, kConvergedRecovery, 1e-4) << diag;

    // The last record is the stopping cycle: the state change within its
    // tolerance on every cycle of the window, which the log holds. The balance
    // is recorded as a diagnostic, far inside the deprecated method's band.
    const auto history = sim.CSSHistory();
    ASSERT_GE(static_cast<int>(history.size()), css.CyclesToLog());
    const CSSRecord& last = history.back();
    EXPECT_EQ(last.cycle, run.css_cycle);
    EXPECT_TRUE(last.converged);
    EXPECT_EQ(last.passing_cycles, CyclicSteadyState::kDefaultConsecutiveCycles);
    EXPECT_LE(last.error, last.tolerance);
    EXPECT_DOUBLE_EQ(last.error, last.state_change);
    EXPECT_LE(last.state_change, last.state_tolerance);
    EXPECT_LT(last.balance_error, 5e-3);
    for (size_t i = 0; i + 1 < history.size(); ++i) EXPECT_FALSE(history[i].converged) << i;
  }

  TEST(CSSRobustDeck, Perez2019AWithTheOldRuleStopsEarly) {
    // The deprecated balance method (balance-only) on one cycle: it passes
    // long before the KPIs settle (kept to document why it is deprecated).
    Simulation sim = LoadPerez2019A();
    auto& css = sim.Data().settings.css;
    css.method_ = CSSMethod::MASS_BALANCE_COMPONENT;
    css.consecutive_cycles_ = 1;
    sim.Data().settings.max_cycles_to_keep_ = 1;
    sim.Data().cycle.number_of_cycles_ = 300;
    RunResult run = sim.Run();
    ASSERT_TRUE(run.Ok()) << run.message;
    ASSERT_TRUE(run.css_reached);
    EXPECT_LT(run.css_cycle, 50);
    const auto kpis = sim.KPIs(-1);
    const KPIRecord* co2 = CarbonDioxide(kpis);
    ASSERT_NE(co2, nullptr);
    ASSERT_TRUE(co2->valid);
    EXPECT_GT(std::abs(co2->recovery - kConvergedRecovery), 5e-4);
    EXPECT_EQ(sim.Cycles().size(), 2u);  // the last cycle and one earlier
    // The state change is still recorded, as a diagnostic.
    const auto history = sim.CSSHistory();
    ASSERT_FALSE(history.empty());
    EXPECT_TRUE(std::isfinite(history.back().state_change));
    EXPECT_EQ(history.back().state_tolerance, 0.0);
  }

}  // namespace adsim
