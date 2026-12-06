/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// A lifetime objective on the illustrative DAC TVSA degradation deck
// (examples/decks/Illustrative_DAC_TVSA_Degradation.json; see
// test_dac_tvsa_degradation.cpp for the deck and its per-cycle numbers).
//
// ILLUSTRATIVE ONLY. The qualitative result of a degradation-aware cycle
// optimisation (Snackers et al., RSC Sustainability 2026,
// doi:10.1039/d6su00583g): the cooling end temperature (variable T_cool_end)
// that minimises the lifetime cost is lower when the sorbent ages than when
// it does not. A cooler end costs a longer cycle and a lower fresh
// productivity, but slows the oxidation at the first air contact; without
// ageing only the cost counts and the optimum moves to the hot end of the
// range.
//
// The deck as shipped, with a 2.5-year plant life, a sorbent fill every year
// at 50 per kg (the deck prices no sorbent) and epochs of at most 5 %
// activity change. Each case is a 1-D search over [40, 90] C minimising
// cost_per_kg_life; the case without ageing sets the mechanism's
// pre-exponential factor to 0. The numbers are printed. Measured (Linux,
// release; ~95 s in all, ~10 s per lifetime run with ageing, < 1 s without):
//
//   T_cool_end [C]           40      47.5    51.7    56.5    65      78.1    90
//   ageing     [per kg]      23155   23068   23045   23025   23104   23531   -
//   no ageing  [per kg]      -       -       20030   -       19775   19576   19430
//
//   optimum with ageing 56.5 C (23025 per kg), without 89.5 C (19425 per kg).
//
// The ageing curve is shallow near its minimum (0.6 % between 40 and 56 C),
// so the bounds below are loose. The paper's degradation-aware optimum is
// 46.8 C for its own cost model; this deck prices no heat or cooling.

#include <cstdio>
#include <filesystem>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/degradation.h"
#include "adsim/simulation.h"
#include "adsim/solver/optimisation.h"

namespace adsim {

namespace {

const std::filesystem::path kDeck =
    std::filesystem::path("..") / "examples" / "decks" / "Illustrative_DAC_TVSA_Degradation.json";
const std::string kCO2 = "CarbonDioxide";
constexpr double kC = 273.15;

std::string DeckJson(bool ageing) {
  Simulation sim = Simulation::FromFile((std::filesystem::current_path() / kDeck).string());
  sim.SetParameter("cost.plant_life_years", 2.5);
  sim.SetParameter("cost.adsorbent_replacement_years", 1.0);
  sim.SetParameter("lifetime.max_activity_change", 0.05);
  UserData& d = sim.Data();
  d.lifetime.replacement_rule = LifetimeReplacementRule::Interval;
  bool found = false;
  std::vector<AdsorbentID> ids;
  for (const auto& [id, ads] : d.adsorbent_directory.GetAll()) ids.push_back(id);
  for (AdsorbentID id : ids) {
    d.cost_estimator.adsorbent_cost_per_kg[id] = 50.0;
    for (auto& m : d.adsorbent_directory.Get(id).degradation_.mechanisms_) {
      auto* r = dynamic_cast<PowerLawRate*>(m.rate_.get());
      if (!r) continue;
      found = true;
      if (!ageing) r->pre_exp_factor_.SetExpr("0");
    }
  }
  EXPECT_TRUE(found);
  sim.RefreshParameters();
  return sim.ToJson();
}

struct Optimum {
  double t_cool_end_C = 0.0;
  double cost = 0.0;
};

Optimum Search(bool ageing) {
  OptimizationCostFunction cost;
  cost.AddObjective(kCO2, KPIType::COST_PER_KG_LIFE, 1.0, ObjectiveDirection::MINIMIZE);
  SimulationOptimizerSettings st;
  st.n_init_samples = 3;
  st.n_iterations = 5;
  st.on_evaluation = [&](const OptimizationEvaluation& e) {
    std::printf("  %s T_cool_end %.2f C: cost_per_kg_life %.5g (%s, %d CSS cycles, %.1f s)\n",
                ageing ? "ageing   " : "no ageing", e.x[0] - kC, e.cost, RunStatusName(e.status), e.cycles_run,
                e.wall_time_s);
  };
  const SimulationOptimizationResult r =
      OptimizeSimulation(DeckJson(ageing), {{"variable[T_cool_end]", kC + 40.0, kC + 90.0}}, cost, st);
  EXPECT_FALSE(r.cancelled);
  EXPECT_TRUE(r.lifetime);
  if (r.lifetime) EXPECT_TRUE(r.lifetime->Ok()) << r.lifetime->message;
  for (const auto& e : r.evaluations) EXPECT_TRUE(e.accepted) << e.message;
  std::printf("  %s optimum: T_cool_end %.2f C, cost_per_kg_life %.5g\n", ageing ? "ageing   " : "no ageing",
              r.x[0] - kC, r.cost);
  return {r.x[0] - kC, r.cost};
}

}  // namespace

// Slow tier: two 1-D searches of 8 lifetime runs each (~95 s).
TEST(DacTvsaLifetimeOptimisationSlow, AgeingLowersTheOptimalCoolingEndTemperature) {
  const Optimum aged = Search(true);
  const Optimum fresh = Search(false);
  // Without ageing the hot end of the range is best (the shortest cycle).
  EXPECT_GT(fresh.t_cool_end_C, 85.0);
  // With ageing the optimum is inside the range and clearly cooler, and the
  // life costs more.
  EXPECT_GT(aged.t_cool_end_C, 45.0);
  EXPECT_LT(aged.t_cool_end_C, 70.0);
  EXPECT_LT(aged.t_cool_end_C, fresh.t_cool_end_C - 15.0);
  EXPECT_GT(aged.cost, 1.1 * fresh.cost);
}

}  // namespace adsim
