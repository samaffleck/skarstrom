// test_optimisation_front.cpp
//
// OptimizeSimulationFront and seed points on the TSA example (coarse grid,
// short runs; fast tier). The fronts are known by construction:
//
//  * maximise and minimise the same KPI: no candidate dominates another, so
//    every accepted evaluation is on the front;
//  * maximise one KPI twice: the front is the single best evaluation;
//  * a constraint that no candidate meets: the front is empty.
//
// Also: the seed points are evaluated first (both modes), the search
// warm-starts, on_evaluation sees every run, and rerun_front_cold re-runs
// each front point.

#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/simulation.h"
#include "adsim/solver/optimisation.h"

namespace adsim {

namespace {

std::string ReadDeck(const std::string& name) {
  std::ifstream f("../examples/decks/" + name);
  std::stringstream s;
  s << f.rdbuf();
  return s.str();
}

SimulationOptimizerSettings Small() {
  SimulationOptimizerSettings s;
  s.n_init_samples = 3;
  s.n_iterations = 2;
  s.warm_start = false;
  s.rerun_cold = false;
  s.cycles = 3;
  s.settings = {{"layer[1].cells", "6"}};
  return s;
}

}  // namespace

TEST(OptimisationFront, KnownFrontsSeedsAndColdReRuns) {
  const std::string deck = ReadDeck("Illustrative_TSA_13X.json");
  ASSERT_FALSE(deck.empty());
  Simulation sim = Simulation::FromJson(deck);
  std::string c;
  for (const auto& k : sim.Data().kpi_config.per_component)
    if (k.tracked) c = k.product_component;
  ASSERT_FALSE(c.empty());
  const double t = sim.GetParameter("step[1].time");
  const std::vector<OptimizationVariable> vars = {{"step[1].time", 0.7 * t, 1.3 * t}};

  // Opposite objectives on one KPI: every accepted evaluation is on the front.
  OptimizationCostFunction opposite;
  opposite.AddObjective(c, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  opposite.AddObjective(c, KPIType::RECOVERY, 1.0, ObjectiveDirection::MINIMIZE);
  SimulationOptimizerSettings s = Small();
  s.seed_points = {{t}};
  int calls = 0;
  s.on_evaluation = [&](const OptimizationEvaluation&) { ++calls; };
  const SimulationParetoResult r = OptimizeSimulationFront(deck, vars, opposite, s);
  ASSERT_EQ(r.evaluations.size(), 5u);
  EXPECT_EQ(calls, 5);
  EXPECT_EQ(r.evaluations[0].x, std::vector<double>{t});  // the seed point first
  ASSERT_EQ(r.objectives.size(), 2u);
  int accepted = 0;
  for (const auto& e : r.evaluations) {
    ASSERT_TRUE(e.accepted) << e.message;
    ASSERT_EQ(e.objectives.size(), 2u);
    EXPECT_EQ(e.objectives[0], e.objectives[1]);
    EXPECT_EQ(e.violation, 0.0);
    ++accepted;
  }
  // Distinct candidates; equal recoveries would collapse to one point.
  EXPECT_EQ(static_cast<int>(r.front.size()), accepted);
  // Ordered by the first objective as searched (-recovery): recovery falls.
  for (size_t i = 1; i < r.front.size(); ++i)
    EXPECT_LE(r.evaluations[r.front[i]].objectives[0], r.evaluations[r.front[i - 1]].objectives[0]);
  EXPECT_FALSE(r.rerun_cold);

  // One KPI twice: the front is the best evaluation alone; re-run it cold.
  OptimizationCostFunction twice;
  twice.AddObjective(c, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  twice.AddObjective(c, KPIType::RECOVERY, 2.0, ObjectiveDirection::MAXIMIZE);
  SimulationOptimizerSettings w = Small();
  w.warm_start = true;
  w.cycles = 0;  // to CSS, so the cache fills
  w.rerun_front_cold = true;
  const SimulationParetoResult b = OptimizeSimulationFront(deck, vars, twice, w);
  ASSERT_EQ(b.front.size(), 1u);
  double best = -1.0;
  for (const auto& e : b.evaluations) best = std::max(best, e.objectives[0]);
  EXPECT_EQ(b.evaluations[b.front[0]].objectives[0], best);
  for (size_t i = 1; i < b.evaluations.size(); ++i) EXPECT_TRUE(b.evaluations[i].warm) << b.evaluations[i].note;
  ASSERT_TRUE(b.rerun_cold);
  ASSERT_EQ(b.cold.size(), 1u);
  EXPECT_FALSE(b.cold[0].warm);
  EXPECT_EQ(b.cold[0].x, b.evaluations[b.front[0]].x);
  EXPECT_NEAR(b.cold[0].objectives[0], best, 100.0 * sim.GetParameter("css.state_tolerance"));

  // A constraint nothing meets: no feasible point, an empty front.
  OptimizationCostFunction impossible = opposite;
  impossible.AddConstraint(c, KPIType::RECOVERY, 2.0, 1.0, ConstraintSense::GREATER_OR_EQUAL);
  const SimulationParetoResult none = OptimizeSimulationFront(deck, vars, impossible, Small());
  EXPECT_TRUE(none.front.empty());
  for (const auto& e : none.evaluations) EXPECT_GT(e.violation, 0.0);

  // One objective is not a front; seed points are checked.
  OptimizationCostFunction single;
  single.AddObjective(c, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  EXPECT_THROW(OptimizeSimulationFront(deck, vars, single, Small()), std::invalid_argument);
  SimulationOptimizerSettings bad = Small();
  bad.seed_points = {{2.0 * t}};
  EXPECT_THROW(CheckOptimization(deck, vars, single, bad), std::invalid_argument);
  bad.seed_points = {{t, t}};
  EXPECT_THROW(CheckOptimization(deck, vars, single, bad), std::invalid_argument);
}

TEST(OptimisationFront, SeedPointsInTheSingleObjectiveSearch) {
  const std::string deck = ReadDeck("Illustrative_TSA_13X.json");
  Simulation sim = Simulation::FromJson(deck);
  std::string c;
  for (const auto& k : sim.Data().kpi_config.per_component)
    if (k.tracked) c = k.product_component;
  const double t = sim.GetParameter("step[1].time");
  const std::vector<OptimizationVariable> vars = {{"step[1].time", 0.7 * t, 1.3 * t}};
  OptimizationCostFunction cost;
  cost.AddObjective(c, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);

  SimulationOptimizerSettings s = Small();
  s.seed_points = {{0.9 * t}, {1.1 * t}};
  const SimulationOptimizationResult r = OptimizeSimulation(deck, vars, cost, s);
  ASSERT_EQ(r.evaluations.size(), 5u);  // the seed points count towards the budget
  EXPECT_EQ(r.evaluations[0].x, std::vector<double>{0.9 * t});
  EXPECT_EQ(r.evaluations[1].x, std::vector<double>{1.1 * t});
  ASSERT_GE(r.best_index, 0);
  for (const auto& e : r.evaluations) EXPECT_LE(r.search_cost, e.cost);
  EXPECT_EQ(r.x, r.evaluations[r.best_index].x);

  // Only seed points: the best of them is the answer.
  s.n_init_samples = 1;
  s.n_iterations = 1;
  const SimulationOptimizationResult only = OptimizeSimulation(deck, vars, cost, s);
  ASSERT_EQ(only.evaluations.size(), 2u);
  EXPECT_EQ(only.search_cost, std::min(only.evaluations[0].cost, only.evaluations[1].cost));

  // Without seed points the search is the one it always was.
  const SimulationOptimizationResult a = OptimizeSimulation(deck, vars, cost, Small());
  SimulationOptimizerSettings same = Small();
  same.random_seed = 7;  // not used by the single-objective search
  const SimulationOptimizationResult b = OptimizeSimulation(deck, vars, cost, same);
  for (size_t i = 0; i < a.evaluations.size(); ++i) EXPECT_EQ(a.evaluations[i].x, b.evaluations[i].x);
}

}  // namespace adsim
