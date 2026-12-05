// test_optimisation_variables.cpp
//
// Decision variables of OptimizeSimulation that are not plain registry values:
//
//  * a deck user variable (variable[<name>]) that a step time is written in:
//    the search over it gives the same candidates and costs as the search
//    over the step time itself;
//  * a call-level variable (a bare name) with an assignment that writes the
//    step time from it: the deck text is not changed, the assigned values are
//    reported, and the costs again match the direct search;
//  * a log-scale variable stays in its bounds and is reported in its own
//    units;
//  * the set-up checks of the new options.
//
// The TSA example on a coarse grid, cold runs, two evaluations each (fast
// tier): the tests are about how the candidates reach the deck.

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

SimulationOptimizerSettings Tiny() {
  SimulationOptimizerSettings s;
  s.n_init_samples = 2;
  s.n_iterations = 0;
  s.warm_start = false;
  s.rerun_cold = false;
  s.cycles = 3;
  s.settings = {{"layer[1].cells", "6"}};
  return s;
}

struct Fixture {
  std::string deck;
  std::string component;
  double t = 0.0;
  OptimizationCostFunction cost;
};

Fixture Load() {
  Fixture f;
  f.deck = ReadDeck("Illustrative_TSA_13X.json");
  Simulation sim = Simulation::FromJson(f.deck);
  for (const auto& c : sim.Data().kpi_config.per_component)
    if (c.tracked) f.component = c.product_component;
  f.t = sim.GetParameter("step[1].time");
  f.cost.AddObjective(f.component, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  return f;
}

}  // namespace

TEST(OptimisationVariables, DeckUserVariableIsADecisionVariable) {
  const Fixture f = Load();
  ASSERT_FALSE(f.deck.empty());
  ASSERT_FALSE(f.component.empty());

  // The recipe: the step time written as an expression of a user variable.
  Simulation sim = Simulation::FromJson(f.deck);
  UserVariable v;
  v.name = "t_ads";
  v.value = f.t;
  v.unit_category = UnitCategory::Time;
  sim.Data().variable_registry.Add(v);
  sim.RefreshParameters();
  sim.SetParameterText("step[1].time", "t_ads");
  const std::string with_variable = sim.ToJson();

  const std::vector<OptimizationVariable> by_variable = {{"variable[t_ads]", 0.8 * f.t, 1.2 * f.t}};
  CheckOptimization(with_variable, by_variable, f.cost, Tiny());
  const SimulationOptimizationResult a = OptimizeSimulation(with_variable, by_variable, f.cost, Tiny());
  const SimulationOptimizationResult b =
      OptimizeSimulation(f.deck, {{"step[1].time", 0.8 * f.t, 1.2 * f.t}}, f.cost, Tiny());
  ASSERT_EQ(a.evaluations.size(), 2u);
  ASSERT_EQ(b.evaluations.size(), 2u);
  EXPECT_NE(a.evaluations[0].x, a.evaluations[1].x);
  for (size_t i = 0; i < 2; ++i) {
    EXPECT_TRUE(a.evaluations[i].accepted) << a.evaluations[i].message;
    EXPECT_EQ(a.evaluations[i].x, b.evaluations[i].x);
    EXPECT_EQ(a.evaluations[i].cost, b.evaluations[i].cost);  // the step time followed the variable
  }
  // A variable defined by a formula is not a decision variable.
  sim.Data().variable_registry.Find("t_ads")->value_expr = std::to_string(f.t) + " * 1";
  sim.RefreshParameters();
  EXPECT_THROW(CheckOptimization(sim.ToJson(), by_variable, f.cost, Tiny()), std::invalid_argument);
}

TEST(OptimisationVariables, CallLevelVariableWritesTheAssignedValues) {
  const Fixture f = Load();
  ASSERT_FALSE(f.component.empty());

  SimulationOptimizerSettings s = Tiny();
  s.assign = {{"step[1].time", std::to_string(f.t) + " * stretch"}};
  const std::vector<OptimizationVariable> vars = {{"stretch", 0.8, 1.2}};
  CheckOptimization(f.deck, vars, f.cost, s);
  const SimulationOptimizationResult a = OptimizeSimulation(f.deck, vars, f.cost, s);
  const SimulationOptimizationResult b =
      OptimizeSimulation(f.deck, {{"step[1].time", 0.8 * f.t, 1.2 * f.t}}, f.cost, Tiny());
  ASSERT_EQ(a.evaluations.size(), 2u);
  for (size_t i = 0; i < 2; ++i) {
    const auto& e = a.evaluations[i];
    EXPECT_TRUE(e.accepted) << e.message;
    ASSERT_EQ(e.assigned.size(), 1u);
    EXPECT_GE(e.x[0], 0.8);
    EXPECT_LE(e.x[0], 1.2);
    EXPECT_NEAR(e.assigned[0], e.x[0] * f.t, 1e-9 * f.t);
    // The same normalised candidates as the direct search, so the same runs.
    EXPECT_NEAR(e.assigned[0], b.evaluations[i].x[0], 1e-9 * f.t);
    EXPECT_NEAR(e.cost, b.evaluations[i].cost, 1e-6);
  }
  // The deck text is not changed: the original still has no such variable.
  EXPECT_FALSE(Simulation::FromJson(f.deck).Data().variable_registry.Contains("stretch"));

  // An assignment may also write a deck user variable (as its formula): the
  // recipe's step time follows it.
  {
    Simulation sim = Simulation::FromJson(f.deck);
    UserVariable v;
    v.name = "t_ads";
    v.value = f.t;
    sim.Data().variable_registry.Add(v);
    sim.RefreshParameters();
    sim.SetParameterText("step[1].time", "t_ads");
    SimulationOptimizerSettings sv = Tiny();
    sv.assign = {{"variable[t_ads]", std::to_string(f.t) + " * stretch"}};
    const SimulationOptimizationResult d = OptimizeSimulation(sim.ToJson(), vars, f.cost, sv);
    ASSERT_EQ(d.evaluations.size(), 2u);
    for (size_t i = 0; i < 2; ++i) {
      EXPECT_TRUE(d.evaluations[i].accepted) << d.evaluations[i].message;
      EXPECT_NEAR(d.evaluations[i].assigned[0], a.evaluations[i].assigned[0], 1e-9 * f.t);
      EXPECT_NEAR(d.evaluations[i].cost, a.evaluations[i].cost, 1e-6);
    }
  }

  // The optimum is re-run cold with the same assignment.
  s.rerun_cold = true;
  const SimulationOptimizationResult c = OptimizeSimulation(f.deck, vars, f.cost, s);
  ASSERT_TRUE(c.rerun_cold);
  ASSERT_EQ(c.cold.assigned.size(), 1u);
  EXPECT_NEAR(c.cold.assigned[0], c.x[0] * f.t, 1e-9 * f.t);
}

TEST(OptimisationVariables, LogScaleVariableStaysInItsBounds) {
  const Fixture f = Load();
  ASSERT_FALSE(f.component.empty());
  SimulationOptimizerSettings s = Tiny();
  s.n_init_samples = 3;
  s.warm_start = true;  // the cache is keyed by the log10 coordinates
  s.cycles = 0;         // and keeps only states that reached CSS
  const std::vector<OptimizationVariable> vars = {{"step[1].time", 0.5 * f.t, 2.0 * f.t, true}};
  const SimulationOptimizationResult r = OptimizeSimulation(f.deck, vars, f.cost, s);
  ASSERT_EQ(r.evaluations.size(), 3u);
  for (const auto& e : r.evaluations) {
    EXPECT_TRUE(e.accepted) << e.message;
    EXPECT_GE(e.x[0], 0.5 * f.t * (1 - 1e-12));
    EXPECT_LE(e.x[0], 2.0 * f.t * (1 + 1e-12));
  }
  for (size_t i = 1; i < r.evaluations.size(); ++i) {
    // Distances are in the log coordinates scaled to [0, 1]: never above 1.
    EXPECT_TRUE(r.evaluations[i].warm) << r.evaluations[i].note;
    EXPECT_LE(r.evaluations[i].distance, 1.0 + 1e-12);
  }
  EXPECT_GE(r.best_index, 0);
}

TEST(OptimisationVariables, SetUpChecks) {
  const Fixture f = Load();
  ASSERT_FALSE(f.component.empty());
  const auto& deck = f.deck;
  const auto& cost = f.cost;
  auto with = [](std::vector<std::pair<std::string, std::string>> assign) {
    SimulationOptimizerSettings s = Tiny();
    s.assign = std::move(assign);
    return s;
  };
  const std::string time = std::to_string(f.t) + " * k";

  EXPECT_TRUE(IsCallLevelVariable("feed_per_cycle"));
  EXPECT_TRUE(IsCallLevelVariable("_x1"));
  EXPECT_FALSE(IsCallLevelVariable("step[1].time"));
  EXPECT_FALSE(IsCallLevelVariable("cycle.number_of_cycles"));
  EXPECT_FALSE(IsCallLevelVariable("1x"));
  EXPECT_FALSE(IsCallLevelVariable(""));

  // A bare name that no assignment uses (a typo of a path, say).
  EXPECT_THROW(CheckOptimization(deck, {{"k", 0.8, 1.2}}, cost, Tiny()), std::invalid_argument);
  EXPECT_THROW(CheckOptimization(deck, {{"k", 0.8, 1.2}}, cost, with({{"step[1].time", std::to_string(f.t) + " * kk"}})),
               std::invalid_argument);
  // A reserved name.
  EXPECT_THROW(CheckOptimization(deck, {{"T", 0.8, 1.2}}, cost, with({{"step[1].time", "T"}})), std::invalid_argument);
  // Listed twice.
  EXPECT_THROW(CheckOptimization(deck, {{"k", 0.8, 1.2}, {"k", 0.8, 1.2}}, cost, with({{"step[1].time", time}})),
               std::invalid_argument);
  // An assignment to a decision variable, to an unknown path, twice, or that does not evaluate.
  EXPECT_THROW(CheckOptimization(deck, {{"k", 0.8, 1.2}, {"step[1].time", 1, 2}}, cost, with({{"step[1].time", time}})),
               std::invalid_argument);
  EXPECT_THROW(CheckOptimization(deck, {{"k", 0.8, 1.2}}, cost, with({{"step[999].time", time}})),
               std::invalid_argument);
  EXPECT_THROW(CheckOptimization(deck, {{"k", 0.8, 1.2}}, cost, with({{"step[1].time", time}, {"step[1].time", time}})),
               std::invalid_argument);
  EXPECT_THROW(CheckOptimization(deck, {{"k", 0.8, 1.2}}, cost, with({{"step[1].time", "k * (("}})),
               std::invalid_argument);
  // Log scale needs positive bounds.
  EXPECT_THROW(CheckOptimization(deck, {{"step[1].time", 0.0, f.t, true}}, cost, Tiny()), std::invalid_argument);
  // The valid set-ups.
  EXPECT_NO_THROW(CheckOptimization(deck, {{"k", 0.8, 1.2}}, cost, with({{"step[1].time", time}})));
  EXPECT_NO_THROW(CheckOptimization(deck, {{"k", 0.8, 1.2, true}}, cost, with({{"step[1].time", time}})));
}

}  // namespace adsim
