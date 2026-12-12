// test_parallel_batches.cpp
//
// Batched evaluation (SimulationOptimizerSettings::parallel_batches,
// sensitivity::EvaluateSamples): every run of a batch warm-starts from the
// cache as it was when the batch began, and the final states are cached after
// the batch in order, so one thread and three threads give bit-identical
// results:
//
//  * OptimizeSimulation: the seed point batch, then dlib's start (random
//    points until it holds max(3, dims) evaluations), and the cold re-run of
//    the optimum; with warm starts off, the batches give the default mode's
//    points and results;
//  * OptimizeSimulationFront: the seed point and Latin hypercube start, and
//    the cold re-runs of the front;
//  * EvaluateSamples: a batch on an empty cache runs cold, the next batch
//    warm-starts from it;
//  * a batch can be stopped part-way (OptimisationRun::Stop).
//
// The suite name puts these tests in the ThreadSanitizer job's filter
// (WarmStartCache.*). Coarse grid, short runs (fast tier).

#include <cmath>
#include <cstring>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/simulation.h"
#include "adsim/solver/optimisation.h"
#include "adsim/solver/optimisation_driver.h"
#include "adsim/solver/sensitivity.h"
#include "adsim/solver/state_cache.h"

namespace adsim {

namespace {

std::string ReadDeck(const std::string& name) {
  std::ifstream f("../examples/decks/" + name);
  std::stringstream s;
  s << f.rdbuf();
  return s.str();
}

// Bit-identical doubles (NaN equal to NaN).
bool Same(double a, double b) { return std::memcmp(&a, &b, sizeof a) == 0; }

void ExpectSameValues(const std::vector<double>& a, const std::vector<double>& b, const std::string& what) {
  ASSERT_EQ(a.size(), b.size()) << what;
  for (size_t i = 0; i < a.size(); ++i) EXPECT_TRUE(Same(a[i], b[i])) << what << "[" << i << "]: " << a[i] << " vs " << b[i];
}

void ExpectSameEvaluation(const OptimizationEvaluation& a, const OptimizationEvaluation& b, const std::string& what) {
  EXPECT_EQ(a.index, b.index) << what;
  ExpectSameValues(a.x, b.x, what + ".x");
  EXPECT_TRUE(Same(a.cost, b.cost)) << what << ".cost: " << a.cost << " vs " << b.cost;
  ExpectSameValues(a.objectives, b.objectives, what + ".objectives");
  EXPECT_TRUE(Same(a.violation, b.violation)) << what;
  EXPECT_EQ(a.status, b.status) << what;
  EXPECT_EQ(a.accepted, b.accepted) << what;
  EXPECT_EQ(a.warm, b.warm) << what;
  EXPECT_TRUE(Same(a.distance, b.distance)) << what;
  EXPECT_EQ(a.note, b.note) << what;
  EXPECT_EQ(a.cycles_run, b.cycles_run) << what;
  EXPECT_EQ(a.css_reached, b.css_reached) << what;
}

struct Problem {
  std::string deck;
  std::string component;
  double t = 0.0;
  std::vector<OptimizationVariable> vars;
};

Problem TSA() {
  Problem p;
  p.deck = ReadDeck("Illustrative_TSA_13X.json");
  Simulation sim = Simulation::FromJson(p.deck);
  for (const auto& k : sim.Data().kpi_config.per_component)
    if (k.tracked) p.component = k.product_component;
  p.t = sim.GetParameter("step[1].time");
  p.vars = {{"step[1].time", 0.7 * p.t, 1.3 * p.t}};
  return p;
}

// Warm-started, to CSS (so the cache fills; a loose CSS tolerance keeps the
// runs short), on a coarse grid. Three evaluations.
SimulationOptimizerSettings Batched(int threads) {
  SimulationOptimizerSettings s;
  s.n_init_samples = 2;
  s.n_iterations = 1;
  s.warm_start = true;
  s.settings = {{"layer[1].cells", "6"}, {"css.state_tolerance", "1e-3"}};
  s.parallel_batches = true;
  s.threads = threads;
  return s;
}

}  // namespace

TEST(WarmStartCache, ParallelBatchesOptimiseAlikeOnOneAndThreeThreads) {
  const Problem p = TSA();
  ASSERT_FALSE(p.deck.empty());
  ASSERT_FALSE(p.component.empty());
  OptimizationCostFunction cost;
  cost.AddObjective(p.component, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);

  SimulationOptimizerSettings one = Batched(1);
  one.seed_points = {{p.t}};
  SimulationOptimizerSettings three = one;
  three.threads = 3;
  const SimulationOptimizationResult a = OptimizeSimulation(p.deck, p.vars, cost, one);
  const SimulationOptimizationResult b = OptimizeSimulation(p.deck, p.vars, cost, three);

  ASSERT_EQ(a.evaluations.size(), 3u);
  ASSERT_EQ(b.evaluations.size(), 3u);
  for (size_t i = 0; i < a.evaluations.size(); ++i)
    ExpectSameEvaluation(a.evaluations[i], b.evaluations[i], "evaluation " + std::to_string(i));
  ExpectSameValues(a.x, b.x, "x");
  EXPECT_TRUE(Same(a.cost, b.cost));
  EXPECT_TRUE(Same(a.search_cost, b.search_cost));
  EXPECT_EQ(a.best_index, b.best_index);
  ASSERT_TRUE(a.rerun_cold);
  ASSERT_TRUE(b.rerun_cold);
  ExpectSameEvaluation(a.cold, b.cold, "cold");

  // The seed point runs alone (cold), then dlib's two start points form one
  // batch: both start from the seed's state, not from each other.
  for (const auto& e : a.evaluations) ASSERT_TRUE(e.accepted) << e.message;
  EXPECT_EQ(a.evaluations[0].x, std::vector<double>{p.t});
  EXPECT_FALSE(a.evaluations[0].warm);
  EXPECT_TRUE(a.evaluations[1].warm);
  EXPECT_TRUE(a.evaluations[2].warm);
  EXPECT_NEAR(a.evaluations[1].distance, std::abs(a.evaluations[1].x[0] - p.t) / (0.6 * p.t), 1e-12);
  EXPECT_NEAR(a.evaluations[2].distance, std::abs(a.evaluations[2].x[0] - p.t) / (0.6 * p.t), 1e-12);

  // The batches ask dlib for the points that one at a time gives: with warm
  // starts off (no cache, so nothing else differs) the default mode agrees
  // bit for bit.
  SimulationOptimizerSettings cold_default;
  cold_default.n_init_samples = 3;
  cold_default.n_iterations = 2;
  cold_default.warm_start = false;
  cold_default.rerun_cold = false;
  cold_default.cycles = 3;
  cold_default.settings = {{"layer[1].cells", "6"}};
  SimulationOptimizerSettings cold_batched = cold_default;
  cold_batched.parallel_batches = true;
  cold_batched.threads = 3;
  const SimulationOptimizationResult c = OptimizeSimulation(p.deck, p.vars, cost, cold_default);
  const SimulationOptimizationResult d = OptimizeSimulation(p.deck, p.vars, cost, cold_batched);
  ASSERT_EQ(c.evaluations.size(), d.evaluations.size());
  for (size_t i = 0; i < c.evaluations.size(); ++i)
    ExpectSameEvaluation(c.evaluations[i], d.evaluations[i], "cold evaluation " + std::to_string(i));
  ExpectSameValues(c.x, d.x, "cold x");
}

TEST(WarmStartCache, ParallelBatchesFindTheSameFrontOnOneAndThreeThreads) {
  const Problem p = TSA();
  ASSERT_FALSE(p.deck.empty());
  // Opposite objectives: every accepted evaluation is on the front.
  OptimizationCostFunction cost;
  cost.AddObjective(p.component, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  cost.AddObjective(p.component, KPIType::RECOVERY, 1.0, ObjectiveDirection::MINIMIZE);

  SimulationOptimizerSettings one = Batched(1);
  one.rerun_front_cold = true;
  SimulationOptimizerSettings three = one;
  three.threads = 3;
  const SimulationParetoResult a = OptimizeSimulationFront(p.deck, p.vars, cost, one);
  const SimulationParetoResult b = OptimizeSimulationFront(p.deck, p.vars, cost, three);

  ASSERT_EQ(a.evaluations.size(), 3u);
  ASSERT_EQ(b.evaluations.size(), 3u);
  for (size_t i = 0; i < a.evaluations.size(); ++i)
    ExpectSameEvaluation(a.evaluations[i], b.evaluations[i], "evaluation " + std::to_string(i));
  EXPECT_EQ(a.front, b.front);
  ASSERT_TRUE(a.rerun_cold);
  ASSERT_EQ(a.cold.size(), a.front.size());
  ASSERT_EQ(b.cold.size(), b.front.size());
  for (size_t i = 0; i < a.cold.size(); ++i) {
    ExpectSameEvaluation(a.cold[i], b.cold[i], "cold " + std::to_string(i));
    EXPECT_FALSE(a.cold[i].warm);
  }
  // The Latin hypercube start (two points) is one batch on an empty cache:
  // both cold. The search's own point then warm-starts.
  EXPECT_FALSE(a.evaluations[0].warm);
  EXPECT_FALSE(a.evaluations[1].warm);
  EXPECT_TRUE(a.evaluations[2].warm) << a.evaluations[2].note;
}

TEST(WarmStartCache, AParallelBatchStopsPartWay) {
  const Problem p = TSA();
  ASSERT_FALSE(p.deck.empty());
  OptimizationCostFunction cost;
  cost.AddObjective(p.component, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  cost.AddObjective(p.component, KPIType::RECOVERY, 1.0, ObjectiveDirection::MINIMIZE);
  for (int threads : {1, 3}) {
    SimulationOptimizerSettings s = Batched(threads);
    OptimisationRun run(p.deck, p.vars, cost, s, OptimisationMethod::PARETO);
    ASSERT_TRUE(run.Start()) << run.Message();
    EXPECT_EQ(run.Advance(1), RunStatus::Running);
    run.Stop();
    EXPECT_EQ(run.Status(), RunStatus::Cancelled);
    const SimulationParetoResult& r = run.FrontResult();
    EXPECT_TRUE(r.cancelled);
    EXPECT_LE(r.evaluations.size(), 3u);
    for (size_t i = 0; i < r.evaluations.size(); ++i) EXPECT_EQ(r.evaluations[i].index, static_cast<int>(i));
  }
  // Destroyed while a batch runs: the workers are stopped and joined.
  SimulationOptimizerSettings s = Batched(3);
  auto run = std::make_unique<OptimisationRun>(p.deck, p.vars, cost, s, OptimisationMethod::PARETO);
  ASSERT_TRUE(run->Start());
  run->Advance(1);
  run.reset();
}

TEST(WarmStartCache, ABatchOfSamplesIsTheSameOnOneAndThreeThreads) {
  const std::string deck = ReadDeck("Illustrative_TSA_13X.json");
  Simulation sim = Simulation::FromJson(deck);
  const std::string path = "step[1].time";
  const std::vector<sensitivity::Input> inputs = {sensitivity::Relative(path, sim.GetParameter(path), 0.1)};
  const std::vector<sensitivity::Output> outputs = sensitivity::DefaultOutputs(sim.Data());
  ASSERT_FALSE(outputs.empty());
  sensitivity::RunPolicy policy;
  policy.settings = {{"layer[1].cells", "6"}, {"css.state_tolerance", "1e-3"}};

  const std::vector<std::vector<double>> keys = {{0.2}, {0.5}, {0.8}};
  std::vector<std::vector<double>> rows;
  for (const auto& k : keys) rows.push_back({inputs[0].Quantile(k[0])});
  const std::vector<std::vector<double>> next_keys = {{0.35}, {0.65}};
  std::vector<std::vector<double>> next_rows;
  for (const auto& k : next_keys) next_rows.push_back({inputs[0].Quantile(k[0])});

  std::vector<std::vector<sensitivity::SampleOutcome>> runs;
  for (int threads : {1, 3}) {
    CycleStateCache cache;
    auto first = sensitivity::EvaluateSamples(deck, inputs, rows, outputs, policy, {}, &cache, keys, threads);
    ASSERT_EQ(first.size(), 3u);
    EXPECT_EQ(cache.Size(), 3u);
    for (const auto& o : first) {
      ASSERT_TRUE(o.accepted) << o.message;
      EXPECT_FALSE(o.warm);  // an empty cache when the batch began
    }
    auto second = sensitivity::EvaluateSamples(deck, inputs, next_rows, outputs, policy, {}, &cache, next_keys, threads);
    for (const auto& o : second) {
      ASSERT_TRUE(o.accepted) << o.message;
      EXPECT_TRUE(o.warm);
    }
    first.insert(first.end(), second.begin(), second.end());
    runs.push_back(std::move(first));
  }
  ASSERT_EQ(runs[0].size(), runs[1].size());
  for (size_t i = 0; i < runs[0].size(); ++i) {
    const auto& a = runs[0][i];
    const auto& b = runs[1][i];
    ExpectSameValues(a.outputs, b.outputs, "sample " + std::to_string(i));
    EXPECT_EQ(a.warm, b.warm);
    EXPECT_TRUE(Same(a.distance, b.distance));
    EXPECT_EQ(a.cycles_run, b.cycles_run);
    EXPECT_EQ(a.note, b.note);
  }

  // Without a cache every sample runs cold and matches EvaluateSample.
  const auto cold = sensitivity::EvaluateSamples(deck, inputs, {rows[1]}, outputs, policy, {}, nullptr, {}, 2);
  const auto single = sensitivity::EvaluateSample(deck, inputs, rows[1], outputs, policy);
  ASSERT_EQ(cold.size(), 1u);
  ExpectSameValues(cold[0].outputs, single.outputs, "cold sample");

  CycleStateCache cache;
  EXPECT_THROW(sensitivity::EvaluateSamples(deck, inputs, rows, outputs, policy, {}, &cache, {{0.5}}, 2),
               std::invalid_argument);
  EXPECT_THROW(sensitivity::EvaluateSamples(deck, inputs, {{1.0, 2.0}}, outputs, policy), std::invalid_argument);
  EXPECT_THROW(sensitivity::EvaluateSamples(deck, inputs, rows, outputs, policy, {}, nullptr, {}, 0),
               std::invalid_argument);
}

}  // namespace adsim
