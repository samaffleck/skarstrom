// test_optimisation_driver.cpp
//
// The chunked optimisation driver (OptimisationRun, optimisation_driver.h)
// and the pieces it is built from:
//
//  * GlobalSearch (ask/tell) asks for the same points as dlib's
//    find_min_global (GlobalOptimizer) and returns the same optimum, with and
//    without dlib's log scaling and initial evaluations; ParetoSearch::Next
//    gives the same points as ParetoSearch::Run.
//  * On a deck, the driver's evaluations, warm starts, optimum and cold
//    confirmation are those of the blocking loop the engine used before
//    (GlobalOptimizer over runs through RunWithStateCache), bit for bit, and
//    do not depend on the chunk length.
//  * Operating limits in the cost (the violation of a pressure limit relative
//    to its target, healthy_css as 1 or 0, an undefined measure as the
//    penalty cost) and in the feasibility rule.
//  * The problem JSON, the progress rows and the result JSON; the problem
//    manifest; Stop.
//
// The TSA example on a coarse grid with a few cycles (fast tier): the tests
// are about the driver, not the optimum.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <gtest/gtest.h>

#include <cereal/external/rapidjson/document.h>

#include "adsim/objects/manifests.h"
#include "adsim/simulation.h"
#include "adsim/solver/optimisation.h"
#include "adsim/solver/optimisation_driver.h"
#include "adsim/solver/pareto.h"
#include "adsim/solver/state_cache.h"

namespace adsim {

namespace {

std::string ReadDeck(const std::string& name) {
  std::ifstream f("../examples/decks/" + name);
  std::stringstream s;
  s << f.rdbuf();
  return s.str();
}

// A slow analytic objective: each evaluation takes longer than dlib needs to
// propose the next point, so its sampling effort (which follows the two
// times) stays at the default in both loops, as it does for a simulation.
double Slow(double v) {
  std::this_thread::sleep_for(std::chrono::milliseconds(5));
  return v;
}

double Bowl(const std::vector<double>& x) {
  double f = 0.0;
  for (size_t i = 0; i < x.size(); ++i) f += (std::log10(x[i]) - 0.3 * static_cast<double>(i + 1)) * (std::log10(x[i]) - 0.3 * static_cast<double>(i + 1));
  return f;
}

struct Searched {
  std::vector<std::vector<double>> asked;
  std::vector<double> x;
  double cost = 0.0;
};

// find_min_global through GlobalOptimizer.
Searched Reference(const std::vector<double>& lower, const std::vector<double>& upper, int calls,
                   const std::vector<std::vector<double>>& init_x = {}, const std::vector<double>& init_y = {}) {
  Searched s;
  OptimizerSettings st;
  st.n_init_samples = calls;
  st.n_iterations = 0;
  GlobalOptimizer opt(lower, upper, [&](const std::vector<double>& x) {
    s.asked.push_back(x);
    return Slow(Bowl(x));
  }, st);
  if (!init_x.empty()) opt.SetInitialEvaluations(init_x, init_y);
  s.x = opt.OptimizeParameters();
  s.cost = opt.GetBestValue();
  return s;
}

Searched AskTell(const std::vector<double>& lower, const std::vector<double>& upper, int calls,
                 const std::vector<std::vector<double>>& init_x = {}, const std::vector<double>& init_y = {}) {
  Searched s;
  GlobalSearch search(lower, upper, calls, init_x, init_y);
  while (!search.Done()) {
    const std::vector<double> x = search.Ask();
    EXPECT_EQ(search.Ask(), x);  // asked once per evaluation
    s.asked.push_back(x);
    const auto t0 = std::chrono::steady_clock::now();
    const double y = Slow(Bowl(x));
    search.Tell(y, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
  }
  s.x = search.BestX();
  s.cost = search.BestCost();
  return s;
}

struct TsaDeck {
  std::string deck;
  std::string component;
  double t = 0.0;
};

TsaDeck Tsa() {
  TsaDeck d;
  d.deck = ReadDeck("Illustrative_TSA_13X.json");
  Simulation sim = Simulation::FromJson(d.deck);
  for (const auto& c : sim.Data().kpi_config.per_component)
    if (c.tracked) d.component = c.product_component;
  d.t = sim.GetParameter("step[1].time");
  return d;
}

constexpr int kCells = 6;
constexpr int kCycles = 30;

}  // namespace

// ---- the searches -------------------------------------------------------------------

TEST(OptimisationDriver, GlobalSearchAsksWhatFindMinGlobalAsks) {
  // Linear bounds, then a variable dlib searches in its logarithm (bounds
  // spanning 1000x), then initial evaluations.
  const std::vector<double> lo1 = {1.0, 1.0}, hi1 = {10.0, 10.0};
  const std::vector<double> lo2 = {1.0, 0.5}, hi2 = {5000.0, 10.0};
  for (const auto& [lo, hi] : {std::pair{lo1, hi1}, std::pair{lo2, hi2}}) {
    const Searched ref = Reference(lo, hi, 14);
    const Searched got = AskTell(lo, hi, 14);
    ASSERT_EQ(got.asked.size(), 14u);
    EXPECT_EQ(got.asked, ref.asked);
    EXPECT_EQ(got.x, ref.x);
    EXPECT_EQ(got.cost, ref.cost);
  }
  const std::vector<std::vector<double>> init = {{2.0, 3.0}, {40.0, 5.0}};
  const std::vector<double> init_y = {Bowl(init[0]), std::numeric_limits<double>::quiet_NaN()};
  const Searched ref = Reference(lo2, hi2, 8, init, init_y);
  const Searched got = AskTell(lo2, hi2, 8, init, init_y);
  EXPECT_EQ(got.asked, ref.asked);
  EXPECT_EQ(got.x, ref.x);
  EXPECT_EQ(got.cost, ref.cost);
}

TEST(OptimisationDriver, ParetoAskTellGivesTheRunsPoints) {
  auto f = [](const std::vector<double>& x) {
    ParetoPoint p;
    p.f = {x[0] * x[0] + x[1], (x[0] - 1.0) * (x[0] - 1.0) + 0.5 * x[1]};
    p.violation = x[1] > 0.8 ? x[1] - 0.8 : 0.0;
    p.ok = true;
    return p;
  };
  ParetoSearchSettings st;
  st.n_init_samples = 4;
  st.evaluations = 12;
  st.random_seed = 7;
  ParetoSearch run({0.0, 0.0}, {1.0, 1.0}, f, st);
  run.AddSeedPoint({0.5, 0.5});
  const std::vector<ParetoPoint> ref = run.Run();

  ParetoSearch ask({0.0, 0.0}, {1.0, 1.0}, nullptr, st);
  ask.AddSeedPoint({0.5, 0.5});
  std::vector<ParetoPoint> done;
  std::vector<double> x;
  while (ask.Next(done, x)) {
    ParetoPoint p = f(x);
    p.x = x;
    done.push_back(std::move(p));
  }
  ASSERT_EQ(done.size(), ref.size());
  for (size_t i = 0; i < done.size(); ++i) EXPECT_EQ(done[i].x, ref[i].x) << i;
}

// ---- operating limits in the cost ------------------------------------------------

TEST(OptimisationDriver, OperatingLimitsInTheCost) {
  OptimizationCostFunction cost;
  cost.AddObjective("CarbonDioxide", KPIType::RECOVERY, 2.0, ObjectiveDirection::MAXIMIZE);
  PerComponentKPIValues kpis;
  kpis["CarbonDioxide"][KPIType::RECOVERY] = 0.8;
  // Without limits the measures are not read.
  EXPECT_DOUBLE_EQ(cost.ComputeCost(kpis), -1.6);

  cost.AddLimit(OptimisationLimit::FLUIDISATION, 1.0, 10.0);
  cost.AddLimit(OptimisationLimit::MIN_PRESSURE, 1e4, 5.0);
  cost.AddLimit(OptimisationLimit::PRESSURE_DROP, 2e4, 3.0);
  cost.AddLimit(OptimisationLimit::HEALTHY_CSS, 0.0, 7.0);
  LimitMeasures m;
  m.fluidisation = 1.25;              // 0.25 over: raw
  m.min_pressure = 8e3;               // 2 kPa under a 10 kPa floor: 0.2
  m.pressure_drop_per_metre = 1.5e4;  // holds
  m.healthy = 1.0;
  m.css = 0.0;                        // healthy_css = 0: violated by 1
  EXPECT_DOUBLE_EQ(cost.ComputeCost(kpis, &m), -1.6 + 10.0 * 0.25 + 5.0 * 0.2 + 7.0 * 1.0);
  EXPECT_DOUBLE_EQ(cost.Violation(kpis, &m), 0.25 + 0.2 + 1.0);
  m.css = 1.0;
  m.fluidisation = 0.5;
  m.min_pressure = 2e4;
  EXPECT_DOUBLE_EQ(cost.ComputeCost(kpis, &m), -1.6);
  EXPECT_EQ(cost.Violation(kpis, &m), 0.0);
  // An undefined measure: the penalty cost, an infinite violation.
  m.pressure_drop_per_metre = std::numeric_limits<double>::quiet_NaN();
  EXPECT_EQ(cost.ComputeCost(kpis, &m), kOptimisationPenaltyCost);
  EXPECT_TRUE(std::isinf(cost.Violation(kpis, &m)));
  EXPECT_EQ(cost.ComputeCost(kpis), kOptimisationPenaltyCost);

  // The measures of a report: the extremes over the steps.
  OperatingLimitsReport report;
  StepOperatingSummary a, b;
  a.max_approach_to_fluidisation = 0.4;
  a.min_pressure = 5e4;
  a.max_pressure_drop_per_metre = 3e3;
  b.max_approach_to_fluidisation = 0.9;
  b.min_pressure = 2e4;
  report.steps = {a, b};
  const LimitMeasures r = MeasureLimits(report, true, false);
  EXPECT_EQ(r.fluidisation, 0.9);
  EXPECT_EQ(r.min_pressure, 2e4);
  EXPECT_EQ(r.pressure_drop_per_metre, 3e3);
  EXPECT_EQ(r.Value(OptimisationLimit::HEALTHY_CSS), 0.0);
  EXPECT_THROW(OptimisationLimitFromKey("fluidization"), std::invalid_argument);
  EXPECT_EQ(OptimisationLimitFromKey("pressure_drop"), OptimisationLimit::PRESSURE_DROP);
}

TEST(OptimisationDriver, KpiKeys) {
  for (size_t i = 0; i < std::size(kKPITypeList); ++i) {
    const auto t = static_cast<KPIType>(i);
    if (t == KPIType::LCOC) continue;
    EXPECT_EQ(KPITypeFromKey(KPITypeKey(t)), t) << KPITypeKey(t);
  }
  EXPECT_EQ(KPITypeFromKey("electrical_energy"), KPIType::ENERGY_CONSUMPTION);
  EXPECT_EQ(KPITypeFromKey("life:cost_per_kg_life"), KPIType::COST_PER_KG_LIFE);
  EXPECT_EQ(KPITypeFromKey("life:ncrc_life"), KPIType::NCRC_LIFE);
  EXPECT_EQ(KPITypeFromKey("life:productivity_life"), KPIType::PRODUCTIVITY_LIFE);
  EXPECT_EQ(KPITypeFromKey("life:product_kg"), KPIType::PRODUCT_KG_LIFE);
  EXPECT_EQ(KPITypeFromKey("sorbent_used_kg"), KPIType::SORBENT_USED_KG_LIFE);
  EXPECT_THROW(KPITypeFromKey("life:replacements"), std::invalid_argument);
  EXPECT_THROW(KPITypeFromKey("life:purity"), std::invalid_argument);
  EXPECT_THROW(KPITypeFromKey("lcoc"), std::invalid_argument);
  EXPECT_THROW(KPITypeFromKey("purty"), std::invalid_argument);
}

// ---- the problem JSON ----------------------------------------------------------------

TEST(OptimisationDriver, ParsesAProblem) {
  const OptimisationProblem p = ParseOptimisationProblem(R"({
    "variables": [{"path": "step[1].time", "lower": 60, "upper": 150},
                  {"path": "rate", "lower": 0.1, "upper": 10, "scale": "log"}],
    "objectives": [{"component": "CarbonDioxide", "metric": "recovery", "direction": "max", "weight": 2},
                   {"component": "CarbonDioxide", "metric": "life:cost_per_kg_life", "direction": "min"}],
    "constraints": [{"component": "CarbonDioxide", "metric": "purity", "sense": ">=", "target": 0.9, "penalty": 10}],
    "limits": [{"kind": "fluidisation", "target": 1, "penalty": 4}, {"kind": "healthy_css", "penalty": 2}],
    "options": {"method": "pareto", "evaluations": 12, "init_samples": 4, "seed": 9, "warm_start": false,
                "rerun_cold": false, "require_css": true, "cycles": 20, "cache_capacity": 8,
                "settings": {"layer[1].cells": 6, "css.state_tolerance": "1e-5"},
                "assign": {"step[2].time": "2 * rate"}, "seed_points": [[100, 1]],
                "lifetime": {"replacement": "interval", "fixed_cycles": 5}}
  })");
  ASSERT_EQ(p.variables.size(), 2u);
  EXPECT_EQ(p.variables[0].path, "step[1].time");
  EXPECT_EQ(p.variables[0].upper, 150.0);
  EXPECT_FALSE(p.variables[0].log_scale);
  EXPECT_TRUE(p.variables[1].log_scale);
  const auto objectives = p.cost.OrderedObjectives();
  ASSERT_EQ(objectives.size(), 2u);
  EXPECT_EQ(objectives[0].weight, 2.0);
  EXPECT_EQ(objectives[1].type, KPIType::COST_PER_KG_LIFE);
  EXPECT_EQ(objectives[1].direction, ObjectiveDirection::MINIMIZE);
  ASSERT_EQ(p.cost.GetConstraints().size(), 1u);
  ASSERT_EQ(p.cost.GetLimits().size(), 2u);
  EXPECT_EQ(p.cost.GetLimits()[1].kind, OptimisationLimit::HEALTHY_CSS);
  EXPECT_EQ(p.method, OptimisationMethod::PARETO);
  EXPECT_EQ(p.settings.n_init_samples, 4);
  EXPECT_EQ(p.settings.n_iterations, 8);
  EXPECT_EQ(p.settings.random_seed, 9u);
  EXPECT_FALSE(p.settings.warm_start);
  EXPECT_TRUE(p.settings.require_css);
  EXPECT_EQ(p.settings.cycles, 20);
  EXPECT_EQ(p.settings.cache_capacity, 8u);
  ASSERT_EQ(p.settings.settings.size(), 2u);
  EXPECT_EQ(p.settings.settings[0].second, "6");
  ASSERT_EQ(p.settings.assign.size(), 1u);
  ASSERT_EQ(p.settings.seed_points.size(), 1u);
  EXPECT_EQ(p.settings.lifetime.replacement_rule, LifetimeReplacementRule::Interval);
  EXPECT_EQ(p.settings.lifetime.fixed_cycles, 5);

  // The defaults are SimulationOptimizerSettings'.
  const OptimisationProblem d = ParseOptimisationProblem(
      R"({"variables": [{"path": "step[1].time", "lower": 1, "upper": 2}],
          "objectives": [{"component": "CarbonDioxide", "metric": "purity"}]})");
  const SimulationOptimizerSettings defaults;
  EXPECT_EQ(d.method, OptimisationMethod::MAXLIPO);
  EXPECT_EQ(d.settings.n_init_samples, defaults.n_init_samples);
  EXPECT_EQ(d.settings.n_iterations, defaults.n_iterations);
  EXPECT_EQ(d.settings.warm_start, defaults.warm_start);
  EXPECT_EQ(d.settings.rerun_cold, defaults.rerun_cold);
  EXPECT_EQ(d.cost.OrderedObjectives()[0].direction, ObjectiveDirection::MAXIMIZE);

  for (const char* bad : {
           "[]", "{\"objectives\": []}",
           R"({"variables": [{"path": "a", "lower": 1}], "objectives": []})",
           R"({"variables": [], "objectives": [{"component": "C", "metric": "purty"}]})",
           R"({"variables": [], "objectives": [], "limits": [{"kind": "vacuum", "target": 1}]})",
           R"({"variables": [], "objectives": [], "limits": [{"kind": "min_pressure"}]})",
           R"({"variables": [], "objectives": [], "options": {"method": "nsga"}})",
           R"({"variables": [], "objectives": [], "constraints": [{"component": "C", "metric": "purity", "sense": ">", "target": 1}]})"}) {
    EXPECT_THROW(ParseOptimisationProblem(bad), std::invalid_argument) << bad;
  }
}

TEST(OptimisationDriver, ProblemManifest) {
  rapidjson::Document doc;
  const std::string text = OptimisationProblemManifest();
  doc.Parse(text.c_str());
  ASSERT_FALSE(doc.HasParseError());
  for (const char* key : {"sections", "metrics", "limits", "methods", "row_fields"}) EXPECT_TRUE(doc.HasMember(key)) << key;
  for (const char* key : {"variables", "objectives", "constraints", "limits", "options"})
    EXPECT_TRUE(doc["sections"].HasMember(key)) << key;
  ASSERT_EQ(doc["limits"].Size(), std::size(kOptimisationLimitList));
  for (rapidjson::SizeType i = 0; i < doc["limits"].Size(); ++i)
    EXPECT_EQ(std::string(doc["limits"][i]["key"].GetString()), kOptimisationLimitList[i]);
  // Every metric key parses, a lifetime one also as life:<key>; every metric
  // says which way is better.
  std::vector<std::string> lifetime;
  std::map<std::string, std::string> better;
  for (const auto& m : doc["metrics"].GetArray()) {
    const std::string key = m["key"].GetString();
    EXPECT_NO_THROW(KPITypeFromKey(key));
    better[key] = m["better"].GetString();
    if (std::string(m["kind"].GetString()) != "lifetime") continue;
    lifetime.push_back(key);
    EXPECT_EQ(KPITypeFromKey("life:" + key), KPITypeFromKey(key));
    EXPECT_NE(better[key], "none") << key;
  }
  EXPECT_EQ(lifetime, (std::vector<std::string>{"cost_per_kg_life", "cost_per_kg_life_undiscounted",
                                                "net_removed_kg_life", "net_removal_efficiency_life", "ncrc_life",
                                                "ncrc_life_undiscounted", "productivity_life", "energy_per_kg_life",
                                                "thermal_per_kg_life", "product_kg", "sorbent_used_kg"}));
  EXPECT_EQ(better["purity"], "higher");
  EXPECT_EQ(better["productivity_life"], "higher");
  EXPECT_EQ(better["sorbent_used_kg"], "lower");
  EXPECT_EQ(better["end_pressure_bottom"], "none");
  // The option defaults are the settings'.
  const SimulationOptimizerSettings d;
  for (const auto& f : doc["sections"]["options"]["fields"].GetArray()) {
    if (std::string(f["key"].GetString()) == "evaluations")
      EXPECT_EQ(f["default"].GetDouble(), d.n_init_samples + d.n_iterations);
    if (std::string(f["key"].GetString()) == "warm_start") EXPECT_EQ(f["default"].GetBool(), d.warm_start);
  }
}

// ---- the pressure drop per metre ------------------------------------------------------

// StepOperatingSummary::max_pressure_drop_per_metre is the largest
// |P(z_last) - P(z_first)| / (z_last - z_first) of the pressure profile over
// the logged times of the step (the measure front ends computed from
// Simulation::Profile).
TEST(OptimisationDriver, PressureDropPerMetreIsTheProfiles) {
  const TsaDeck d = Tsa();
  Simulation sim = Simulation::FromJson(d.deck);
  sim.SetParameterText("layer[1].cells", "6");
  ASSERT_TRUE(sim.Run({.cycles = 2}).Ok());
  const OperatingLimitsReport report = sim.OperatingLimits(-1);
  ASSERT_EQ(report.steps.size(), sim.StepNames().size());
  bool positive = false;
  for (const auto& s : report.steps) {
    const AxialProfile p = sim.Profile("pressure", {}, -1, s.step);
    ASSERT_GE(p.cols, 2u);
    const double length = p.z[p.cols - 1] - p.z[0];
    double best = std::numeric_limits<double>::quiet_NaN();
    for (size_t t = 0; t < p.rows; ++t) {
      const double dp = std::abs(p.values[t * p.cols + p.cols - 1] - p.values[t * p.cols]) / length;
      if (std::isfinite(dp) && !(dp <= best)) best = dp;
    }
    EXPECT_EQ(s.max_pressure_drop_per_metre, best) << s.step_name;
    positive = positive || best > 0.0;
  }
  EXPECT_TRUE(positive);
}

// ---- the driver on a deck ----------------------------------------------------------

// The engine's loop before the driver: find_min_global (GlobalOptimizer)
// over blocking runs through RunWithStateCache, the cost from the last
// cycle's KPIs, then a cold run of the optimum. The driver must give the
// same evaluations, bit for bit, in short chunks too.
TEST(OptimisationDriver, MatchesTheBlockingLoopInAnyChunks) {
  const TsaDeck d = Tsa();
  ASSERT_FALSE(d.component.empty());
  const double lo = 0.7 * d.t, hi = 1.3 * d.t;
  OptimizationCostFunction cost;
  cost.AddObjective(d.component, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  cost.AddConstraint(d.component, KPIType::PURITY, 0.9, 10.0, ConstraintSense::GREATER_OR_EQUAL);
  const int evaluations = 4;

  struct Ev {
    std::vector<double> x;
    double cost;
    bool warm;
    int cycles;
  };
  std::vector<Ev> ref;
  CycleStateCache cache({lo}, {hi});
  auto run = [&](const std::vector<double>& u, CycleStateCache* c) {
    Simulation sim = Simulation::FromJson(d.deck);
    sim.SetParameterText("layer[1].cells", std::to_string(kCells));
    sim.SetParameter("step[1].time", u[0]);
    RunOptions o;
    o.cycles = kCycles;
    CachedRunInfo info;
    const RunResult r = RunWithStateCache(sim, c, u, o, &info);
    double y = kOptimisationPenaltyCost;
    if (r.Ok()) {
      PerComponentKPIValues kpis;
      for (const auto& k : sim.KPIs(-1)) {
        if (k.component != d.component) continue;
        kpis[k.component][KPIType::RECOVERY] = k.recovery;
        kpis[k.component][KPIType::PURITY] = k.purity;
      }
      y = cost.ComputeCost(kpis);
    }
    return Ev{u, y, info.warm, r.cycles_run};
  };
  OptimizerSettings st;
  st.n_init_samples = 3;
  st.n_iterations = evaluations - 3;
  GlobalOptimizer opt({lo}, {hi}, [&](const std::vector<double>& u) {
    ref.push_back(run(u, &cache));
    return ref.back().cost;
  }, st);
  const std::vector<double> best = opt.OptimizeParameters();
  const Ev cold = run(best, nullptr);
  int warm = 0;
  for (const auto& e : ref) warm += e.warm;
  ASSERT_GT(warm, 0) << "the deck must reach CSS for the warm starts to be compared";

  SimulationOptimizerSettings s;
  s.n_init_samples = 3;
  s.n_iterations = evaluations - 3;
  s.cycles = kCycles;
  s.settings = {{"layer[1].cells", std::to_string(kCells)}};
  const std::vector<OptimizationVariable> vars = {{"step[1].time", lo, hi}};
  // OptimizeSimulation is the driver in 200 ms chunks; 3 ms chunks yield
  // inside every candidate.
  for (int chunk : {3}) {
    int calls = 0;
    s.on_evaluation = [&](const OptimizationEvaluation&) { ++calls; };
    OptimisationRun driver(d.deck, vars, cost, s);
    ASSERT_TRUE(driver.Start()) << driver.Message();
    int advances = 0;
    while (driver.Advance(chunk) == RunStatus::Running) ++advances;
    EXPECT_EQ(driver.Status(), RunStatus::Completed);
    EXPECT_GT(advances, evaluations);  // it yielded inside the candidates
    const SimulationOptimizationResult& r = driver.Result();
    ASSERT_EQ(r.evaluations.size(), ref.size());
    EXPECT_EQ(calls, evaluations + 1);  // and the cold confirmation
    for (size_t i = 0; i < ref.size(); ++i) {
      const auto& e = r.evaluations[i];
      EXPECT_EQ(e.x, ref[i].x) << i;
      EXPECT_EQ(e.cost, ref[i].cost) << i;
      EXPECT_EQ(e.warm, ref[i].warm) << i;
      EXPECT_EQ(e.cycles_run, ref[i].cycles) << i;
      // Every evaluation reports its measures.
      EXPECT_TRUE(std::isfinite(e.measures.min_pressure)) << i;
      EXPECT_TRUE(std::isfinite(e.measures.pressure_drop_per_metre)) << i;
    }
    EXPECT_EQ(r.x, best);
    EXPECT_EQ(r.search_cost, opt.GetBestValue());
    ASSERT_TRUE(r.rerun_cold);
    EXPECT_EQ(r.cold.cost, cold.cost);
    EXPECT_EQ(r.cost, cold.cost);
    EXPECT_FALSE(r.cold.warm);
  }
}

TEST(OptimisationDriver, OperatingLimitsOnADeckAndTheJson) {
  const TsaDeck d = Tsa();
  const std::string problem = R"({
    "variables": [{"path": "step[1].time", "lower": )" + std::to_string(0.8 * d.t) + R"(, "upper": )" +
                              std::to_string(1.2 * d.t) + R"(}],
    "objectives": [{"component": ")" + d.component + R"(", "metric": "recovery", "direction": "max"}],
    "limits": [{"kind": "fluidisation", "target": 1e-9, "penalty": 2},
               {"kind": "min_pressure", "target": 1e9, "penalty": 3},
               {"kind": "pressure_drop", "target": 1e-3, "penalty": 0.5},
               {"kind": "healthy_css", "penalty": 4}],
    "options": {"evaluations": 2, "init_samples": 2, "warm_start": false, "rerun_cold": false, "cycles": 3,
                "settings": {"layer[1].cells": 6}}
  })";
  OptimisationRun run(d.deck, ParseOptimisationProblem(problem));
  ASSERT_TRUE(run.Start()) << run.Message();
  while (run.Advance(50) == RunStatus::Running) {
  }
  ASSERT_EQ(run.Status(), RunStatus::Completed);
  ASSERT_EQ(run.Evaluations().size(), 2u);
  for (const auto& e : run.Evaluations()) {
    ASSERT_TRUE(e.accepted) << e.message;
    const LimitMeasures& m = e.measures;
    ASSERT_TRUE(std::isfinite(m.fluidisation));
    ASSERT_TRUE(std::isfinite(m.min_pressure));
    ASSERT_TRUE(std::isfinite(m.pressure_drop_per_metre));
    EXPECT_EQ(m.css, 0.0);  // three cycles: no CSS
    const double recovery = e.kpis.at(d.component).at(KPIType::RECOVERY);
    const double expected = -recovery + 2.0 * std::max(0.0, m.fluidisation - 1e-9) +
                            3.0 * (1e9 - m.min_pressure) / 1e9 +
                            0.5 * std::max(0.0, m.pressure_drop_per_metre - 1e-3) / 1e-3 + 4.0;
    EXPECT_NEAR(e.cost, expected, 1e-9 * std::abs(expected));
    EXPECT_FALSE(e.feasible);
    EXPECT_GT(e.violation, 0.0);
  }

  // The rows and the result as JSON.
  rapidjson::Document row;
  const std::string text = OptimisationEvaluationJson(run.Evaluations()[0], run);
  row.Parse(text.c_str());
  ASSERT_FALSE(row.HasParseError()) << text;
  EXPECT_EQ(row["index"].GetInt(), 0);
  EXPECT_TRUE(row["x"].HasMember("step[1].time"));
  EXPECT_FALSE(row["feasible"].GetBool());
  EXPECT_TRUE(row["kpis"].HasMember(d.component.c_str()));
  EXPECT_TRUE(row["kpis"][d.component.c_str()].HasMember("purity"));
  EXPECT_EQ(row["limits"]["pressure_drop"].GetDouble(), run.Evaluations()[0].measures.pressure_drop_per_metre);
  EXPECT_FALSE(row["limits"]["css"].GetBool());
  EXPECT_TRUE(row["run_health"].IsArray());
  EXPECT_TRUE(row["life_kpis"].IsNull());
  rapidjson::Document result;
  const std::string all = OptimisationResultJson(run);
  result.Parse(all.c_str());
  ASSERT_FALSE(result.HasParseError());
  EXPECT_EQ(std::string(result["status"].GetString()), "completed");
  EXPECT_EQ(std::string(result["method"].GetString()), "maxlipo");
  EXPECT_EQ(result["evaluations"].Size(), 2u);
  EXPECT_EQ(result["best_index"].GetInt(), run.Result().best_index);
  EXPECT_TRUE(result["cold"].IsNull());

  // The set-up checks run in Start.
  OptimisationRun bad(d.deck, ParseOptimisationProblem(R"({"variables": [{"path": "step[1].time", "lower": 2,
      "upper": 1}], "objectives": [{"component": ")" + d.component + R"(", "metric": "purity"}]})"));
  EXPECT_FALSE(bad.Start());
  EXPECT_EQ(bad.Status(), RunStatus::Failed);
  EXPECT_NE(bad.Message().find("lower < upper"), std::string::npos) << bad.Message();
}

TEST(OptimisationDriver, StopEndsTheRunWithTheEvaluationsSoFar) {
  const TsaDeck d = Tsa();
  OptimizationCostFunction cost;
  cost.AddObjective(d.component, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  cost.AddObjective(d.component, KPIType::PURITY, 1.0, ObjectiveDirection::MAXIMIZE);
  SimulationOptimizerSettings s;
  s.n_init_samples = 3;
  s.n_iterations = 3;
  s.cycles = 3;
  s.warm_start = false;
  s.settings = {{"layer[1].cells", "6"}};
  for (auto method : {OptimisationMethod::MAXLIPO, OptimisationMethod::PARETO}) {
    OptimisationRun run(d.deck, {{"step[1].time", 0.8 * d.t, 1.2 * d.t}}, cost, s, method);
    ASSERT_TRUE(run.Start()) << run.Message();
    while (run.Evaluations().empty()) ASSERT_EQ(run.Advance(5), RunStatus::Running);
    run.Advance(1);  // into the next candidate
    run.Stop();
    EXPECT_EQ(run.Status(), RunStatus::Cancelled);
    EXPECT_FALSE(run.IsRunning());
    EXPECT_EQ(run.Advance(10), RunStatus::Cancelled);
    ASSERT_GE(run.Evaluations().size(), 1u);
    EXPECT_LT(run.Evaluations().size(), 6u);
    EXPECT_TRUE(method == OptimisationMethod::PARETO ? run.FrontResult().cancelled : run.Result().cancelled);
    if (method == OptimisationMethod::MAXLIPO) {
      EXPECT_FALSE(run.Result().rerun_cold);  // no confirmation after a stop
      EXPECT_GE(run.Result().best_index, 0);
    }
  }
}

}  // namespace adsim
