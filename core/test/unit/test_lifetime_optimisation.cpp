/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Lifetime objectives in the optimiser (solver/optimisation.h,
// IsLifetimeOptimization): a lifetime KPI as an objective or constraint makes
// every candidate a lifetime run (solver/lifetime.h).
//
// The deck is the small CO2 / N2 / O2 amine column of test_lifetime.cpp
// (copied here) with a synthetic oxidative mechanism, cost data and a short
// year (cost.operating_days_per_year = 1: 1728 cycles of 50 s), so that one
// lifetime run is a few epochs of warm CSS solves on 8 cells.

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/degradation.h"
#include "adsim/simulation.h"
#include "adsim/solver/lifetime.h"
#include "adsim/solver/optimisation.h"

namespace adsim {
namespace {

const std::string kCO2 = "CarbonDioxide";
const std::string kN2 = "Nitrogen";
const std::string kO2 = "Oxygen";
constexpr double kT = 273.15 + 85.0;

// Purge (N2) then Air (21 % O2, 5 % CO2), both bottom to top at 85 C; CO2
// KPIs (feed: the air inlet, product: the purge outlet). `speed` scales the
// oxidative rate (1: the activity falls by about half in 200 cycles). Cost
// data: a priced adsorbent (so the fills move the cost), no machines, a
// plant life of one short year with a fill every half year, and lifetime
// epochs of at most 10 % activity change. No emission factors.
std::string BuildDeck(double speed) {
  Simulation sim;
  UserData& d = sim.Data();
  for (const auto& c : {kCO2, kN2, kO2}) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "Amine");
  build::SetIsotherm(d, ads, "single_site_langmuir_p", {kCO2});
  build::SetIsotherm(d, ads, "single_site_langmuir_p", {kN2});
  for (const auto& c : {kCO2, kN2, kO2}) build::SetRateModel(d, ads, c, "ldf", "constant");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetMomentum(d, layer, "kozeny_carman");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  for (const char* name : {"Purge", "Air"}) {
    const size_t step = build::AddStep(d, name);
    build::SetFlowBoundary(d, step, "bottom", "inlet");
    build::AddStream(d, step, "bottom", std::string(name) + " inlet", "velocity", "constant");
    build::SetPressureBoundary(d, step, "top", "outlet", "constant");
  }
  sim.RefreshParameters();
  const std::string Ts = std::to_string(kT);
  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.021"},
      {"wall.thickness", "0.002"},
      {"adsorbent[Amine].solid_density", "1000"},
      {"adsorbent[Amine].heat_capacity", "1000"},
      {"adsorbent[Amine].thermal_conductivity", "0.2"},
      {"adsorbent[Amine].particle_void_fraction", "0.35"},
      {"adsorbent[Amine].kinetics[CarbonDioxide].k", "0.05"},
      {"adsorbent[Amine].kinetics[Nitrogen].k", "0.5"},
      {"adsorbent[Amine].heat_of_adsorption[CarbonDioxide]", "60000"},
      {"layer[Bed].length", "0.05"},
      {"layer[Bed].cells", "8"},
      {"layer[Bed].bed_void_fraction", "0.4"},
      {"layer[Bed].particle_diameter", "0.001"},
      {"layer[Bed].dispersion_coefficient", "1e-4"},
      {"initial.pressure", "101325"},
      {"initial.temperature", Ts},
      {"initial.wall_temperature", Ts},
      {"initial.y[Nitrogen]", "1"},
      {"step[Purge].time", "20"},
      {"step[Purge].bottom[Purge inlet].velocity", "0.05"},
      {"step[Purge].bottom[Purge inlet].temperature", Ts},
      {"step[Purge].bottom[Purge inlet].y[Nitrogen]", "1"},
      {"step[Purge].top.pressure", "101325"},
      {"step[Air].time", "30"},
      {"step[Air].bottom[Air inlet].velocity", "0.05"},
      {"step[Air].bottom[Air inlet].temperature", Ts},
      {"step[Air].bottom[Air inlet].y[CarbonDioxide]", "0.05"},
      {"step[Air].bottom[Air inlet].y[Oxygen]", "0.21"},
      {"step[Air].bottom[Air inlet].y[Nitrogen]", "0.74"},
      {"step[Air].top.pressure", "101325"},
  };
  for (const auto& [path, v] : values) sim.SetParameterText(path, v);

  size_t feed = 0, product = 0;
  for (const auto& h : d.cycle.Endpoints()) {
    if (h.step->step_name_ == "Air" && h.stream) feed = h.id;
    if (h.step->step_name_ == "Purge" && h.pressure) product = h.id;
  }
  build::SetKPI(d, kCO2, {feed}, {product});

  d.settings.css.method_ = CSSMethod::MOLAR_PROFILE;
  d.settings.css.consecutive_cycles_ = 1;
  d.cycle.number_of_cycles_ = 60;

  if (speed > 0.0) {
    DegradationMechanism& m = d.adsorbent_directory.Get(ads).degradation_.Add("Oxidative", kCO2);
    auto* r = dynamic_cast<PowerLawRate*>(m.rate_.get());
    r->pre_exp_factor_.SetExpr(std::to_string(80.0 * speed) + " * 1364.97 / (0.21 * 1.01325)");
    r->activation_energy_ = 61500.0;
    r->order_[kO2] = 1.0;
    m.activity_order_ = 1.0;
  }

  CostEstimator& ce = d.cost_estimator;
  ce.operating_days_per_year = 1;
  ce.plant_life_years = 1.0;
  ce.adsorbent_replacement_years = 0.5;
  ce.discount_rate = 0.08;
  ce.adsorbent_cost_per_kg[ads] = 4.0e5;
  ce.compressors_.units.clear();
  ce.vacuum_pumps_.units.clear();
  ce.labour_cost_per_year = 100.0;
  d.lifetime.max_activity_change = 0.1;
  sim.RefreshParameters();
  return sim.ToJson();
}

// The deck with a slow mechanism (about 15 % activity lost in a short year).
const std::string& Deck() {
  static const std::string deck = BuildDeck(0.03);
  return deck;
}

OptimizationCostFunction LifetimeCost() {
  OptimizationCostFunction cost;
  cost.AddObjective(kCO2, KPIType::COST_PER_KG_LIFE, 1.0, ObjectiveDirection::MINIMIZE);
  cost.AddConstraint(kCO2, KPIType::PURITY, 0.0, 1.0, ConstraintSense::GREATER_OR_EQUAL);
  return cost;
}

// Every lifetime KPI type the optimiser accepts.
constexpr KPIType kAllLifetimeKpis[] = {
    KPIType::COST_PER_KG_LIFE,    KPIType::COST_PER_KG_LIFE_UNDISCOUNTED, KPIType::NET_REMOVED_KG_LIFE,
    KPIType::NET_REMOVAL_EFFICIENCY_LIFE, KPIType::NCRC_LIFE,         KPIType::NCRC_LIFE_UNDISCOUNTED,
    KPIType::PRODUCTIVITY_LIFE,   KPIType::ENERGY_PER_KG_LIFE,            KPIType::THERMAL_PER_KG_LIFE,
    KPIType::PRODUCT_KG_LIFE,     KPIType::SORBENT_USED_KG_LIFE};

SimulationOptimizerSettings Small(int evaluations) {
  SimulationOptimizerSettings st;
  st.n_init_samples = std::min(2, evaluations);
  st.n_iterations = evaluations - st.n_init_samples;
  return st;
}

}  // namespace

// CheckOptimization accepts every lifetime KPI as an objective and as a
// constraint (LCOC stays refused), and a lifetime problem refuses step terms.
TEST(LifetimeOptimisation, CheckAcceptsLifetimeKpis) {
  const std::vector<OptimizationVariable> vars = {{"step[Air].time", 25.0, 35.0}};
  for (KPIType t : kAllLifetimeKpis) {
    OptimizationCostFunction obj;
    obj.AddObjective(kCO2, t, 1.0, ObjectiveDirection::MINIMIZE);
    EXPECT_TRUE(IsLifetimeOptimization(obj));
    EXPECT_NO_THROW(CheckOptimization(Deck(), vars, obj)) << static_cast<int>(t);
    EXPECT_FALSE(LifetimeKPIKey(t).empty());

    OptimizationCostFunction con;
    con.AddObjective(kCO2, KPIType::PURITY, 1.0, ObjectiveDirection::MAXIMIZE);
    con.AddConstraint(kCO2, t, 0.0, 1.0, ConstraintSense::GREATER_OR_EQUAL);
    EXPECT_TRUE(IsLifetimeOptimization(con));
    EXPECT_NO_THROW(CheckOptimization(Deck(), vars, con)) << static_cast<int>(t);
  }
  // Every lifetime type is accepted by its key and by life:<key>, and no
  // other type is a lifetime type.
  int lifetime_types = 0;
  for (size_t i = 0; i < std::size(kKPITypeList); ++i) {
    const auto t = static_cast<KPIType>(i);
    if (!IsLifetimeKPIType(t)) continue;
    ++lifetime_types;
    EXPECT_NE(std::find(std::begin(kAllLifetimeKpis), std::end(kAllLifetimeKpis), t), std::end(kAllLifetimeKpis))
        << KPITypeKey(t);
    EXPECT_EQ(KPITypeKey(t), std::string(LifetimeKPIKey(t)));
    EXPECT_EQ(KPITypeFromKey("life:" + std::string(KPITypeKey(t))), t) << KPITypeKey(t);
  }
  EXPECT_EQ(lifetime_types, static_cast<int>(std::size(kAllLifetimeKpis)));
  // The other keys of LifetimeResult::kpis are not optimiser KPIs.
  for (const char* key : {"life:replacements", "life:operating_years", "life:cycles",
                          "life:mean_capacity_at_replacement"})
    EXPECT_THROW(KPITypeFromKey(key), std::invalid_argument) << key;

  OptimizationCostFunction plain;
  plain.AddObjective(kCO2, KPIType::PURITY, 1.0, ObjectiveDirection::MAXIMIZE);
  EXPECT_FALSE(IsLifetimeOptimization(plain));
  EXPECT_TRUE(LifetimeKPIKey(KPIType::PURITY).empty());

  OptimizationCostFunction lcoc;
  lcoc.AddObjective(kCO2, KPIType::LCOC, 1.0, ObjectiveDirection::MINIMIZE);
  EXPECT_THROW(CheckOptimization(Deck(), vars, lcoc), std::invalid_argument);

  OptimizationCostFunction step = LifetimeCost();
  step.AddConstraint("step[Air]", KPIType::END_PRESSURE_TOP, 1e5, 1.0, ConstraintSense::GREATER_OR_EQUAL);
  try {
    CheckOptimization(Deck(), vars, step);
    ADD_FAILURE() << "a step term with a lifetime objective was accepted";
  } catch (const std::invalid_argument& e) {
    EXPECT_NE(std::string(e.what()).find("step-end pressure"), std::string::npos) << e.what();
  }

  // An untracked component stays an error.
  OptimizationCostFunction untracked;
  untracked.AddObjective(kN2, KPIType::COST_PER_KG_LIFE, 1.0, ObjectiveDirection::MINIMIZE);
  EXPECT_THROW(CheckOptimization(Deck(), vars, untracked), std::invalid_argument);
}

// The replacement variables: the interval under the interval rule, the
// threshold under the threshold rule; a mismatch is an error that names the
// rule. Without lifetime terms neither is a decision variable.
TEST(LifetimeOptimisation, ReplacementVariablesFollowTheRule) {
  const OptimizationCostFunction cost = LifetimeCost();
  const std::vector<OptimizationVariable> interval = {{"cost.adsorbent_replacement_years", 0.2, 1.0}};
  const std::vector<OptimizationVariable> threshold = {{"lifetime.capacity_threshold", 0.5, 0.95}};
  auto message = [&](const std::vector<OptimizationVariable>& v, const OptimizationCostFunction& c,
                     const SimulationOptimizerSettings& st) -> std::string {
    try {
      CheckOptimization(Deck(), v, c, st);
    } catch (const std::invalid_argument& e) {
      return e.what();
    }
    return "";
  };

  // The deck's rule is the interval rule.
  SimulationOptimizerSettings deck_rule;
  EXPECT_EQ(message(interval, cost, deck_rule), "");
  std::string m = message(threshold, cost, deck_rule);
  EXPECT_NE(m.find("'threshold' replacement rule"), std::string::npos) << m;
  EXPECT_NE(m.find("'interval' rule"), std::string::npos) << m;

  // The rule from the options, or from a setting of the deck.
  SimulationOptimizerSettings by_option;
  by_option.lifetime.replacement_rule = LifetimeReplacementRule::Threshold;
  EXPECT_EQ(message(threshold, cost, by_option), "");
  m = message(interval, cost, by_option);
  EXPECT_NE(m.find("'interval' replacement rule"), std::string::npos) << m;
  SimulationOptimizerSettings by_setting;
  by_setting.settings = {{"lifetime.replacement_rule", "1"}};
  EXPECT_EQ(message(threshold, cost, by_setting), "");
  EXPECT_NE(message(interval, cost, by_setting), "");
  SimulationOptimizerSettings none;
  none.lifetime.replacement_rule = LifetimeReplacementRule::None;
  EXPECT_NE(message(interval, cost, none).find("'none' rule"), std::string::npos);
  EXPECT_NE(message(threshold, cost, none).find("'none' rule"), std::string::npos);

  // The threshold is a fraction.
  EXPECT_NE(message({{"lifetime.capacity_threshold", 0.5, 1.2}}, cost, by_option).find("(0, 1)"), std::string::npos);

  // Without a lifetime term.
  OptimizationCostFunction plain;
  plain.AddObjective(kCO2, KPIType::PURITY, 1.0, ObjectiveDirection::MAXIMIZE);
  EXPECT_NE(message(interval, plain, deck_rule).find("not a tunable parameter"), std::string::npos);
  EXPECT_NE(message(threshold, plain, by_option).find("only affects a lifetime run"), std::string::npos);
}

// A lifetime objective: every candidate is a cold lifetime run; the per-cycle
// terms read the first epoch; the optimum keeps its LifetimeResult and no
// other evaluation does; there is no cold re-run.
TEST(LifetimeOptimisation, LifetimeObjectiveRunsLifetimes) {
  const std::vector<OptimizationVariable> vars = {{"cost.adsorbent_replacement_years", 0.25, 1.0}};
  SimulationOptimizerSettings st = Small(3);
  int seen_with_lifetime = 0;
  st.on_evaluation = [&](const OptimizationEvaluation& e) { seen_with_lifetime += e.lifetime ? 1 : 0; };
  const SimulationOptimizationResult r = OptimizeSimulation(Deck(), vars, LifetimeCost(), st);
  ASSERT_EQ(r.evaluations.size(), 3u);
  EXPECT_EQ(seen_with_lifetime, 3);
  EXPECT_FALSE(r.rerun_cold);
  EXPECT_FALSE(r.cancelled);
  EXPECT_EQ(r.cost, r.search_cost);
  ASSERT_GE(r.best_index, 0);
  ASSERT_TRUE(r.lifetime);
  const OptimizationEvaluation& best = r.evaluations[static_cast<size_t>(r.best_index)];
  EXPECT_EQ(best.lifetime, r.lifetime);
  for (const auto& e : r.evaluations) {
    EXPECT_TRUE(e.accepted) << e.message;
    EXPECT_FALSE(e.warm);
    EXPECT_TRUE(e.css_reached);
    if (e.index != r.best_index) EXPECT_FALSE(e.lifetime) << e.index;
    EXPECT_LT(e.cost, kOptimisationPenaltyCost);
  }

  const LifetimeResult& life = *r.lifetime;
  ASSERT_TRUE(life.Ok()) << life.message;
  EXPECT_NEAR(life.interval_years, r.x[0], 1e-12);
  EXPECT_GT(life.epochs.size(), 1u);
  // The lifetime KPI is the run's, the per-cycle KPI the first epoch's.
  const auto& k = best.kpis.at(kCO2);
  EXPECT_EQ(k.at(KPIType::COST_PER_KG_LIFE), life.kpis.at(kCO2 + ".cost_per_kg_life"));
  EXPECT_EQ(k.at(KPIType::COST_PER_KG_LIFE_UNDISCOUNTED), life.kpis.at(kCO2 + ".cost_per_kg_life_undiscounted"));
  EXPECT_TRUE(std::isnan(k.at(KPIType::NCRC_LIFE)));  // no emission factors
  ASSERT_FALSE(life.epochs.front().kpis.empty());
  EXPECT_EQ(k.at(KPIType::PURITY), life.epochs.front().kpis.front().purity);
  EXPECT_EQ(k.at(KPIType::PRODUCTIVITY_MASS), life.epochs.front().kpis.front().productivity_mass);
  double aged = k.at(KPIType::PRODUCTIVITY_MASS);  // the sorbent ages: later epochs make less
  for (const auto& e : life.epochs) aged = std::min(aged, e.kpis.front().productivity_mass);
  EXPECT_LT(aged, 0.99 * k.at(KPIType::PRODUCTIVITY_MASS));
  EXPECT_EQ(best.objectives, std::vector<double>{life.kpis.at("cost_per_kg_life")});
  EXPECT_EQ(best.cost, life.kpis.at("cost_per_kg_life"));  // the purity constraint holds
  EXPECT_EQ(best.cycles_run, life.css_cycles);

  // The optimum is the cheapest evaluation, and its run replaces the
  // sorbent on the candidate's interval.
  for (const auto& e : r.evaluations) EXPECT_LE(r.cost, e.cost) << "x " << e.x[0];
  EXPECT_EQ(life.replacements.size(), static_cast<size_t>(std::ceil(1.0 / r.x[0]) - 1.0));
}

// Operating limits of a lifetime candidate are measured on its lifetime
// run's first CSS solve (the fresh sorbent), as its per-cycle KPIs are the
// first epoch's; no extra run is made.
TEST(LifetimeOptimisation, LimitsAreTheFirstSolves) {
  OptimizationCostFunction cost = LifetimeCost();
  cost.AddLimit(OptimisationLimit::MIN_PRESSURE, 1e9, 2.0);  // always violated
  cost.AddLimit(OptimisationLimit::HEALTHY_CSS, 0.0, 3.0);
  const SimulationOptimizationResult r =
      OptimizeSimulation(Deck(), {{"cost.adsorbent_replacement_years", 0.25, 1.0}}, cost, Small(1));
  ASSERT_EQ(r.evaluations.size(), 1u);
  const OptimizationEvaluation& e = r.evaluations.front();
  ASSERT_TRUE(e.accepted) << e.message;
  ASSERT_TRUE(r.lifetime);
  const LifetimeResult& life = *r.lifetime;
  EXPECT_GE(life.first_solve_limits.cycle, 0);
  EXPECT_TRUE(life.first_solve_css);
  const LimitMeasures m = MeasureLimits(life.first_solve_limits, life.first_solve_health.empty(), true);
  EXPECT_EQ(e.measures.min_pressure, m.min_pressure);
  EXPECT_EQ(e.measures.pressure_drop_per_metre, m.pressure_drop_per_metre);
  EXPECT_EQ(e.measures.css, 1.0);
  EXPECT_EQ(e.cycles_run, life.css_cycles);  // the lifetime run only
  const double healthy_css = m.Value(OptimisationLimit::HEALTHY_CSS);
  EXPECT_DOUBLE_EQ(e.cost, life.kpis.at("cost_per_kg_life") + 2.0 * (1e9 - m.min_pressure) / 1e9 +
                               3.0 * (1.0 - healthy_css));
  EXPECT_FALSE(e.feasible);
}

// An undefined lifetime KPI (the lifetime NCRC without the emission factors
// the priced adsorbent needs) scores like any undefined KPI: the penalty cost
// and NaN objective values; the run itself completed.
TEST(LifetimeOptimisation, UndefinedLifetimeKpiFailsTheCandidate) {
  OptimizationCostFunction cost;
  cost.AddObjective(kCO2, KPIType::NCRC_LIFE, 1.0, ObjectiveDirection::MINIMIZE);
  const SimulationOptimizationResult r =
      OptimizeSimulation(Deck(), {{"cost.adsorbent_replacement_years", 0.25, 1.0}}, cost, Small(1));
  ASSERT_EQ(r.evaluations.size(), 1u);
  const OptimizationEvaluation& e = r.evaluations.front();
  EXPECT_EQ(e.status, RunStatus::Completed);
  EXPECT_EQ(e.cost, kOptimisationPenaltyCost);
  ASSERT_EQ(e.objectives.size(), 1u);
  EXPECT_TRUE(std::isnan(e.objectives[0]));
  EXPECT_EQ(r.cost, kOptimisationPenaltyCost);
  ASSERT_TRUE(r.lifetime);
  EXPECT_FALSE(r.lifetime->emissions.missing.at(kCO2).empty());
}

// The front with a lifetime objective and a per-cycle one: the front points
// keep their lifetime runs, no cold re-runs.
TEST(LifetimeOptimisation, FrontKeepsTheFrontPointsLifetimes) {
  OptimizationCostFunction cost;
  cost.AddObjective(kCO2, KPIType::COST_PER_KG_LIFE, 1.0, ObjectiveDirection::MINIMIZE);
  cost.AddObjective(kCO2, KPIType::RECOVERY, 1.0, ObjectiveDirection::MAXIMIZE);
  SimulationOptimizerSettings st = Small(3);
  st.rerun_front_cold = true;  // not used with lifetime objectives
  const SimulationParetoResult r = OptimizeSimulationFront(Deck(), {{"step[Air].time", 25.0, 35.0}}, cost, st);
  ASSERT_EQ(r.evaluations.size(), 3u);
  ASSERT_FALSE(r.front.empty());
  EXPECT_FALSE(r.rerun_cold);
  EXPECT_TRUE(r.cold.empty());
  for (const auto& e : r.evaluations) {
    const bool on_front = std::find(r.front.begin(), r.front.end(), e.index) != r.front.end();
    EXPECT_EQ(static_cast<bool>(e.lifetime), on_front) << e.index;
    if (e.lifetime) {
      EXPECT_EQ(e.objectives[0], e.lifetime->kpis.at("cost_per_kg_life"));
      EXPECT_EQ(e.objectives[1], e.lifetime->epochs.front().kpis.front().recovery);
    }
  }
}

// The lifetime KPIs beyond the cost and net-removal ones as terms: every
// lifetime KPI of an evaluation is its run's (the component's, or the run's
// for the sorbent used), an objective on the lifetime product and a
// constraint on the sorbent used score from them.
TEST(LifetimeOptimisation, EveryLifetimeKpiIsATerm) {
  OptimizationCostFunction cost;
  cost.AddObjective(kCO2, KPIType::PRODUCT_KG_LIFE, 1.0, ObjectiveDirection::MAXIMIZE);
  cost.AddConstraint(kCO2, KPIType::SORBENT_USED_KG_LIFE, 0.0, 2.0, ConstraintSense::LESS_OR_EQUAL);
  const SimulationOptimizationResult r =
      OptimizeSimulation(Deck(), {{"cost.adsorbent_replacement_years", 0.25, 1.0}}, cost, Small(2));
  ASSERT_EQ(r.evaluations.size(), 2u);
  ASSERT_GE(r.best_index, 0);
  ASSERT_TRUE(r.lifetime);
  const OptimizationEvaluation& best = r.evaluations[static_cast<size_t>(r.best_index)];
  ASSERT_TRUE(best.accepted) << best.message;
  const LifetimeResult& life = *r.lifetime;
  const auto& k = best.kpis.at(kCO2);
  for (KPIType t : kAllLifetimeKpis) {
    const std::string key(LifetimeKPIKey(t));
    const double want = life.kpis.at(t == KPIType::SORBENT_USED_KG_LIFE ? key : kCO2 + "." + key);
    const double got = k.at(t);
    if (std::isnan(want)) EXPECT_TRUE(std::isnan(got)) << key;
    else EXPECT_EQ(got, want) << key;
  }
  for (KPIType t : {KPIType::PRODUCTIVITY_LIFE, KPIType::ENERGY_PER_KG_LIFE, KPIType::PRODUCT_KG_LIFE,
                    KPIType::SORBENT_USED_KG_LIFE})
    EXPECT_TRUE(std::isfinite(k.at(t))) << KPITypeKey(t);
  const double product = k.at(KPIType::PRODUCT_KG_LIFE), sorbent = k.at(KPIType::SORBENT_USED_KG_LIFE);
  EXPECT_GT(product, 0.0);
  EXPECT_GT(sorbent, 0.0);
  EXPECT_EQ(best.objectives, std::vector<double>{product});
  EXPECT_DOUBLE_EQ(best.cost, -product + 2.0 * std::max(0.0, sorbent));
  EXPECT_FALSE(best.feasible);  // any sorbent breaks the bound of 0 kg
}

}  // namespace adsim
