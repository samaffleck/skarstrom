/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Lifetime cost (solver/lifetime.h, ComputeLifetimeCost; CostEstimator::
// CalculateLifetimeCostBasis): the yearly plant cost and the levelised cost
// per kg over a lifetime run, from the run's own production, energy and
// replacement events.
//
// The deck is the small CO2 / N2 / O2 amine column of test_lifetime.cpp
// (copied here). A year is made short (cost.operating_days_per_year = 1, so
// one year is 1728 cycles of 50 s) so that a run crosses year boundaries in a
// few epochs.

#include <cstdint>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/degradation.h"
#include "adsim/objects/manifests.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"
#include "adsim/solver/cost_estimator.h"
#include "adsim/solver/kpi_config.h"
#include "adsim/solver/kpis.h"
#include "adsim/solver/lifetime.h"
#include "adsim/solver/optimisation.h"

namespace adsim {
namespace {

// The oxidative rate scale for the timing test: the bed-mean activity
// crosses 0.85 about 1.5 short years in.
constexpr double kTimingSpeed = 0.0177;

const std::string kCO2 = "CarbonDioxide";
const std::string kN2 = "Nitrogen";
const std::string kO2 = "Oxygen";
constexpr double kT = 273.15 + 85.0;
constexpr double kCycle = 50.0;  // [s]

struct Deck {
  Simulation sim;
  AdsorbentID ads = 0;
};

// Purge (N2) then Air (21 % O2, 5 % CO2), both bottom to top at 85 C; CO2
// KPIs (feed: the air inlet, product: the purge outlet). `speed` scales the
// oxidative rate (1: the activity falls by about half in 200 cycles);
// `square` adds the expression r = square a^2 [1/s] (order 0). `warm`
// starts the lifetime from the shared CSS.
void BuildDeck(Deck& deck, double speed = 1.0, double square = 0.0, bool warm = true);

// The CSS of the deck without mechanisms, shared by the tests.
const CycleState& SharedCss() {
  static const CycleState state = [] {
    Deck base;
    BuildDeck(base, 0.0, 0.0, false);
    const RunResult r = base.sim.Run();
    EXPECT_TRUE(r.css_reached) << r.message;
    return base.sim.FinalState();
  }();
  return state;
}

void BuildDeck(Deck& deck, double speed, double square, bool warm) {
  const int cells = 8;
  Simulation& sim = deck.sim;
  UserData& d = sim.Data();
  for (const auto& c : {kCO2, kN2, kO2}) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "Amine");
  deck.ads = ads;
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
      {"layer[Bed].cells", std::to_string(cells)},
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

  // CO2 KPIs.
  size_t feed = 0, product = 0;
  for (const auto& h : d.cycle.Endpoints()) {
    if (h.step->step_name_ == "Air" && h.stream) feed = h.id;
    if (h.step->step_name_ == "Purge" && h.pressure) product = h.id;
  }
  build::SetKPI(d, kCO2, {feed}, {product});

  d.settings.css.method_ = CSSMethod::MOLAR_PROFILE;
  d.settings.css.consecutive_cycles_ = 1;
  d.cycle.number_of_cycles_ = 60;

  Degradation& deg = d.adsorbent_directory.Get(ads).degradation_;
  if (speed > 0.0) {
    DegradationMechanism& m = deg.Add("Oxidative", kCO2);
    auto* r = dynamic_cast<PowerLawRate*>(m.rate_.get());
    // 1.4648e-6 1/s at 85 C in air (doi:10.1039/d6su00583g) times 80:
    // 3.5e-3 per 30 s of air.
    r->pre_exp_factor_.SetExpr(std::to_string(80.0 * speed) + " * 1364.97 / (0.21 * 1.01325)");
    r->activation_energy_ = 61500.0;
    r->order_[kO2] = 1.0;
    m.activity_order_ = 1.0;
  }
  if (square > 0.0) {
    DegradationMechanism& m = deg.Add("Square", kCO2, ReactionRateType::Expression);
    auto* r = dynamic_cast<ExpressionRate*>(m.rate_.get());
    r->expression_.SetExpr(std::to_string(square) + " * a * a");
    m.activity_order_ = 0.0;
  }
  sim.RefreshParameters();
  if (warm) sim.SetInitialState(SharedCss());
}

// Cost data on the deck: a priced adsorbent, a vessel, no machines.
void SetCostData(Simulation& sim, AdsorbentID ads, double plant_life_years) {
  CostEstimator& ce = sim.Data().cost_estimator;
  ce.operating_days_per_year = 1;
  ce.plant_life_years = plant_life_years;
  ce.adsorbent_replacement_years = 0.75;
  ce.discount_rate = 0.08;
  ce.adsorbent_cost_per_kg[ads] = 4.0e5;  // large, so the fills move the cost
  ce.compressors_.units.clear();
  ce.vacuum_pumps_.units.clear();
  ce.labour_cost_per_year = 100.0;
}

// The static LCOC of the deck at its last logged cycle (CostEstimator::CalculateCost).
double StaticLcoc(const Simulation& sim, bool* defined) {
  const UserData& d = sim.Data();
  KPIConfig cfg = d.kpi_config;
  cfg.ResolveIds(d.cycle.step_list_);
  const ComponentKPIConfig& c = cfg.per_component.front();
  KPIParams p(sim.Log(), sim.Boundaries());
  p.cycle_index_ = sim.LastCycle();
  p.product_comp_ = c.product_component;
  p.feed_endpoints = c.feed_endpoints;
  p.product_endpoints = c.product_endpoints;
  p.recycle_endpoints = c.recycle_endpoints;
  CostEstimator ce = d.cost_estimator;
  return ce.CalculateCost(d.bed, d.adsorbent_directory, p, defined);
}

// ---- the yearly formula ------------------------------------------------------------

// Three years of falling production, one replacement in year 2, a partial
// third year; both levelised costs by hand.
TEST(LifetimeCost, HandComputedThreeYears) {
  LifetimeYearly y;
  y.years = {1, 2, 3};
  y.operating_years = {1.0, 1.0, 0.5};
  y.product_kg["X"] = {100.0, 80.0, 30.0};
  y.electrical_J["X"] = {3.6e8, 3.6e8, 1.8e8};  // 100, 100, 50 kWh
  y.replacements = {0, 1, 0};
  CostEstimator::LifetimeCostBasis b;
  b.annual_fixed = 1000.0;
  b.fill_cost = 500.0;
  b.electricity_per_J = 2.0 / 3.6e6;  // 2 per kWh
  b.units = 2;
  const double i = 0.1;
  ComputeLifetimeCost(y, {"X"}, b, i);
  const std::vector<double> C = {1000.0 + 200.0, 1000.0 + 200.0 + 500.0, 500.0 + 100.0};
  const std::vector<double> m = {200.0, 160.0, 60.0};
  ASSERT_EQ(y.cost.at("X").size(), 3u);
  for (int k = 0; k < 3; ++k) EXPECT_NEAR(y.cost.at("X")[k], C[k], 1e-9);
  double sc = 0, sm = 0, scd = 0, smd = 0;
  for (int k = 0; k < 3; ++k) {
    const double df = std::pow(1.0 + i, -(k + 1));
    sc += C[k];
    sm += m[k];
    scd += C[k] * df;
    smd += m[k] * df;
    EXPECT_NEAR(y.cost_per_kg_cumulative_undiscounted.at("X")[k], sc / sm, 1e-12);
    EXPECT_NEAR(y.cost_per_kg_cumulative.at("X")[k], scd / smd, 1e-12);
  }
  // The totals: (1200 + 1700 + 600) / 420 undiscounted.
  EXPECT_NEAR(y.cost_per_kg_cumulative_undiscounted.at("X").back(), 3500.0 / 420.0, 1e-12);
  // Falling production weights the late, dear years less when discounted.
  EXPECT_LT(y.cost_per_kg_cumulative.at("X").back(), y.cost_per_kg_cumulative_undiscounted.at("X").back());
}

TEST(LifetimeCost, NoProductIsUndefined) {
  LifetimeYearly y;
  y.years = {1, 2};
  y.operating_years = {1.0, 1.0};
  y.product_kg["X"] = {0.0, 0.0};
  y.electrical_J["X"] = {0.0, 0.0};
  y.replacements = {0, 0};
  CostEstimator::LifetimeCostBasis b;
  b.annual_fixed = 1000.0;
  ComputeLifetimeCost(y, {"X"}, b, 0.08);
  for (double v : y.cost_per_kg_cumulative.at("X")) EXPECT_TRUE(std::isnan(v));
  for (double v : y.cost_per_kg_cumulative_undiscounted.at("X")) EXPECT_TRUE(std::isnan(v));
  EXPECT_EQ(y.cost.at("X")[0], 1000.0);
  // Product from year 2 on: year 1's ratio stays undefined.
  y.product_kg["X"] = {0.0, 10.0};
  ComputeLifetimeCost(y, {"X"}, b, 0.0);
  EXPECT_TRUE(std::isnan(y.cost_per_kg_cumulative.at("X")[0]));
  EXPECT_NEAR(y.cost_per_kg_cumulative.at("X")[1], 200.0, 1e-12);
}

TEST(LifetimeCost, CostBasisSplitsTheReplacedAdsorbents) {
  Deck deck;
  BuildDeck(deck, 0.0, 0.0, false);
  Simulation& sim = deck.sim;
  SetCostData(sim, deck.ads, 2.0);
  UserData& d = sim.Data();
  std::string err;
  ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;
  const CostEstimator& ce = d.cost_estimator;
  const double fill = ce.CalculateAdsorbentFillCost(d.bed, d.adsorbent_directory);
  ASSERT_GT(fill, 0.0);
  const double capex = ce.CalculateTotalCapex(d.bed, d.adsorbent_directory);
  const auto none = ce.CalculateLifetimeCostBasis(d.bed, d.adsorbent_directory, {});
  const auto all = ce.CalculateLifetimeCostBasis(d.bed, d.adsorbent_directory, {deck.ads});
  EXPECT_EQ(none.fill_cost, 0.0);
  EXPECT_NEAR(all.fill_cost, fill, 1e-9 * fill);
  // Not replaced by the run: the static charge fill / interval stays.
  EXPECT_NEAR(none.annual_fixed - all.annual_fixed, fill / ce.adsorbent_replacement_years, 1e-9 * fill);
  EXPECT_NEAR(all.annual_fixed, capex * ce.CalculateCRF() + ce.CalculateFixedAnnualOpex(capex), 1e-9 * capex);
  EXPECT_NEAR(all.electricity_per_J, ce.electricity_cost_per_kWh / 3.6e6, 1e-18);
}

// ---- consistency with the static estimator ---------------------------------------------

// No mechanisms: constant production, the static replacement charge. Both
// lifetime costs equal the static LCOC, with a partial last year.
TEST(LifetimeCost, NoDegradationEqualsStaticLcoc) {
  Deck deck;
  BuildDeck(deck, 0.0);
  Simulation& sim = deck.sim;
  SetCostData(sim, deck.ads, 2.5);
  const LifetimeResult life = RunLifetime(sim);
  ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
  EXPECT_TRUE(life.replacements.empty());
  bool defined = false;
  const double lcoc = StaticLcoc(sim, &defined);
  ASSERT_TRUE(defined);
  ASSERT_GT(lcoc, 0.0);
  EXPECT_NEAR(life.kpis.at("cost_per_kg_life"), lcoc, 1e-9 * lcoc);
  EXPECT_NEAR(life.kpis.at("cost_per_kg_life_undiscounted"), lcoc, 1e-9 * lcoc);
  EXPECT_NEAR(life.kpis.at(kCO2 + ".cost_per_kg_life"), lcoc, 1e-9 * lcoc);
  ASSERT_EQ(life.yearly.cost.at(kCO2).size(), 3u);
  for (double v : life.yearly.cost_per_kg_cumulative.at(kCO2)) EXPECT_NEAR(v, lcoc, 1e-9 * lcoc);
  // The half year costs half a year.
  EXPECT_NEAR(life.yearly.cost.at(kCO2)[2], 0.5 * life.yearly.cost.at(kCO2)[0], 1e-9 * lcoc * 1e3);
}

// ---- replacement timing ---------------------------------------------------------------

// The threshold rule replaces the sorbent part-way through year 2: that
// year, and no other, pays for the fill.
TEST(LifetimeCost, FillIsChargedInTheYearOfTheReplacement) {
  Deck deck;
  BuildDeck(deck, kTimingSpeed);
  Simulation& sim = deck.sim;
  SetCostData(sim, deck.ads, 2.5);
  sim.Data().lifetime.replacement_rule = LifetimeReplacementRule::Threshold;
  sim.Data().lifetime.capacity_threshold = 0.85;
  sim.Data().lifetime.max_activity_change = 0.05;
  const LifetimeResult life = RunLifetime(sim);
  ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
  ASSERT_EQ(life.replacements.size(), 1u);
  const double t = life.replacements[0].t_years;
  EXPECT_GT(t, 1.1);
  EXPECT_LT(t, 1.9);
  EXPECT_EQ(life.yearly.replacements, (std::vector<int>{0, 1, 0}));

  const UserData& d = sim.Data();
  const auto basis = d.cost_estimator.CalculateLifetimeCostBasis(d.bed, d.adsorbent_directory, {deck.ads});
  ASSERT_GT(basis.fill_cost, 0.0);
  const auto& y = life.yearly;
  for (int k = 0; k < 3; ++k) {
    const double running = basis.annual_fixed * y.operating_years[k] + basis.electricity_per_J * y.electrical_J.at(kCO2)[k];
    EXPECT_NEAR(y.cost.at(kCO2)[k] - running, k == 1 ? basis.fill_cost : 0.0, 1e-9 * basis.fill_cost) << k;
  }
  // The KPIs are the ratios of the discounted and undiscounted totals.
  const double i = d.cost_estimator.discount_rate;
  double sc = 0, sm = 0, scd = 0, smd = 0;
  for (int k = 0; k < 3; ++k) {
    const double m = y.product_kg.at(kCO2)[k] * basis.units;
    const double df = std::pow(1.0 + i, -(k + 1));
    sc += y.cost.at(kCO2)[k];
    sm += m;
    scd += y.cost.at(kCO2)[k] * df;
    smd += m * df;
  }
  EXPECT_NEAR(life.kpis.at("cost_per_kg_life_undiscounted"), sc / sm, 1e-12 * sc / sm);
  EXPECT_NEAR(life.kpis.at("cost_per_kg_life"), scd / smd, 1e-12 * scd / smd);
  // The year of the fill is the dearest.
  EXPECT_GT(y.cost.at(kCO2)[1], y.cost.at(kCO2)[0]);
}

// The interval rule with a cycle that does not divide the year (50.7 s,
// 1704.14 cycles a year): a life is 1704 cycles, a little short of a year.
// Yearly fills over 3 years are 2 replacements (not a third one a fraction
// of a cycle before the horizon), in years 2 and 3 (not just before the
// boundaries, in years 1 and 2).
TEST(LifetimeCost, IntervalReplacementsNearYearBoundaries) {
  Deck deck;
  BuildDeck(deck, 0.001);
  Simulation& sim = deck.sim;
  SetCostData(sim, deck.ads, 3.0);
  sim.SetParameterText("step[Air].time", "30.7");
  sim.Data().cost_estimator.adsorbent_replacement_years = 1.0;
  const LifetimeResult life = RunLifetime(sim);
  ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
  ASSERT_GT(life.lives_copied, 0);
  ASSERT_EQ(life.replacements.size(), 2u);
  EXPECT_LT(life.replacements[0].t_years, 1.0);  // the whole number of cycles
  EXPECT_EQ(life.yearly.replacements, (std::vector<int>{0, 1, 1}));
  EXPECT_EQ(life.kpis.at("replacements"), 2.0);
  EXPECT_DOUBLE_EQ(life.epochs.back().t_end_years, 3.0);
  // The fills are charged in years 2 and 3.
  const UserData& d = sim.Data();
  const auto basis = d.cost_estimator.CalculateLifetimeCostBasis(d.bed, d.adsorbent_directory, {deck.ads});
  const auto& y = life.yearly;
  for (int k = 0; k < 3; ++k) {
    const double running = basis.annual_fixed * y.operating_years[k] + basis.electricity_per_J * y.electrical_J.at(kCO2)[k];
    EXPECT_NEAR(y.cost.at(kCO2)[k] - running, k == 0 ? 0.0 : basis.fill_cost, 1e-9 * basis.fill_cost) << k;
  }
}

// A fill every year for 20 years with a cycle that does not divide the year:
// the k-th replacement is at the cycle nearest to k years, so a life never
// drifts. 19 replacements fall inside the horizon (the fill at year 20 is
// not one), one in each of the years 2 to 20 (index 1 to 19).
TEST(LifetimeCost, IntervalReplacementsDoNotDriftOverLongHorizons) {
  Deck deck;
  BuildDeck(deck, 0.001);
  Simulation& sim = deck.sim;
  SetCostData(sim, deck.ads, 20.0);
  sim.SetParameterText("step[Air].time", "30.7");
  sim.Data().cost_estimator.adsorbent_replacement_years = 1.0;
  const LifetimeResult life = RunLifetime(sim);
  ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
  ASSERT_GT(life.lives_copied, 0);
  ASSERT_EQ(life.replacements.size(), 19u);
  const double one_cycle = life.epochs.front().cycle_time / (1.0 * 86400.0);  // [years]
  for (std::size_t k = 0; k < life.replacements.size(); ++k)
    EXPECT_NEAR(life.replacements[k].t_years, static_cast<double>(k + 1), 1.01 * one_cycle) << k;
  std::vector<int> expected(20, 1);
  expected[0] = 0;
  EXPECT_EQ(life.yearly.replacements, expected);
  EXPECT_EQ(life.kpis.at("replacements"), 19.0);
  EXPECT_DOUBLE_EQ(life.epochs.back().t_end_years, 20.0);
  // The cycles of the lives add up to the cycles of the horizon.
  std::int64_t cycles = 0;
  for (const auto& e : life.epochs) cycles += e.cycles;
  EXPECT_NEAR(static_cast<double>(cycles), 20.0 * 86400.0 / life.epochs.front().cycle_time, 2.0);
}

// A small change of the cycle time moves the lifetime cost by a small amount:
// the number of fills does not flip (the cost had a 6 % step when the first
// life, rounded to whole cycles, drifted a cycle over the horizon).
TEST(LifetimeCost, LifetimeCostIsContinuousInTheCycleTime) {
  double previous = std::numeric_limits<double>::quiet_NaN();
  for (double air : {30.0, 30.15, 30.3, 30.45, 30.6, 30.75, 30.9, 31.05, 31.2}) {
    Deck deck;
    BuildDeck(deck, 0.001);
    Simulation& sim = deck.sim;
    SetCostData(sim, deck.ads, 20.0);
    sim.SetParameterText("step[Air].time", std::to_string(air));
    sim.Data().cost_estimator.adsorbent_replacement_years = 1.0;
    const LifetimeResult life = RunLifetime(sim);
    ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
    EXPECT_EQ(life.replacements.size(), 19u) << air;
    const double cost = life.kpis.at("cost_per_kg_life_undiscounted");
    if (!std::isnan(previous)) EXPECT_LT(std::abs(cost / previous - 1.0), 0.01) << air;
    previous = cost;
  }
}

// ---- undefined ------------------------------------------------------------------------

TEST(LifetimeCost, UndefinedWithoutALifetimeRun) {
  const LifetimeResult none;
  EXPECT_EQ(none.kpis.count("cost_per_kg_life"), 0u);
  EXPECT_TRUE(none.yearly.cost.empty());
  // The KPI list and the manifest know them as lifetime KPIs.
  EXPECT_TRUE(IsLifetimeKPIType(KPIType::COST_PER_KG_LIFE));
  EXPECT_TRUE(IsLifetimeKPIType(KPIType::COST_PER_KG_LIFE_UNDISCOUNTED));
  EXPECT_FALSE(IsLifetimeKPIType(KPIType::LCOC));
  EXPECT_EQ(kKPITypeList[static_cast<int>(KPIType::COST_PER_KG_LIFE)], "Lifetime cost");
  int lifetime = 0;
  for (const auto& k : KpiDefinitions())
    if (k.lifetime) {
      ++lifetime;
      if (k.key.rfind("cost_per_kg", 0) == 0) EXPECT_EQ(k.better, "lower");
      EXPECT_FALSE(k.diagnostic || k.reaction || k.per_step) << k.key;
    }
  // The two cost KPIs, the four net-removal KPIs (test_emissions.cpp) and
  // the productivity, energy, product and sorbent totals
  // (test_lifetime_optimisation.cpp).
  EXPECT_EQ(lifetime, 11);
}

// No product: the CO2 KPI has no feed endpoint, so its record is not valid
// and the product is exactly zero (a deck without CO2 still leaves a
// round-off trace on some platforms). The cost KPIs are NaN, not inf.
TEST(LifetimeCost, NoProductRunIsUndefined) {
  Deck deck;
  BuildDeck(deck, 0.0);
  Simulation& sim = deck.sim;
  SetCostData(sim, deck.ads, 1.5);
  sim.Data().kpi_config.per_component.front().feed_endpoints.clear();
  const LifetimeResult life = RunLifetime(sim);
  ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
  ASSERT_EQ(life.components, (std::vector<std::string>{kCO2}));
  EXPECT_EQ(life.kpis.at("product_kg"), 0.0);
  EXPECT_TRUE(std::isnan(life.kpis.at("cost_per_kg_life")));
  EXPECT_TRUE(std::isnan(life.kpis.at("cost_per_kg_life_undiscounted")));
  for (double v : life.yearly.cost_per_kg_cumulative.at(kCO2)) EXPECT_TRUE(std::isnan(v));
}

}  // namespace
}  // namespace adsim
