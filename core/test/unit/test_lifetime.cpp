/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Lifetime runs (solver/lifetime.h): the activity advanced over many cycles
// per epoch between warm CSS solves, with replacement rules.
//
// The decks are small CO2 / N2 / O2 columns on one amine adsorbent with a
// fast oxidative mechanism (power law, first order in O2) so the activity
// halves in about 200 cycles, or an expression of the activity itself,
// r = k a^2 with order 0, whose exact solution 1/a = 1/a0 + k t_cycle N
// checks the integrators (an expression that names `a` is held constant
// over an epoch). Every run starts warm from one shared CSS of the deck
// (the mechanisms do not change the solution at the fresh activity), and the
// decks stop at the first cycle that passes the CSS test, so the fast tier
// stays fast. The LifetimeSlow suite repeats the checks at the size of the
// design (200 cycles, the default activity change per epoch).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/degradation.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"
#include "adsim/solver/lifetime.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

const std::string kCO2 = "CarbonDioxide";
const std::string kN2 = "Nitrogen";
const std::string kO2 = "Oxygen";
constexpr double kT = 273.15 + 85.0;
constexpr double kCycle = 50.0;  // [s]

// Operating years of `cycles` cycles at the deck's default 330 days a year.
double Years(double cycles) { return cycles * kCycle / (330.0 * 86400.0); }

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

void SetHorizon(Simulation& sim, double cycles, double interval_cycles = 0.0) {
  auto& cost = sim.Data().cost_estimator;
  cost.operating_days_per_year = 330;
  cost.plant_life_years = Years(cycles);
  if (interval_cycles > 0.0) cost.adsorbent_replacement_years = Years(interval_cycles);
}

const std::vector<double>& Activity(const ActivityProfile& a, AdsorbentID ads, const std::string& target = kCO2) {
  return a.at(ads).at(target);
}

double MaxDiff(const std::vector<double>& a, const std::vector<double>& b) {
  double m = 0.0;
  for (size_t j = 1; j + 1 < a.size() && j < b.size(); ++j) m = std::max(m, std::abs(a[j] - b[j]));
  return m;
}

// The activity of the last epoch's end.
const std::vector<double>& EndActivity(const LifetimeResult& r, AdsorbentID ads) {
  return Activity(r.epochs.back().activity_end, ads);
}

// ---- the integrator ------------------------------------------------------------

TEST(Lifetime, AdvanceActivityClosedForms) {
  EXPECT_NEAR(AdvanceActivity(0.9, {0.01}, {1.0}, 50.0), 0.9 * std::exp(-0.5), 1e-14);
  // n = 2: 1/a = 1/a0 + C N.
  EXPECT_NEAR(AdvanceActivity(0.8, {0.002}, {2.0}, 100.0), 1.0 / (1.0 / 0.8 + 0.2), 1e-14);
  // n = 0: linear, clipped at 0.
  EXPECT_NEAR(AdvanceActivity(0.5, {0.01}, {0.0}, 10.0), 0.4, 1e-14);
  EXPECT_EQ(AdvanceActivity(0.5, {0.01}, {0.0}, 100.0), 0.0);
  // Two mechanisms of the same order add.
  EXPECT_NEAR(AdvanceActivity(1.0, {0.01, 0.02}, {1.0, 1.0}, 10.0), std::exp(-0.3), 1e-14);
  // Mixed orders: RK4 against the closed form of a + b with n = 1 and 2:
  // da/dN = -(c1 a + c2 a^2) has 1/a = (c2/c1 + 1/a0) e^{c1 N} - c2/c1.
  const double c1 = 0.01, c2 = 0.02, a0 = 0.9, N = 40.0;
  const double exact = 1.0 / ((c2 / c1 + 1.0 / a0) * std::exp(c1 * N) - c2 / c1);
  EXPECT_NEAR(AdvanceActivity(a0, {c1, c2}, {1.0, 2.0}, N), exact, 1e-10);
  EXPECT_EQ(AdvanceActivity(0.7, {}, {}, 10.0), 0.7);
}

// ---- the deck block ------------------------------------------------------------

TEST(Lifetime, DeckBlockOnlyWhenNotDefault) {
  Deck deck;
  BuildDeck(deck, 0.0);
  auto save = [](Simulation& s) {
    return adsim::test::V1DeckText(s.Data(), "simulation");
  };
  const std::string plain = save(deck.sim);
  EXPECT_EQ(plain.find("Lifetime"), std::string::npos);
  // Saved again after a load: byte for byte.
  Simulation again = Simulation::FromJson(plain);
  EXPECT_EQ(save(again), plain);

  // Through the registry.
  deck.sim.SetParameterText("lifetime.replacement_rule", "1");
  deck.sim.SetParameter("lifetime.capacity_threshold", 0.65);
  deck.sim.SetParameter("lifetime.max_activity_change", 0.01);
  deck.sim.SetParameter("lifetime.max_epoch_years", 0.25);
  deck.sim.SetParameter("lifetime.integrator", 0);
  const LifetimeSettings& s = deck.sim.Data().lifetime;
  EXPECT_EQ(s.replacement_rule, LifetimeReplacementRule::Threshold);
  EXPECT_EQ(s.capacity_threshold, 0.65);
  EXPECT_EQ(s.integrator, LifetimeIntegrator::Explicit);
  const std::string with = adsim::test::V1DeckText(deck.sim.Data(), "simulation");
  ASSERT_NE(with.find("\"Lifetime\""), std::string::npos);
  EXPECT_NE(with.find("\"Capacity_Threshold\": 0.65"), std::string::npos);
  Simulation loaded = Simulation::FromJson(with);
  const LifetimeSettings& l = loaded.Data().lifetime;
  EXPECT_EQ(l.replacement_rule, LifetimeReplacementRule::Threshold);
  EXPECT_EQ(l.capacity_threshold, 0.65);
  EXPECT_EQ(l.max_activity_change, 0.01);
  EXPECT_EQ(l.max_epoch_years, 0.25);
  EXPECT_EQ(l.integrator, LifetimeIntegrator::Explicit);
  EXPECT_EQ(loaded.GetParameter("lifetime.capacity_threshold"), 0.65);
}

// ---- no degradation --------------------------------------------------------------

TEST(Lifetime, NoMechanismsIsOneCss) {
  Deck deck;
  BuildDeck(deck, 0.0);
  Simulation& sim = deck.sim;
  sim.Data().cost_estimator.plant_life_years = 2.0;
  sim.Data().lifetime.max_epoch_years = 0.5;
  const LifetimeResult life = RunLifetime(sim);
  ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
  EXPECT_EQ(life.css_solves, 1);
  EXPECT_TRUE(life.targets.empty());
  EXPECT_TRUE(life.replacements.empty());
  ASSERT_EQ(life.epochs.size(), 4u);
  EXPECT_NEAR(life.epochs.back().t_end_years, 2.0, 1e-12);
  ASSERT_EQ(life.yearly.years.size(), 2u);

  Deck ref;
  BuildDeck(ref, 0.0);
  ASSERT_TRUE(ref.sim.Run().Ok());
  const auto kpis = ref.sim.KPIs(-1);
  ASSERT_EQ(kpis.size(), 1u);
  ASSERT_TRUE(kpis[0].valid);
  for (const auto& e : life.epochs) {
    ASSERT_EQ(e.kpis.size(), 1u);
    // The lifetime's solve is a chunked run, the reference a blocking one.
    EXPECT_NEAR(e.kpis[0].purity, kpis[0].purity, 1e-9);
    EXPECT_NEAR(e.kpis[0].recovery, kpis[0].recovery, 1e-9);
  }
  // The product per year is the cycles of a year times the cycle's product.
  const double per_cycle = kpis[0].productivity_mass * ref.sim.Log().sys_data.adsorbent_mass * kCycle;
  const double cycles_per_year = 330.0 * 86400.0 / kCycle;
  EXPECT_NEAR(life.yearly.product_kg.at(kCO2)[0], per_cycle * cycles_per_year, 1e-6 * per_cycle * cycles_per_year);
  EXPECT_NEAR(life.kpis.at("productivity_life"), kpis[0].productivity_mass, 1e-6 * kpis[0].productivity_mass);
  EXPECT_NEAR(life.kpis.at("energy_per_kg_life"), kpis[0].energy_consumption,
              1e-9 * std::abs(kpis[0].energy_consumption) + 1e-12);
  EXPECT_EQ(life.kpis.at("replacements"), 0.0);
  EXPECT_NEAR(life.kpis.at("sorbent_used_kg"), ref.sim.Log().sys_data.adsorbent_mass, 1e-15);
  EXPECT_TRUE(std::isnan(life.kpis.at("mean_capacity_at_replacement")));
}

// A mechanism with a zero rate: a = 1 everywhere, the KPIs of the one CSS.
TEST(Lifetime, ZeroRateKeepsFreshActivity) {
  Deck deck;
  BuildDeck(deck, 1.0);
  Simulation& sim = deck.sim;
  sim.SetParameterText("adsorbent[Amine].degradation[Oxidative].rate.pre_exp_factor", "0");
  SetHorizon(sim, 400.0, 150.0);
  const LifetimeResult life = RunLifetime(sim);
  ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
  ASSERT_EQ(life.targets.size(), 1u);
  EXPECT_EQ(life.targets[0], "Amine/" + kCO2);
  for (const auto& e : life.epochs)
    for (double a : Activity(e.activity, deck.ads)) EXPECT_EQ(a, 1.0);
  EXPECT_EQ(life.css_solves, 1);
}

// ---- adaptive epochs against one cycle per epoch -----------------------------------

// The adaptive driver against dN = 1 (a CSS re-solve every cycle: the coupled
// model with a one-cycle lag) on the oxidative deck: the activity profiles
// agree within delta.
void CompareWithOneCyclePerEpoch(double speed, double cycles, double delta) {
  auto run = [&](std::int64_t fixed, LifetimeIntegrator integrator) {
    Deck deck;
    BuildDeck(deck, speed);
    SetHorizon(deck.sim, cycles);
    deck.sim.Data().lifetime.max_activity_change = delta;
    LifetimeOptions opt;
    opt.replacement_rule = LifetimeReplacementRule::None;
    opt.integrator = integrator;
    opt.fixed_cycles = fixed;
    LifetimeResult r = RunLifetime(deck.sim, opt);
    EXPECT_EQ(r.status, RunStatus::Completed) << r.message;
    return std::make_pair(r, deck.ads);
  };
  const auto [adaptive, ads] = run(0, LifetimeIntegrator::Heun);
  const auto [lagged, ads1] = run(1, LifetimeIntegrator::Explicit);
  ASSERT_FALSE(adaptive.epochs.empty());
  ASSERT_EQ(lagged.epochs.size(), static_cast<size_t>(cycles));
  EXPECT_NEAR(adaptive.epochs.back().t_end_years, Years(cycles), 1e-12);
  // About half the activity is gone.
  const double mean = adaptive.epochs.back().mean_activity_end.at("Amine/" + kCO2);
  EXPECT_LT(mean, 0.7);
  EXPECT_GT(mean, 0.3);
  EXPECT_LT(MaxDiff(EndActivity(adaptive, ads), EndActivity(lagged, ads1)), delta);
  // No epoch moves a cell by more than delta (the corrector may add its
  // error estimate, at most delta / 10).
  for (const auto& e : adaptive.epochs)
    EXPECT_LE(MaxDiff(Activity(e.activity, ads), Activity(e.activity_end, ads)), 1.1 * delta);
  EXPECT_LT(adaptive.css_solves * 2, lagged.css_solves);
  std::printf("[lifetime] adaptive: %zu epochs, %d CSS solves, %d warm CSS cycles (%.1f per solve), %.2f s; "
              "one cycle per epoch: %d solves, %d cycles, %.2f s\n",
              adaptive.epochs.size(), adaptive.css_solves, adaptive.css_cycles,
              double(adaptive.css_cycles) / adaptive.css_solves, adaptive.wall_time_s, lagged.css_solves,
              lagged.css_cycles, lagged.wall_time_s);
}

TEST(Lifetime, AdaptiveMatchesOneCyclePerEpoch) { CompareWithOneCyclePerEpoch(5.0, 40.0, 0.1); }

// ---- convergence in the epoch length ---------------------------------------------

// r = k a^2 held constant over each epoch: against the exact 1/a = 1 + c N
// (c = k t_cycle), fixed epochs of K cycles converge at first order
// (explicit) and second order (Heun) in K. The solves stop at the cycle
// limit (one cycle) without the CSS, which the result notes.
void RefinementOrder(double cycles, std::int64_t coarse) {
  const double k = 2e-4;
  const double exact = 1.0 / (1.0 + k * kCycle * cycles);
  auto error = [&](std::int64_t fixed, LifetimeIntegrator integrator) {
    Deck deck;
    BuildDeck(deck, 0.0, k);
    SetHorizon(deck.sim, cycles);
    // The loss does not depend on the CSS: one cycle per solve is enough.
    deck.sim.Data().settings.css.method_ = CSSMethod::NONE;
    deck.sim.Data().cycle.number_of_cycles_ = 1;
    LifetimeOptions opt;
    opt.replacement_rule = LifetimeReplacementRule::None;
    opt.integrator = integrator;
    opt.fixed_cycles = fixed;
    const LifetimeResult r = RunLifetime(deck.sim, opt);
    EXPECT_EQ(r.status, RunStatus::Completed) << r.message;
    EXPECT_EQ(r.epochs.size(), static_cast<size_t>(cycles / fixed));
    return r.epochs.back().mean_activity_end.at("Amine/" + kCO2) - exact;
  };
  const double e1 = error(coarse, LifetimeIntegrator::Explicit);
  const double e2 = error(coarse / 2, LifetimeIntegrator::Explicit);
  const double h1 = error(coarse, LifetimeIntegrator::Heun);
  const double h2 = error(coarse / 2, LifetimeIntegrator::Heun);
  std::printf("[lifetime] exact %.6f; explicit %.3e %.3e (ratio %.2f); heun %.3e %.3e (ratio %.2f)\n", exact, e1,
              e2, e1 / e2, h1, h2, h1 / h2);
  EXPECT_NEAR(e1 / e2, 2.0, 0.3);
  EXPECT_NEAR(h1 / h2, 4.0, 0.8);
  EXPECT_LT(std::abs(h1), std::abs(e1) / 5.0);
}

TEST(Lifetime, EpochRefinementOrder) { RefinementOrder(40.0, 20); }

// ---- replacement rules -------------------------------------------------------------

// The interval rule: every life after the first is a copy of the first;
// checked against simulating every life.
void IntervalReuse(double speed, double cycles, double interval, double delta) {
  auto run = [&](bool reuse) {
    Deck deck;
    BuildDeck(deck, speed);
    SetHorizon(deck.sim, cycles, interval);
    deck.sim.Data().lifetime.max_activity_change = delta;
    LifetimeOptions opt;
    opt.reuse_lives = reuse;
    LifetimeResult r = RunLifetime(deck.sim, opt);
    EXPECT_EQ(r.status, RunStatus::Completed) << r.message;
    return std::make_pair(r, deck.ads);
  };
  const auto [copied, ads] = run(true);
  const auto [full, ads2] = run(false);
  const size_t lives = static_cast<size_t>(std::ceil(cycles / interval));
  EXPECT_EQ(copied.replacements.size(), lives - 1);
  EXPECT_EQ(full.replacements.size(), lives - 1);
  EXPECT_EQ(copied.lives_simulated, 1);
  EXPECT_EQ(copied.lives_copied, static_cast<int>(lives) - 1);
  EXPECT_EQ(full.lives_simulated, static_cast<int>(lives));
  for (size_t i = 0; i < full.replacements.size() && i < copied.replacements.size(); ++i) {
    EXPECT_NEAR(full.replacements[i].t_years, copied.replacements[i].t_years, Years(1.0));
    // Each life of the full run ends where the first one did.
    EXPECT_NEAR(full.replacements[i].min_mean_activity, copied.replacements[0].min_mean_activity, 1e-3);
  }
  // Life 2 of the full run equals life 1, epoch by epoch.
  std::vector<const LifetimeEpoch*> l0, l1;
  for (const auto& e : full.epochs) {
    if (e.life == 0) l0.push_back(&e);
    if (e.life == 1) l1.push_back(&e);
  }
  ASSERT_EQ(l0.size(), l1.size());
  for (size_t i = 0; i < l0.size(); ++i) {
    EXPECT_EQ(l0[i]->cycles, l1[i]->cycles);
    EXPECT_LT(MaxDiff(Activity(l0[i]->activity, ads2), Activity(l1[i]->activity, ads2)), 1e-3);
    EXPECT_NEAR(l0[i]->kpis.at(0).recovery, l1[i]->kpis.at(0).recovery, 1e-3);
  }
  ASSERT_FALSE(l1.empty());
  EXPECT_TRUE(l1.front()->replacement_before);
  EXPECT_EQ(Activity(l1.front()->activity, ads2), Activity(l0.front()->activity, ads2));
  // The copy's totals match the full run's.
  for (const char* k : {"productivity_life", "energy_per_kg_life", "sorbent_used_kg", "replacements",
                        "mean_capacity_at_replacement", "cycles"})
    EXPECT_NEAR(copied.kpis.at(k), full.kpis.at(k), 2e-3 * std::abs(full.kpis.at(k))) << k;
  EXPECT_LT(copied.css_solves * 2, full.css_solves);
  // The copied epochs cover the horizon.
  EXPECT_NEAR(copied.epochs.back().t_end_years, Years(cycles), 1e-12);
}

TEST(Lifetime, IntervalLivesAreCopies) { IntervalReuse(1.0, 100.0, 40.0, 0.05); }

TEST(Lifetime, ThresholdReplacesAtTheCrossing) {
  Deck deck;
  BuildDeck(deck, 2.0);
  Simulation& sim = deck.sim;
  SetHorizon(sim, 60.0);
  sim.Data().lifetime.replacement_rule = LifetimeReplacementRule::Threshold;
  sim.Data().lifetime.capacity_threshold = 0.85;
  sim.Data().lifetime.max_activity_change = 0.05;
  const LifetimeResult life = RunLifetime(sim);
  ASSERT_EQ(life.status, RunStatus::Completed) << life.message;
  ASSERT_GE(life.replacements.size(), 2u);
  const double delta = life.settings.max_activity_change;
  // Each replacement is within one epoch of the crossing.
  for (const auto& r : life.replacements) {
    EXPECT_LT(r.min_mean_activity, 0.85 + delta / 10.0);
    EXPECT_GT(r.min_mean_activity, 0.85 - delta);
  }
  // No epoch starts below the threshold, and each life starts fresh.
  for (const auto& e : life.epochs) {
    EXPECT_GE(e.mean_activity.at("Amine/" + kCO2), 0.85 - 1e-12);
    if (e.replacement_before) EXPECT_EQ(e.mean_activity.at("Amine/" + kCO2), 1.0);
  }
  EXPECT_EQ(life.lives_simulated, static_cast<int>(life.replacements.size()) + 1);
  EXPECT_NEAR(life.kpis.at("mean_capacity_at_replacement"), 0.85, delta);
  EXPECT_EQ(life.kpis.at("replacements"), static_cast<double>(life.replacements.size()));
  int yearly = 0;
  for (int n : life.yearly.replacements) yearly += n;
  EXPECT_EQ(yearly, static_cast<int>(life.replacements.size()));
  // The fill and every replacement.
  const double mass = sim.Log().sys_data.adsorbent_mass;
  EXPECT_NEAR(life.kpis.at("sorbent_used_kg"), mass * (1.0 + life.replacements.size()), 1e-12 * mass);
}

// ---- the stepping class ----------------------------------------------------------

TEST(Lifetime, SteppingMatchesBlocking) {
  auto deck = [](Deck& d) {
    BuildDeck(d, 2.0);
    SetHorizon(d.sim, 50.0, 30.0);
    d.sim.Data().lifetime.max_activity_change = 0.05;
  };
  Deck a, b;
  deck(a);
  deck(b);
  const LifetimeResult blocking = RunLifetime(a.sim);
  ASSERT_EQ(blocking.status, RunStatus::Completed) << blocking.message;

  Lifetime life(b.sim);
  ASSERT_TRUE(life.Start());
  int calls = 0;
  double last = 0.0;
  while (life.Advance(2) == RunStatus::Running) {
    ++calls;
    const double p = life.ProgressPercent();
    EXPECT_GE(p, last);
    last = p;
  }
  const LifetimeResult& stepped = life.Result();
  ASSERT_EQ(stepped.status, RunStatus::Completed) << stepped.message;
  EXPECT_GT(calls, 5);
  EXPECT_EQ(life.ProgressPercent(), 100.0);
  ASSERT_EQ(stepped.epochs.size(), blocking.epochs.size());
  for (size_t i = 0; i < stepped.epochs.size(); ++i) {
    EXPECT_EQ(stepped.epochs[i].cycles, blocking.epochs[i].cycles);
    EXPECT_EQ(Activity(stepped.epochs[i].activity_end, b.ads), Activity(blocking.epochs[i].activity_end, a.ads));
  }
  EXPECT_EQ(stepped.kpis, blocking.kpis);

  // Stop cancels.
  Deck c;
  deck(c);
  Lifetime stop(c.sim);
  ASSERT_TRUE(stop.Start());
  stop.Advance(1);
  stop.Stop();
  EXPECT_EQ(stop.Result().status, RunStatus::Cancelled);
  EXPECT_FALSE(c.sim.IsRunning());
}

TEST(Lifetime, BadSettingsFail) {
  Deck deck;
  BuildDeck(deck, 1.0);
  deck.sim.Data().cost_estimator.plant_life_years = 0.0;
  EXPECT_EQ(RunLifetime(deck.sim).status, RunStatus::Failed);
  deck.sim.Data().cost_estimator.plant_life_years = 1.0;
  deck.sim.Data().lifetime.max_activity_change = 0.0;
  EXPECT_EQ(RunLifetime(deck.sim).status, RunStatus::Failed);
}

// ---- the slow tier: the checks at the size of the design --------------------------

// a ~ 0.5 after 200 cycles with the default delta (0.02): ~30 epochs against
// 200 one-cycle epochs (~30 s).
TEST(LifetimeSlow, AdaptiveMatchesOneCyclePerEpoch) { CompareWithOneCyclePerEpoch(1.0, 200.0, 0.02); }

// Longer horizon, finer epochs.
TEST(LifetimeSlow, EpochRefinementOrder) { RefinementOrder(160.0, 40); }

// Four lives at the default delta (~20 s).
TEST(LifetimeSlow, IntervalLivesAreCopies) { IntervalReuse(1.0, 400.0, 110.0, 0.02); }

}  // namespace
}  // namespace adsim
