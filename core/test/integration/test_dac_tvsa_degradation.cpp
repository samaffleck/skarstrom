/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Illustrative DAC TVSA with oxidative sorbent degradation:
// examples/decks/Illustrative_DAC_TVSA_Degradation.json.
//
// ILLUSTRATIVE ONLY, not a reproduction of a paper. A temperature-vacuum
// swing cycle on the library adsorbent Lewatit VP OC 1065 with its oxidative
// mechanism (Snackers et al., RSC Sustainability 2026,
// doi:10.1039/d6su00583g, Table 1: first order in O2 and in the CO2 activity,
// E = 61.5 kJ/mol, A = 1364.97 1/s at 21 % O2 and 1.01325 bar). The steps
// follow the paper's cycle qualitatively: dry air pressurisation (1 min, the
// first air contact) and adsorption (5.63 h), blowdown to 0.01 bar, heating
// (250 s) and desorption (4.84 h) with a 100 C medium, then closed cooling
// with the medium ramped down to the cooling end temperature (variable
// T_cool_end) at 0.02 K/s and held for 5 min. The deck is built by
// examples/illustrative_dac_tvsa_degradation.py
// (python/tests/test_examples_build.py keeps the script and the deck equal);
// the first test loads it and saves it back in the form a load gives.
//
// The study compares the shipped cooling end temperature (85 C) with 47 C
// (near the paper's degradation-aware optimum, 46.81 C). The assertions are
// loose and physical (orderings and rough magnitudes), not the paper's
// numbers. Measured (Linux, release; CSS at cycle 5 in both cases, ~0.8 s):
//
//                                   85 C        47 C
//   loss per cycle (bed mean)       7.79e-4     5.13e-4
//   peak rate [1/s]                 1.52e-6     1.35e-7   (start of adsorption)
//   share of the loss in the pressurisation and the first 15 min of air
//                                   0.40        0.09
//   productivity [kg/(kg s)]        7.74e-7     7.49e-7
//   heat supplied [MJ/kg CO2]       6.71        6.64
//   cooling duty [MJ/kg CO2]        1.01        3.52
//   cycle time [s]                  39172       41072
//
// The paper reports 1.45e-6 1/s for a fresh sorbent at 85 C in air and about
// 40 % of the per-cycle loss right after cooling. The peak here is slightly
// higher because the bed warms above 85 C as it is pressurised and takes up
// CO2.
//
// The lifetime test (slow tier, two lifetime runs of 2.5 years with a
// replacement every year, ~25 s) measured: lifetime productivity 6.30e-7
// (85 C) and 6.54e-7 (47 C) kg/(kg s); heat 7.87 and 7.36 MJ/kg; mean
// capacity at replacement 0.572 and 0.702.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <numeric>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "../fixtures/atomic_write.h"
#include "adsim/simulation.h"
#include "adsim/solver/lifetime.h"

namespace adsim {

namespace {

const std::filesystem::path kDeck =
    std::filesystem::path("..") / "examples" / "decks" / "Illustrative_DAC_TVSA_Degradation.json";
const std::string kCO2 = "CarbonDioxide";
constexpr double kEarlyAir = 15.0 * 60.0;  // [s] of the adsorption step counted as "right after cooling"

Simulation Load(double t_cool_end_C) {
  Simulation sim = Simulation::FromFile((std::filesystem::current_path() / kDeck).string());
  sim.SetParameter("variable[T_cool_end]", 273.15 + t_cool_end_C);
  return sim;
}

double CycleTime(const Simulation& sim) {
  double t = 0.0;
  for (const auto& step : sim.Data().cycle.step_list_) t += step.step_time_.Get();
  return t;
}

struct CycleResult {
  double loss = 0.0;        // bed mean over the cycle
  double peak_rate = 0.0;   // [1/s]
  int peak_step = -1;
  double peak_time = 0.0;   // [s] from the cycle start
  double early_share = 0.0; // pressurisation + the first kEarlyAir of adsorption
  KPIRecord kpi;
  double cycle_time = 0.0;
};

CycleResult RunToCss(double t_cool_end_C) {
  Simulation sim = Load(t_cool_end_C);
  const RunResult r = sim.Run();
  EXPECT_TRUE(r.Ok()) << r.message;
  EXPECT_TRUE(r.css_reached) << r.message;
  EXPECT_TRUE(r.healthy);
  for (const auto& w : r.health_warnings) ADD_FAILURE() << w.message;

  CycleResult c;
  const DegradationCycleResult d = sim.Degradation();
  EXPECT_EQ(d.targets.size(), 1u);
  if (d.targets.empty()) return c;
  const auto& t = d.targets.front();
  EXPECT_TRUE(t.valid);
  EXPECT_EQ(t.target, kCO2);
  c.loss = t.mean_loss;
  c.peak_rate = t.peak_rate;
  c.peak_step = t.peak_step;
  c.peak_time = t.peak_time;

  // The bed mean of the rate (one adsorbent, equal cells: the mean over the
  // cells) over the first kEarlyAir of the adsorption step, by the trapezoid.
  const AxialProfile p = sim.Profile("degradation_rate", kCO2, -1, 1);
  double early = 0.0;
  auto mean_row = [&](size_t i) {
    return std::accumulate(p.values.begin() + i * p.cols, p.values.begin() + (i + 1) * p.cols, 0.0) / p.cols;
  };
  for (size_t i = 1; i < p.rows && p.time[i] - p.time[0] <= kEarlyAir; ++i)
    early += 0.5 * (mean_row(i) + mean_row(i - 1)) * (p.time[i] - p.time[i - 1]);
  c.early_share = (t.mean_loss_by_step[0] + early) / t.mean_loss;

  const auto kpis = sim.KPIs(sim.LastCycle());
  EXPECT_EQ(kpis.size(), 1u);
  if (!kpis.empty()) c.kpi = kpis.front();
  c.cycle_time = CycleTime(sim);
  std::printf("  T_cool_end %.0f C: loss %.3e, peak %.3e 1/s (step %d, %.0f s), early share %.2f, "
              "productivity %.3e kg/(kg s), heat %.3e J/kg, cooling %.3e J/kg, cycle %.0f s\n",
              t_cool_end_C, c.loss, c.peak_rate, c.peak_step, c.peak_time, c.early_share, c.kpi.productivity_mass,
              c.kpi.thermal_energy, c.kpi.cooling_duty, c.cycle_time);
  return c;
}

}  // namespace

// Fast tier: two runs of the shipped deck to CSS (~1 s each).
TEST(DacTvsaDegradation, CoolerAirContactCutsTheLoss) {
  const std::filesystem::path deck = std::filesystem::current_path() / kDeck;
  ASSERT_TRUE(std::filesystem::exists(deck)) << deck;
  {
    Simulation shipped = Simulation::FromFile(deck.string());
    test::SaveDeckAtomically(shipped.Data(), deck);
  }

  const CycleResult hot = RunToCss(85.0);
  const CycleResult cool = RunToCss(47.0);

  // (a) The fastest oxidation is at the first air contact after cooling: in
  // the pressurisation step or the first minutes of adsorption, with the bed
  // still near 85 C (the paper: 1.45e-6 1/s for a fresh sorbent at 85 C).
  // A large share of the cycle's loss falls there (the paper: about 40 %).
  const double t_press = 60.0;
  EXPECT_TRUE(hot.peak_step == 0 || (hot.peak_step == 1 && hot.peak_time < t_press + 120.0))
      << "step " << hot.peak_step << " at " << hot.peak_time << " s";
  EXPECT_GT(hot.peak_rate, 1.2e-6);
  EXPECT_LT(hot.peak_rate, 2.0e-6);
  EXPECT_GT(hot.early_share, 0.25);
  EXPECT_LT(hot.early_share, 0.6);

  // (b) Cooling to 47 C first cuts the peak by an order of magnitude and the
  // loss per cycle clearly (what remains is the slow oxidation at ambient
  // temperature over the long adsorption step).
  EXPECT_LT(cool.peak_rate, 0.2 * hot.peak_rate);
  EXPECT_LT(cool.loss, 0.8 * hot.loss);
  EXPECT_GT(cool.loss, 0.4 * hot.loss);
  EXPECT_LT(cool.early_share, 0.5 * hot.early_share);

  // (c) The cost: a longer cooling step (cycle time), more cooling duty and a
  // lower productivity of the fresh sorbent. The heat supplied barely
  // changes, because the long adsorption step brings the bed back to the
  // feed temperature in both cases.
  EXPECT_GT(cool.cycle_time, hot.cycle_time + 1000.0);
  EXPECT_GT(cool.kpi.cooling_duty, 2.0 * hot.kpi.cooling_duty);
  EXPECT_LT(cool.kpi.productivity_mass, hot.kpi.productivity_mass);
  EXPECT_GT(cool.kpi.productivity_mass, 0.9 * hot.kpi.productivity_mass);
  EXPECT_NEAR(cool.kpi.thermal_energy, hot.kpi.thermal_energy, 0.05 * hot.kpi.thermal_energy);
}

// Slow tier: two lifetime runs (2.5 years of operation, the sorbent replaced
// every year, ~25 s in all). Over the life, the cooler cycle keeps more
// capacity and so makes more CO2 per kg of sorbent, for less heat per kg.
TEST(DacTvsaDegradationSlow, CoolerCycleKeepsMoreCapacityOverTheLife) {
  auto life = [](double t_cool_end_C) {
    Simulation sim = Load(t_cool_end_C);
    sim.SetParameter("cost.plant_life_years", 2.5);
    sim.SetParameter("cost.adsorbent_replacement_years", 1.0);
    sim.SetParameter("lifetime.max_activity_change", 0.05);
    LifetimeOptions opt;
    opt.replacement_rule = LifetimeReplacementRule::Interval;
    LifetimeResult r = RunLifetime(sim, opt);
    EXPECT_TRUE(r.Ok()) << r.message;
    std::printf("  T_cool_end %.0f C: %s; productivity_life %.3e, thermal_per_kg_life %.3e, capacity at "
                "replacement %.3f\n",
                t_cool_end_C, r.message.c_str(), r.kpis.at("productivity_life"), r.kpis.at("thermal_per_kg_life"),
                r.kpis.at("mean_capacity_at_replacement"));
    return r;
  };
  const LifetimeResult hot = life(85.0);
  const LifetimeResult cool = life(47.0);
  EXPECT_EQ(hot.kpis.at("replacements"), 2.0);
  EXPECT_EQ(cool.kpis.at("replacements"), 2.0);

  const double cap_hot = hot.kpis.at("mean_capacity_at_replacement");
  const double cap_cool = cool.kpis.at("mean_capacity_at_replacement");
  EXPECT_GT(cap_hot, 0.4);  // a year of operation costs a large part of the capacity
  EXPECT_LT(cap_hot, 0.75);
  EXPECT_GT(cap_cool, cap_hot + 0.08);
  EXPECT_LT(cap_cool, 0.9);

  EXPECT_GT(cool.kpis.at("productivity_life"), hot.kpis.at("productivity_life"));
  EXPECT_LT(cool.kpis.at("thermal_per_kg_life"), hot.kpis.at("thermal_per_kg_life"));
}

// Slow tier: the cost and net-removal part of the worked example
// (docs/degradation.md; examples/illustrative_dac_tvsa_degradation.py,
// with_economics). Two lifetime runs of 20 years with a new fill every year
// (~25 s in all: the interval rule copies the later lives). The deck prices
// no sorbent and has no emission factors; the test sets the worked example's:
// Snackers et al. (2026) for the sorbent price (7.42 per kg), the interest
// (7 %), the plant life (20 years), the electricity price (0.075 per kWh) and
// the emission factors of electricity (0.2 kg/kWh), of the sorbent (3.48 +
// 1.38 kg/kg) and of the plant (6 kg per t captured, for 4 kt/year over 20
// years); assumed: heat from a heat pump with COP 2.5, cooling with COP 10,
// and the plant as 1.3 million copies of the column (about 4 kt/year).
// Measured (Linux, release):
//
//                                   85 C        47 C
//   fresh sorbent (CSS of the deck)
//     net_removal_efficiency        0.567       0.547
//     ncrc [per kg]                 2.81        3.01
//   over the life (20 years)
//     cost_per_kg_life              1.964       1.898
//     cost_per_kg_life_undiscounted 1.981       1.908
//     net_removal_efficiency_life   0.477       0.474
//     ncrc_life                     4.182       4.088
//     ncrc_life_undiscounted        4.154       4.022
//
// With a fresh sorbent the hot cycle removes CO2 more cheaply (a shorter
// cycle, less cooling); over the life the cooler cycle is cheaper per kg
// captured and per kg removed, because it keeps more capacity. The net
// removal efficiency barely changes: the cooler cycle's extra cooling
// emissions offset its slower sorbent use per kg. (The 47 C run counts 20
// fills against 19 at 85 C: its whole-cycle lives are slightly shorter than
// a year and the last one starts 2 days before the end. The extra fill counts
// against the cooler cycle.)
TEST(DacTvsaDegradationSlow, CoolerCycleRemovesCo2MoreCheaplyOverTheLife) {
  struct Case {
    KPIRecord fresh;
    LifetimeResult life;
  };
  auto run = [](double t_cool_end_C) {
    Simulation sim = Load(t_cool_end_C);
    UserData& d = sim.Data();
    std::vector<AdsorbentID> ids;
    for (const auto& [id, ads] : d.adsorbent_directory.GetAll()) ids.push_back(id);
    for (AdsorbentID id : ids) d.cost_estimator.adsorbent_cost_per_kg[id] = 7.42;
    sim.RefreshParameters();
    sim.SetParameter("cost.plant_life_years", 20.0);
    sim.SetParameter("cost.discount_rate", 0.07);
    sim.SetParameter("cost.electricity_cost_per_kWh", 0.075);
    sim.SetParameter("cost.adsorbent_replacement_years", 1.0);
    sim.SetParameter("cost.vessel_count", 1300000.0);
    sim.SetParameter("lifetime.max_activity_change", 0.05);
    sim.SetParameter("emissions.electricity", 0.2);
    sim.SetParameter("emissions.heat", 0.2 / 2.5);
    sim.SetParameter("emissions.cooling", 0.2 / 10.0);
    sim.SetParameter("emissions.construction", 6e-3 * 4e6 * 20.0);
    for (AdsorbentID id : ids) sim.SetParameter("emissions.adsorbent[" + std::to_string(id) + "]", 3.48 + 1.38);

    Case c;
    const RunResult r = sim.Run();
    EXPECT_TRUE(r.Ok()) << r.message;
    const auto kpis = sim.KPIs(sim.LastCycle());
    EXPECT_EQ(kpis.size(), 1u);
    if (!kpis.empty()) c.fresh = kpis.front();
    EXPECT_TRUE(c.fresh.emissions_missing.empty());

    LifetimeOptions opt;
    opt.replacement_rule = LifetimeReplacementRule::Interval;
    c.life = RunLifetime(sim, opt);
    EXPECT_TRUE(c.life.Ok()) << c.life.message;
    const auto& k = c.life.kpis;
    std::printf("  T_cool_end %.0f C: fresh net_removal_efficiency %.3f, ncrc %.3f; life: cost %.4f (undisc. "
                "%.4f), net_removal_efficiency %.3f, ncrc %.4f (undisc. %.4f), %g replacements\n",
                t_cool_end_C, c.fresh.net_removal_efficiency, c.fresh.ncrc, k.at("cost_per_kg_life"),
                k.at("cost_per_kg_life_undiscounted"), k.at("net_removal_efficiency_life"), k.at("ncrc_life"),
                k.at("ncrc_life_undiscounted"), k.at("replacements"));
    return c;
  };
  const Case hot = run(85.0);
  const Case cool = run(47.0);

  // Every factor the process uses is set: the net KPIs are defined, and the
  // emissions take a real but not overwhelming part of the CO2 captured.
  for (const Case* c : {&hot, &cool}) {
    EXPECT_GT(c->fresh.net_removal_efficiency, 0.3);
    EXPECT_LT(c->fresh.net_removal_efficiency, 0.9);
    const double eff_life = c->life.kpis.at("net_removal_efficiency_life");
    EXPECT_GT(eff_life, 0.3);
    EXPECT_LT(eff_life, c->fresh.net_removal_efficiency);  // the aged sorbent captures less for the same fills
    // Per kg removed costs more than per kg captured (roughly by 1 / efficiency).
    EXPECT_GT(c->life.kpis.at("ncrc_life"), 1.5 * c->life.kpis.at("cost_per_kg_life"));
    EXPECT_GT(c->life.kpis.at("ncrc_life_undiscounted"), 1.5 * c->life.kpis.at("cost_per_kg_life_undiscounted"));
  }

  // (a) With a fresh sorbent (the static estimate) the hot cycle is cheaper.
  EXPECT_LT(hot.fresh.ncrc, cool.fresh.ncrc);

  // (b) Over the life the cooler cycle is cheaper, in both forms of the cost
  // per kg captured and of the NCRC, by a few per cent.
  for (const char* name : {"cost_per_kg_life", "cost_per_kg_life_undiscounted", "ncrc_life", "ncrc_life_undiscounted"}) {
    EXPECT_LT(cool.life.kpis.at(name), hot.life.kpis.at(name)) << name;
    EXPECT_GT(cool.life.kpis.at(name), 0.9 * hot.life.kpis.at(name)) << name;
  }
  // (c) The net removal efficiency barely changes over the life.
  EXPECT_NEAR(cool.life.kpis.at("net_removal_efficiency_life"), hot.life.kpis.at("net_removal_efficiency_life"), 0.03);
}

}  // namespace adsim
