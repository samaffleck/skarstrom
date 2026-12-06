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

}  // namespace adsim
