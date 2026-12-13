/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Sorbent degradation per cycle: the degradation block of the KPI
// quadratures (solver/kpi_quadrature.h), Simulation::Degradation and the
// degradation_rate series.
//
// Worked case: oxidative degradation of an amine sorbent (Snackers et al.,
// RSC Sustainability 2026, doi:10.1039/d6su00583g): k(T) = A exp(-E/(R T))
// with A = 1364.97 1/s at 21 % O2 and 1.01325 bar (folded into A per bar of
// O2) and E = 61500 J/mol, first order in O2. At 85 C in air the rate is
// 1.4648e-6 1/s.

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/degradation.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpi_quadrature.h"

namespace adsim {
namespace {

const std::string kCO2 = "CarbonDioxide";
const std::string kN2 = "Nitrogen";
const std::string kO2 = "Oxygen";

constexpr double kT85 = 273.15 + 85.0;
constexpr double kAir = 101325.0;
constexpr double kWorkedRate = 1.4648e-6;  // 1/s at 85 C, 21 % O2, 1.01325 bar

// The oxidative mechanism of the worked case on `deg`, of `target` and with
// activity order `n_a`.
void AddOxidative(Degradation& deg, const std::string& target, double n_a = 1.0,
                  const std::string& name = "Oxidative") {
  DegradationMechanism& m = deg.Add(name, target);
  auto* r = dynamic_cast<PowerLawRate*>(m.rate_.get());
  ASSERT_NE(r, nullptr);
  r->pre_exp_factor_.SetExpr("1364.97 / (0.21 * 1.01325)");
  r->activation_energy_ = 61500.0;
  r->order_[kO2] = 1.0;
  m.activity_order_ = n_a;
}

// A CO2 / N2 / O2 column on one amine adsorbent. Steps (in order):
// "Purge" (N2 only, from an N2-filled bed: free of O2 throughout) and "Air"
// (21 % O2 with some CO2), both flowing bottom to top at temperature T.
AdsorbentID BuildDeck(Simulation& sim, double T = kT85, int cells = 12) {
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
  const std::string Ts = std::to_string(T);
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
      {"step[Air].bottom[Air inlet].temperature", "330"},
      {"step[Air].bottom[Air inlet].y[CarbonDioxide]", "0.05"},
      {"step[Air].bottom[Air inlet].y[Oxygen]", "0.21"},
      {"step[Air].bottom[Air inlet].y[Nitrogen]", "0.74"},
      {"step[Air].top.pressure", "101325"},
  };
  for (const auto& [path, v] : values) sim.SetParameterText(path, v);
  d.settings.css.method_ = CSSMethod::NONE;
  d.cycle.number_of_cycles_ = 1;
  return ads;
}

Degradation& DegradationOf(Simulation& sim, AdsorbentID ads) {
  return sim.Data().adsorbent_directory.Get(ads).degradation_;
}

// The trapezoid over the logged rows of one step of one cell's rate.
double Trapezoid(const AxialProfile& p, size_t cell_column) {
  double sum = 0.0;
  for (size_t r = 1; r < p.rows; ++r)
    sum += 0.5 * (p.time[r] - p.time[r - 1]) * (p.values[(r - 1) * p.cols + cell_column] + p.values[r * p.cols + cell_column]);
  return sum;
}

// ---- (d) decks without degradation -----------------------------------------------

TEST(DegradationCycle, NoMechanismsNoBlock) {
  Simulation sim;
  BuildDeck(sim);
  ASSERT_TRUE(sim.Run().Ok());
  const KpiQuadratureLayout layout = KpiQuadratureLayout::For(sim.Data(), *sim.RunEquations());
  EXPECT_TRUE(layout.degradation.Empty());
  EXPECT_EQ(layout.Size(), 2 * layout.n_components + KpiQuadratureLayout::kColumnTerms +
                               layout.max_endpoints * layout.BlockSize());
  // ForSize from the deck gives the same layout as from the component count.
  const KpiQuadratureLayout by_size = KpiQuadratureLayout::ForSize(sim.Data(), *sim.RunEquations(), layout.Size());
  EXPECT_EQ(by_size.max_endpoints, layout.max_endpoints);
  EXPECT_EQ(by_size.Size(), layout.Size());
  EXPECT_EQ(KpiQuadratureLayout::ForSize(layout.n_components, layout.Size()).max_endpoints, layout.max_endpoints);
  EXPECT_TRUE(sim.Degradation().targets.empty());
  const StepBalance* b = sim.Boundaries().GetStepBalance(0, 1);
  ASSERT_NE(b, nullptr);
  EXPECT_TRUE(b->degradation.empty());
  EXPECT_THROW(sim.Series("degradation_rate"), std::invalid_argument);
  // An initial activity alone (no mechanism) adds no block either.
  Simulation aged;
  const AdsorbentID ads = BuildDeck(aged);
  DegradationOf(aged, ads).initial_activity_[kCO2] = 0.9;
  ASSERT_TRUE(aged.Run().Ok());
  EXPECT_TRUE(KpiQuadratureLayout::For(aged.Data(), *aged.RunEquations()).degradation.Empty());
  EXPECT_TRUE(aged.Degradation().targets.empty());
}

// The block integrates beside the solution with error control off: a deck
// with mechanisms (fresh activity, so the capacity is unchanged) logs and
// reports bit for bit what the deck without them does.
TEST(DegradationCycle, MechanismsLeaveTheSolutionUnchanged) {
  Simulation plain;
  BuildDeck(plain);
  ASSERT_TRUE(plain.Run().Ok());
  Simulation aged;
  const AdsorbentID ads = BuildDeck(aged);
  AddOxidative(DegradationOf(aged, ads), kCO2);
  ASSERT_TRUE(aged.Run().Ok());
  EXPECT_FALSE(KpiQuadratureLayout::For(aged.Data(), *aged.RunEquations()).degradation.Empty());
  for (int step = 0; step < 2; ++step) {
    for (const char* v : {"pressure", "temperature"}) {
      const AxialProfile a = plain.Profile(v, "", 0, step);
      const AxialProfile b = aged.Profile(v, "", 0, step);
      EXPECT_EQ(a.time, b.time) << v;
      EXPECT_EQ(a.values, b.values) << v;
    }
    for (const auto& c : {kCO2, kO2}) {
      EXPECT_EQ(plain.Profile("adsorbed_concentration", c, 0, step).values,
                aged.Profile("adsorbed_concentration", c, 0, step).values);
      EXPECT_EQ(plain.Profile("mole_fraction", c, 0, step).values, aged.Profile("mole_fraction", c, 0, step).values);
    }
    // The other quadratures are untouched.
    const StepBalance* pa = plain.Boundaries().GetStepBalance(0, step);
    const StepBalance* pb = aged.Boundaries().GetStepBalance(0, step);
    ASSERT_TRUE(pa && pb);
    EXPECT_EQ(pa->face_in_bottom, pb->face_in_bottom);
    EXPECT_EQ(pa->face_in_top, pb->face_in_top);
    EXPECT_EQ(pa->endpoint_in, pb->endpoint_in);
    EXPECT_EQ(pa->column, pb->column);
  }
  EXPECT_EQ(plain.LastResult().stats.num_steps, aged.LastResult().stats.num_steps);
}

// ---- (a) quadrature against the trapezoid of the logged rate ---------------------

TEST(DegradationCycle, QuadratureMatchesTrapezoidOfLoggedRate) {
  Simulation sim;
  const AdsorbentID ads = BuildDeck(sim);
  AddOxidative(DegradationOf(sim, ads), kCO2);
  AddOxidative(DegradationOf(sim, ads), kDegradationAllComponents, 1.0, "Thermal");
  sim.SetParameterText("settings.max_step", "0.05");  // a fine log
  ASSERT_TRUE(sim.Run().Ok());

  const DegradationCycleResult r = sim.Degradation();
  EXPECT_EQ(r.cycle, 0);
  ASSERT_EQ(r.targets.size(), 2u);
  EXPECT_EQ(r.targets[0].target, kDegradationAllComponents);  // sorted
  EXPECT_EQ(r.targets[1].target, kCO2);
  for (const auto& t : r.targets) {
    SCOPED_TRACE(t.target);
    EXPECT_TRUE(t.valid);
    EXPECT_EQ(t.adsorbent, ads);
    EXPECT_EQ(t.adsorbent_label, "Amine");
    ASSERT_EQ(t.loss_by_step.size(), 2u);
    const size_t N = t.loss_per_cell.size();
    EXPECT_EQ(N, sim.RunEquations()->pressure.var.size());
    EXPECT_GT(t.mean_loss, 0.0);
    double mean_by_step = 0.0;
    for (int step = 0; step < 2; ++step) {
      const AxialProfile p = sim.Profile("degradation_rate", t.target, 0, step);
      EXPECT_EQ(p.unit, "1/s");
      EXPECT_EQ(p.component, t.target);
      EXPECT_EQ(p.adsorbent, "Amine");
      ASSERT_EQ(p.cols + 2, N);
      for (size_t n = 1; n + 1 < N; ++n) {
        const double q = t.loss_by_step[step][n];
        const double trap = Trapezoid(p, n - 1);
        if (step == 1) EXPECT_NEAR(q, trap, 1e-4 * std::abs(trap)) << "cell " << n;
      }
      mean_by_step += t.mean_loss_by_step[step];
    }
    // The split by step sums to the cycle.
    for (size_t n = 0; n < N; ++n)
      EXPECT_DOUBLE_EQ(t.loss_per_cell[n], t.loss_by_step[0][n] + t.loss_by_step[1][n]);
    EXPECT_NEAR(mean_by_step, t.mean_loss, 1e-14 * t.mean_loss);
    // The split by mechanism sums to the bed mean.
    ASSERT_EQ(t.loss_by_mechanism.size(), 1u);
    EXPECT_NEAR(t.loss_by_mechanism.begin()->second, t.mean_loss, 1e-12 * t.mean_loss);
    // Ghost cells hold nothing.
    EXPECT_EQ(t.loss_per_cell.front(), 0.0);
    EXPECT_EQ(t.loss_per_cell.back(), 0.0);
    // (b) The O2-free purge contributes nothing.
    EXPECT_LT(t.mean_loss_by_step[0], 1e-12 * t.mean_loss);
    // The peak is a logged sample of the Air step.
    EXPECT_EQ(t.peak_step, 1);
    EXPECT_GT(t.peak_rate, 0.0);
    EXPECT_GE(t.peak_cell, 1);
    EXPECT_GE(t.peak_time, 20.0);
  }
  EXPECT_EQ(r.targets[0].loss_by_mechanism.begin()->first, "Thermal");
  EXPECT_EQ(r.targets[1].loss_by_mechanism.begin()->first, "Oxidative");

  // The series and the result agree on names and the adsorbent default.
  const TimeSeries top = sim.Series("degradation_rate", kCO2, SeriesLocation::Top);
  EXPECT_EQ(top.component, kCO2);
  EXPECT_FALSE(top.values.empty());
  EXPECT_THROW(sim.Series("degradation_rate"), std::invalid_argument);           // two targets
  EXPECT_THROW(sim.Series("degradation_rate", kN2), std::invalid_argument);      // no such target
  EXPECT_EQ(sim.DegradationCycles().size(), 1u);
}

// ---- (c), (e) constant state: da = r t a^n ------------------------------------------

TEST(DegradationCycle, ConstantStateLossIsRateTimesTime) {
  Simulation sim;
  const AdsorbentID ads = BuildDeck(sim, kT85, 2);
  // Both steps in air at 85 C from an air-filled bed with no CO2: the state
  // stays where it starts.
  for (const char* step : {"Purge", "Air"}) {
    const std::string s = std::string("step[") + step + "].bottom[" + step + " inlet].";
    sim.SetParameterText(s + "temperature", std::to_string(kT85));
    sim.SetParameterText(s + "y[CarbonDioxide]", "0");
    sim.SetParameterText(s + "y[Oxygen]", "0.21");
    sim.SetParameterText(s + "y[Nitrogen]", "0.79");
    sim.SetParameterText(s + "velocity", "1e-6");  // no pressure drop: the bed stays at 1.01325 bar
  }
  sim.SetParameterText("initial.y[Oxygen]", "0.21");
  sim.SetParameterText("initial.y[Nitrogen]", "0.79");
  Degradation& deg = DegradationOf(sim, ads);
  AddOxidative(deg, kCO2, 2.0);
  deg.initial_activity_[kCO2] = 0.8;
  ASSERT_TRUE(sim.Run().Ok());

  const DegradationCycleResult r = sim.Degradation();
  ASSERT_EQ(r.targets.size(), 1u);
  const auto& t = r.targets.front();
  const double t_cycle = 50.0;
  // The worked case's rate at a = 1 times a^2 at the held activity.
  const double expected = kWorkedRate * 0.8 * 0.8 * t_cycle;
  EXPECT_NEAR(t.mean_loss, expected, 1e-3 * expected);
  for (size_t n = 1; n + 1 < t.loss_per_cell.size(); ++n) {
    EXPECT_EQ(t.activity[n], 0.8);
    EXPECT_NEAR(t.loss_per_cell[n], expected, 1e-3 * expected) << "cell " << n;
  }
  EXPECT_NEAR(t.loss_by_step[0][1], kWorkedRate * 0.64 * 20.0, 1e-3 * kWorkedRate * 0.64 * 20.0);
  // (e) The peak rate is the worked case's (times a^2).
  EXPECT_NEAR(t.peak_rate / 0.64, kWorkedRate, 1e-3 * kWorkedRate);
}

TEST(DegradationCycle, WorkedCaseRateAt85C) {
  Simulation sim;
  const AdsorbentID ads = BuildDeck(sim, kT85, 2);
  for (const char* step : {"Purge", "Air"}) {
    const std::string s = std::string("step[") + step + "].bottom[" + step + " inlet].";
    sim.SetParameterText(s + "temperature", std::to_string(kT85));
    sim.SetParameterText(s + "y[CarbonDioxide]", "0");
    sim.SetParameterText(s + "y[Oxygen]", "0.21");
    sim.SetParameterText(s + "y[Nitrogen]", "0.79");
    sim.SetParameterText(s + "velocity", "1e-6");  // no pressure drop: the bed stays at 1.01325 bar
  }
  sim.SetParameterText("initial.y[Oxygen]", "0.21");
  sim.SetParameterText("initial.y[Nitrogen]", "0.79");
  AddOxidative(DegradationOf(sim, ads), kCO2);
  ASSERT_TRUE(sim.Run().Ok());
  const auto t = sim.Degradation().targets.at(0);
  EXPECT_NEAR(t.peak_rate, kWorkedRate, 1e-4 * kWorkedRate);
  EXPECT_NEAR(t.mean_loss, kWorkedRate * 50.0, 1e-4 * kWorkedRate * 50.0);
}

}  // namespace
}  // namespace adsim
