/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Schell, Casas, Marx & Mazzotti (2013), "Precombustion CO2 Capture by Pressure
// Swing Adsorption (PSA): Comparison of Laboratory PSA Experiments and
// Simulations", Ind. Eng. Chem. Res. 52, 8311-8322, doi:10.1021/ie3026532.
// See README.md in this folder for the provenance of every value, the
// model-form audit and the attribution runs.
//
// A measured two-bed PSA cycle: CO2/H2 (50/50) on AP3-60 activated carbon.
// The cycle (Fig. 2) is laid out on one bed, in the order of Fig. 6, so that
// the cycle time is the time axis of the figure:
//
//   Idle 2          both ends closed (t_blow - t_press; absent at 10 bar)
//   Pressurisation  feed at the bottom, linear in time to p_high
//   Adsorption      feed at the bottom, H2 product at the top at p_high
//   Peq down        bottom valve, connected to Peq up (the other bed)
//   Blowdown        bottom, p = p_low + (p_peq - p_low) exp(-0.28 t)
//   Purge           feed gas in at the top, bottom at p_low
//   Idle 1          both ends closed (t_ads - t_purge)
//   Peq up          bottom valve, connected to Peq down

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"

#include "../../fixtures/atomic_write.h"
#include "../../fixtures/validation_metrics.h"

namespace adsim {
namespace {

const std::string CO2 = "CarbonDioxide", H2 = "Hydrogen";
constexpr const char* kPaper = "schell_2013";
constexpr double kT = 298.15;        // feed, initial and ambient temperature [K]
constexpr double kPLow = 1.0e5;      // [Pa]
constexpr double kLength = 1.2;      // Table 1 [m]
constexpr double kPi = 3.14159265358979323846;

// One run of Table 2. Times [s]; `feed` is the adsorption feed flow at the
// column pressure and temperature [m3/s].
struct Run {
  const char* name;
  double p_high;  // [bar]
  double t_press, t_ads, t_blow;
  double feed = 20e-6;
  double t_peq = 3.0, t_purge = 15.0;
};
const Run k10bar = {"10bar_40s", 10.0, 30.0, 40.0, 30.0, 17e-6};  // 17 cm3/s: fitted by the authors, 20 in the experiment ("Temperature Profiles")
const Run k20bar = {"20bar_40s", 20.0, 24.0, 40.0, 50.0};
const Run k30bar = {"30bar_35s", 30.0, 28.0, 35.0, 55.0};
const Run k20s = {"20bar_20s", 20.0, 24.0, 20.0, 50.0};
const Run k60s = {"20bar_60s", 20.0, 24.0, 60.0, 50.0};
const Run k100s = {"20bar_100s", 20.0, 24.0, 100.0, 50.0};

// Model options of the attribution runs (README). The defaults are the case.
struct Options {
  int cells = 60;
  int max_cycles = 150;
  double cv_peq = 0.1;       // equalisation valve [mol/(s bar)] (assumption)
  double h_scale = 1.0;      // scale of Leva's eta1
  double h_const = 0.0;      // > 0: a constant bed-to-wall coefficient instead of Leva [W/(m2 K)]
  double h_wall = 5.0;       // wall to ambient [W/(m2 K)] (Table 3)
  double k_gas = 0.04;       // gas conductivity [W/(m K)] (Table 3); 0: the engine's polynomials
  double dh_co2 = 21000.0;   // [J/mol] (SI Table 3)
  double xi = 0.28;          // blowdown rate constant [1/s] ("Experimental Results")
  double feed_scale = 1.0;
  double k_co2 = 0.15;       // [1/s] (Table 3)
  double dispersion = 0.0;   // [m2/s]
};

// Attribution runs from the environment: SCHELL_OPT="cells=120 h_const=20".
Options OptionsFromEnvironment() {
  Options o;
  const char* env = std::getenv("SCHELL_OPT");
  if (!env) return o;
  std::string text = env, token;
  std::stringstream ss(text);
  while (ss >> token) {
    const size_t eq = token.find('=');
    const std::string key = token.substr(0, eq);
    const double v = std::atof(token.substr(eq + 1).c_str());
    if (key == "cells") o.cells = static_cast<int>(v);
    else if (key == "cycles") o.max_cycles = static_cast<int>(v);
    else if (key == "cv_peq") o.cv_peq = v;
    else if (key == "h_scale") o.h_scale = v;
    else if (key == "h_const") o.h_const = v;
    else if (key == "h_wall") o.h_wall = v;
    else if (key == "k_gas") o.k_gas = v;
    else if (key == "dh_co2") o.dh_co2 = v;
    else if (key == "xi") o.xi = v;
    else if (key == "feed_scale") o.feed_scale = v;
    else if (key == "k_co2") o.k_co2 = v;
    else if (key == "dispersion") o.dispersion = v;
    else ADD_FAILURE() << "unknown SCHELL_OPT key " << key;
  }
  return o;
}

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.15g", v);
  return buf;
}

void BuildDeck(Simulation& sim, const Run& run, const Options& o) {
  UserData& d = sim.Data();
  d.info.title = "Schell 2013 - H2 PSA, " + Num(run.p_high) + " bar, " + Num(run.t_ads) + " s adsorption";
  d.info.description =
      "Two-bed PSA of CO2/H2 (50/50) on AP3-60 activated carbon with pressure equalisation: "
      "Schell, Casas, Marx & Mazzotti, Ind. Eng. Chem. Res. 52 (2013) 8311-8322, doi:10.1021/ie3026532.";
  build::AddComponent(d, CO2);
  build::AddComponent(d, H2);
  const AdsorbentID ads = build::AddAdsorbent(d, "AP3-60");
  build::SetIsotherm(d, ads, "arrhenius_sips", {CO2, H2});
  for (const auto& c : {CO2, H2}) build::SetRateModel(d, ads, c, "ldf", "constant");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "AP3-60");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetMomentum(d, layer, "ergun");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, o.h_const > 0.0 ? "constant" : "leva");
  build::SetExternalHeatTransfer(d, layer, "constant");

  const double t_idle1 = run.t_ads - run.t_purge, t_idle2 = run.t_blow - run.t_press;
  if (t_idle2 > 0.0) build::AddStep(d, "Idle 2");
  const size_t press = build::AddStep(d, "Pressurisation");
  const size_t press_ep = build::SetPressureBoundary(d, press, "bottom", "inlet", "linear");
  const size_t adsorption = build::AddStep(d, "Adsorption");
  build::SetFlowBoundary(d, adsorption, "bottom", "inlet");
  const size_t feed_ep = build::AddStream(d, adsorption, "bottom", "Feed", "volumetric_flow", "constant");
  const size_t product_ep = build::SetPressureBoundary(d, adsorption, "top", "outlet", "constant");
  const size_t peq_down = build::AddStep(d, "Peq down");
  build::SetFlowBoundary(d, peq_down, "bottom", "outlet");
  const size_t out_ep = build::AddValveStream(d, peq_down, "bottom", "Peq out", "constant");
  const size_t blow = build::AddStep(d, "Blowdown");
  const size_t blow_ep = build::SetPressureBoundary(d, blow, "bottom", "outlet", "double_exponential");
  const size_t purge = build::AddStep(d, "Purge");
  build::SetFlowBoundary(d, purge, "top", "inlet");
  const size_t purge_ep = build::AddStream(d, purge, "top", "Purge feed", "volumetric_flow", "constant");
  const size_t purge_out_ep = build::SetPressureBoundary(d, purge, "bottom", "outlet", "constant");
  build::AddStep(d, "Idle 1");
  const size_t peq_up = build::AddStep(d, "Peq up");
  build::SetFlowBoundary(d, peq_up, "bottom", "inlet");
  const size_t in_ep = build::AddValveStream(d, peq_up, "bottom", "Peq in", "constant");
  build::Connect(d, out_ep, in_ep);
  // "Determination of Process Performance": the feed of the recovery includes pressurisation and purge.
  build::SetKPI(d, H2, {press_ep, feed_ep, purge_ep}, {product_ep});
  build::SetKPI(d, CO2, {press_ep, feed_ep, purge_ep}, {blow_ep, purge_out_ep});
  sim.RefreshParameters();

  const std::string p_guess = Num(0.5e5 * run.p_high);
  std::vector<std::pair<std::string, std::string>> v = {
      {"fluid.gas_heat_capacity_mode", "1"},
      {"fluid.gas_heat_capacity[" + CO2 + "]", "42.5"},
      {"fluid.gas_heat_capacity[" + H2 + "]", "29"},
      {"fluid.adsorbed_heat_capacity_mode", "1"},
      {"fluid.viscosity_mode", "1"},
      {"fluid.viscosity", "1.46e-5"},
      {"adsorbent[1].solid_density", "850"},
      {"adsorbent[1].heat_capacity", "1000"},
      {"adsorbent[1].thermal_conductivity", "0.15"},
      {"adsorbent[1].particle_void_fraction", Num(1.0 - 850.0 / 1965.0)},
      {"adsorbent[1].isotherm[" + CO2 + "].n_inf_a", "1.38"},
      {"adsorbent[1].isotherm[" + CO2 + "].n_inf_b", "5628"},
      {"adsorbent[1].isotherm[" + CO2 + "].k_A", "1.68e-8"},
      {"adsorbent[1].isotherm[" + CO2 + "].k_B", "9159"},
      {"adsorbent[1].isotherm[" + CO2 + "].c_ref", "0.83"},
      // The engine's amplitude is per (2/pi) atan; the paper's is per atan.
      {"adsorbent[1].isotherm[" + CO2 + "].c_amp", Num(0.072 * kPi / 2.0)},
      {"adsorbent[1].isotherm[" + CO2 + "].c_beta", "0.106"},
      {"adsorbent[1].isotherm[" + CO2 + "].c_Tref", "329"},
      {"adsorbent[1].isotherm[" + H2 + "].n_inf_a", "6.66"},
      {"adsorbent[1].isotherm[" + H2 + "].n_inf_b", "0"},
      {"adsorbent[1].isotherm[" + H2 + "].k_A", "6.97e-10"},
      {"adsorbent[1].isotherm[" + H2 + "].k_B", "9826"},
      {"adsorbent[1].isotherm[" + H2 + "].c_ref", "0.96"},
      {"adsorbent[1].isotherm[" + H2 + "].c_amp", "0"},
      {"adsorbent[1].isotherm[" + H2 + "].c_beta", "0"},
      {"adsorbent[1].isotherm[" + H2 + "].c_Tref", "273"},
      {"adsorbent[1].kinetics[" + CO2 + "].k", Num(o.k_co2)},
      {"adsorbent[1].kinetics[" + H2 + "].k", "1"},
      {"adsorbent[1].heat_of_adsorption[" + CO2 + "]", Num(o.dh_co2)},
      {"adsorbent[1].heat_of_adsorption[" + H2 + "]", "9800"},
      {"bed.diameter", "0.025"},
      {"bed.ambient_temperature", Num(kT)},
      // C_w = 4e6 J/(m3 K), R_o = 0.02 m (Table 1); no axial wall conduction.
      {"wall.density", "8000"},
      {"wall.heat_capacity", "500"},
      {"wall.thermal_conductivity", "0"},
      {"wall.thickness", "0.0075"},
      {"layer[1].length", Num(kLength)},
      {"layer[1].cells", std::to_string(o.cells)},
      {"layer[1].bed_void_fraction", Num(1.0 - 480.0 / 850.0)},
      {"layer[1].particle_diameter", "0.003"},
      {"layer[1].dispersion_coefficient", Num(o.dispersion)},
      {"layer[1].heat_dispersion_coefficient", "0"},
      {"layer[1].external_htc", Num(o.h_wall)},
      {"initial.pressure", Num(kPLow)},
      {"initial.temperature", Num(kT)},
      {"initial.wall_temperature", Num(kT)},
      {"initial.y[" + CO2 + "]", "0.5"},
      {"initial.y[" + H2 + "]", "0.5"},
      {"step[Pressurisation].time", Num(run.t_press)},
      {"step[Pressurisation].bottom.pressure_linear_end", Num(run.p_high * 1e5)},
      {"step[Adsorption].time", Num(run.t_ads)},
      {"step[Adsorption].bottom[Feed].volumetric_flow", Num(run.feed * o.feed_scale)},
      {"step[Adsorption].top.pressure", Num(run.p_high * 1e5)},
      {"step[Peq down].time", Num(run.t_peq)},
      {"step[Peq down].bottom[Peq out].pressure", p_guess},
      {"step[Peq down].bottom[Peq out].valve.cv", Num(o.cv_peq)},
      {"step[Blowdown].time", Num(run.t_blow)},
      // p = p_low + (p_peq - p_low) exp(-xi t): two equal terms.
      {"step[Blowdown].bottom.pressure_double_exponential_end", Num(kPLow)},
      {"step[Blowdown].bottom.pressure_double_exponential_rate_1", Num(o.xi)},
      {"step[Blowdown].bottom.pressure_double_exponential_rate_2", Num(o.xi)},
      {"step[Blowdown].bottom.pressure_double_exponential_weight", "0.5"},
      {"step[Purge].time", Num(run.t_purge)},
      {"step[Purge].top[Purge feed].volumetric_flow", "5e-5"},
      {"step[Purge].bottom.pressure", Num(kPLow)},
      {"step[Idle 1].time", Num(t_idle1)},
      {"step[Peq up].time", Num(run.t_peq)},
      {"step[Peq up].bottom[Peq in].pressure", p_guess},
      {"step[Peq up].bottom[Peq in].valve.cv", Num(o.cv_peq)},
      {"css.method", "4"},
      {"settings.acceleration_method", "2"},
      {"settings.max_cycles_to_keep", "1"},
  };
  if (t_idle2 > 0.0) v.emplace_back("step[Idle 2].time", Num(t_idle2));
  for (const std::string at : {"step[Pressurisation].bottom", "step[Adsorption].bottom[Feed]", "step[Purge].top[Purge feed]",
                               "step[Peq up].bottom[Peq in]"}) {
    v.emplace_back(at + ".temperature", Num(kT));
    v.emplace_back(at + ".y[" + CO2 + "]", "0.5");
    v.emplace_back(at + ".y[" + H2 + "]", "0.5");
  }
  if (o.k_gas > 0.0) {
    v.emplace_back("fluid.thermal_conductivity_mode", "1");
    v.emplace_back("fluid.thermal_conductivity", Num(o.k_gas));
  }
  if (o.h_const > 0.0) {
    v.emplace_back("layer[1].internal_htc", Num(o.h_const));
  } else {
    v.emplace_back("layer[1].leva_eta1", Num(0.813 * o.h_scale));
    v.emplace_back("layer[1].leva_eta2", "0.9");
    v.emplace_back("layer[1].leva_exp_coeff", "6");
  }
  for (const auto& [path, text] : v) {
    try {
      sim.SetParameterText(path, text);
    } catch (const std::exception& e) {
      ADD_FAILURE() << "parameter " << path << " = " << text << ": " << e.what();
    }
  }
  d.cycle.number_of_cycles_ = o.max_cycles;
}

struct Outcome {
  bool ok = false;
  std::string message;
  int cycles = 0;
  bool css = false;
  double h2_purity = NAN, h2_recovery = NAN, co2_purity = NAN, co2_recovery = NAN;  // [%]
  double p_peq = NAN;                                                                 // [bar]
};

constexpr int kThermocouples[] = {10, 35, 60, 85, 110};  // [cm] from the bottom ("Experimental Setup")

Outcome Solve(Simulation& sim, const Run& run, const Options& o) {
  BuildDeck(sim, run, o);
  RunOptions options;
  options.cycles = o.max_cycles;
  options.on_message = [](LogLevel, const std::string&) {};
  const RunResult r = sim.Run(options);
  Outcome out;
  out.ok = r.Ok();
  out.message = r.message;
  out.cycles = r.cycles_run;
  out.css = r.css_reached;
  if (!out.ok) return out;
  for (const auto& k : sim.KPIs(-1)) {
    if (k.component == H2) out.h2_purity = 100.0 * k.purity, out.h2_recovery = 100.0 * k.recovery;
    if (k.component == CO2) out.co2_purity = 100.0 * k.purity, out.co2_recovery = 100.0 * k.recovery;
  }
  // The mean of the two beds at the end of the equalisation.
  double sum = 0.0;
  for (const auto& e : sim.StepEndPressures(-1))
    if (e.step_name == "Peq up" || e.step_name == "Peq down") sum += 0.5 * e.top / 1e5;
  out.p_peq = sum;
  return out;
}

// Bed temperature at z [m] over the last cycle [degC]; time from the cycle start.
validation::Series Temperature(const Simulation& sim, double z) {
  const TimeSeries ts = sim.Series("temperature", {}, SeriesLocation::Position, z, -1);
  validation::Series s;
  for (size_t i = 0; i < ts.time.size(); ++i) {
    s.t.push_back(ts.time[i] - ts.time.front());
    s.y.push_back(ts.values[i] - 273.15);
  }
  return validation::MakeStrictlyIncreasing(s);
}

validation::RefValue FromCurve(const std::string& file, double x, const std::string& unit, const std::string& source) {
  validation::RefValue r;
  r.value = validation::Interp(validation::LoadSeriesCsv("data/schell_2013/" + file), x);
  r.unit = unit;
  r.source = source;
  return r;
}

void Print(const Run& run, const Outcome& o) {
  std::cout << "[Schell] " << run.name << ": cycles " << o.cycles << " css " << o.css << " H2 " << o.h2_purity << " / "
            << o.h2_recovery << "  CO2 " << o.co2_purity << " / " << o.co2_recovery << "  p_peq " << o.p_peq
            << std::endl;
}

// The example deck, in deck file format version 2. The version 1 writer of the
// other paper tests (test::SaveDeckAtomically) cannot hold the constant gas
// conductivity, and a deck without it is a different model (H2 recovery
// 74.4 % in place of 76.9 %). The saved file must read back to the
// parameters of the run.
void SaveExampleDeck(Simulation& sim, const std::string& path) {
  const std::string text = sim.SaveText();
  test::WriteFileAtomically(path, [&](std::ostream& out) { out << text; });
  Simulation saved = Simulation::FromFile(path);
  for (const auto& p : sim.Parameters().All()) {
    const std::string want = sim.GetParameterText(p.Path()), got = saved.GetParameterText(p.Path());
    if (p.Info().kind == ParameterKind::String)
      EXPECT_EQ(got, want) << p.Path();
    else if (got != want)  // the same number can have another text (1e-04, 0.0001)
      EXPECT_EQ(saved.GetParameter(p.Path()), sim.GetParameter(p.Path())) << p.Path();
  }
}

// Regression bounds: the measured error rounded up (README "Bounds").
struct TemperatureCase {
  Run run;
  const char* folder;
  const char* panel;
  double tol_t[5];   // RMSE per thermocouple [K], bottom to top
  double tol_p_exp;  // p_peq [bar]
  double tol_p_model;
};

void CheckTemperatures(validation::CaseReport& report, const Simulation& sim, const TemperatureCase& c) {
  auto& panel = report.AddPanel(std::string("Bed temperature over the cycle at steady state (Fig. 6") + c.panel + ")",
                                "Time in the cycle [s]", "Temperature [degC]");
  double sum = 0.0;
  for (int i = 0; i < 5; ++i) {
    const int cm = kThermocouples[i];
    char file[64];
    std::snprintf(file, sizeof(file), "data/schell_2013/%s/T_z%03dcm.csv", c.folder, cm);
    const auto measured = validation::LoadSeriesCsv(file);
    const auto simulated = Temperature(sim, 0.01 * cm);
    const std::string label = "z = " + std::to_string(cm) + " cm";
    const double e = report.CheckCurve("bed temperature at " + label + " vs experiment", simulated, measured, c.tol_t[i],
                                       "K", std::string("Fig. 6") + c.panel + " (digitised symbols)");
    sum += e * e;
    panel.Simulated(label, simulated).Measured(label, measured);
  }
  std::cout << "[Schell] pooled temperature RMSE " << std::sqrt(sum / 5.0) << " K" << std::endl;
}

void RunTemperatureCase(const TemperatureCase& c) {
  Simulation sim;
  const Outcome o = Solve(sim, c.run, OptionsFromEnvironment());
  ASSERT_TRUE(o.ok) << o.message;
  EXPECT_TRUE(o.css) << "no cyclic steady state in " << o.cycles << " cycles";
  Print(c.run, o);
  validation::CaseReport report(kPaper, std::string("Fig6_") + c.run.name);
  CheckTemperatures(report, sim, c);
  report.CheckAbs("pressure after equalisation vs experiment", o.p_peq,
                  FromCurve("fig7/p_peq_experiment.csv", c.run.p_high, "bar", "Fig. 7 (digitised asterisk)"), c.tol_p_exp);
  report.CheckAbs("pressure after equalisation vs paper model", o.p_peq,
                  FromCurve("fig7/p_peq_model.csv", c.run.p_high, "bar", "Fig. 7 (digitised circle)"), c.tol_p_model);
  // The reference run is the paper's example deck.
  if (c.run.name == std::string(k20bar.name) && !std::getenv("SCHELL_OPT"))
    SaveExampleDeck(sim, "../examples/decks/Schell2013_20bar_40s.json");
}

}  // namespace

class Schell2013Test : public ::testing::Test {};

TEST_F(Schell2013Test, Fig6a_30bar) {
  RunTemperatureCase({k30bar, "fig6_30bar", "a", {2.8, 2.4, 4.3, 4.3, 6.3}, 1.6, 0.12});
}
TEST_F(Schell2013Test, Fig6b_20bar) {
  RunTemperatureCase({k20bar, "fig6_20bar", "b", {4.1, 2.2, 2.9, 3.4, 4.9}, 1.0, 0.13});
}
TEST_F(Schell2013Test, Fig6c_10bar) {
  RunTemperatureCase({k10bar, "fig6_10bar", "c", {2.2, 2.6, 4.2, 0.65, 1.6}, 0.6, 0.08});
}

// Table 2 and Fig. 9: purity and recovery at 20 bar against the adsorption time.
struct PerformanceCase {
  Run run;
  double tol_exp[4];    // H2 purity, H2 recovery, CO2 purity, CO2 recovery [points]
  double tol_model[4];
};
class Schell2013Performance : public ::testing::TestWithParam<PerformanceCase> {};

TEST_P(Schell2013Performance, Table2) {
  const PerformanceCase& c = GetParam();
  Simulation sim;
  const Outcome o = Solve(sim, c.run, OptionsFromEnvironment());
  ASSERT_TRUE(o.ok) << o.message;
  EXPECT_TRUE(o.css) << "no cyclic steady state in " << o.cycles << " cycles";
  Print(c.run, o);
  using namespace validation;
  CaseReport report(kPaper, std::string("Table2_") + c.run.name);
  const double sim_values[] = {o.h2_purity, o.h2_recovery, o.co2_purity, o.co2_recovery};
  const char* names[] = {"H2_purity", "H2_recovery", "CO2_purity", "CO2_recovery"};
  for (int i = 0; i < 4; ++i) {
    std::string label = names[i];
    std::replace(label.begin(), label.end(), '_', ' ');
    report.CheckAbs(label + " vs experiment", sim_values[i], Reference(kPaper, c.run.name, names[i]), c.tol_exp[i]);
    report.CheckAbs(label + " vs paper model", sim_values[i],
                    FromCurve(std::string("fig9_model/") + names[i] + ".csv", c.run.t_ads, "%", "Fig. 9 (digitised line)"),
                    c.tol_model[i]);
    if (c.run.t_ads == 100.0)  // the paper ran this one twice
      report.Info(label + " vs repeat experiment", sim_values[i], Reference(kPaper, "20bar_100s_repeat", names[i]),
                  "abs_error", "the paper ran this experiment twice");
  }
}

INSTANTIATE_TEST_SUITE_P(Schell2013Test, Schell2013Performance,
                         ::testing::Values(PerformanceCase{k20s, {3.2, 6.0, 3.6, 1.8}, {0.2, 2.6, 1.4, 0.2}},
                                           PerformanceCase{k20bar, {1.4, 2.8, 1.7, 1.5}, {0.35, 0.4, 0.3, 0.35}},
                                           PerformanceCase{k60s, {1.8, 6.4, 5.5, 2.7}, {1.6, 0.5, 0.6, 1.6}},
                                           PerformanceCase{k100s, {3.4, 2.3, 1.9, 6.6}, {0.35, 0.75, 0.65, 0.8}}),
                         [](const auto& info) { return std::string(info.param.run.name); });

}  // namespace adsim
