/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Yáñez, Relvas, Ortiz, Gorri, Mendes & Ortiz (2020), "PSA purification of waste
// hydrogen from ammonia plants to fuel cell grade", Sep. Purif. Technol. 240,
// 116334, doi:10.1016/j.seppur.2019.116334, from the open-access source of the
// same work: M. Yáñez, PhD thesis, Universidad de Cantabria (2019), Chapter 4.
// See README.md in this folder for the provenance of every value, the
// model-form audit and the attribution runs.
//
// 1. Breakthrough on zeolite 5A (H2, Ar, N2, CH4 in He; single and mixed).
// 2. A measured four-bed H2 PSA on simulated ammonia purge gas
//    (H2/N2/CH4/Ar 58/25/15/2). The 12-event cycle (Table 4.4) is laid out on
//    one bed:
//
//      AD     t_ad      feed at the bottom, H2 product at the top at P_h
//      DPE    4 s       top valve, connected to FPPE (the other bed)
//      BD     t_ad - 8  bottom, to P_l
//      PG     8 s       product in at the top, bottom at P_l
//      IDLE   t_ad - 4  both ends closed
//      FPPE   4 s       top valve, connected to DPE
//      BF     t_ad - 8  product in at the top, needle valve
//      SPPE   4 s       product of the producing bed in at the top, to P_h

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"

#include "../../fixtures/atomic_write.h"
#include "../../fixtures/validation_metrics.h"

namespace adsim {
namespace {

const std::string H2 = "Hydrogen", N2 = "Nitrogen", CH4 = "Methane", AR = "Argon", HE = "Helium";
constexpr const char* kPaper = "yanez_2020";
constexpr double kPi = 3.14159265358979323846;
constexpr double kParticleDensity = 2360.0 * (1.0 - 0.29);  // Table A.4.2 [kg/m3]
constexpr double kMolPerLN = 1.0 / (22.414 * 60.0);         // 1 LN/min in mol/s (README: the productivity column)

// Table 4.6 (b in 1/bar, dH in kJ/mol) and Table A.4.3 (k in 1/s).
struct Gas {
  std::string name;
  double q1, b1, q2, b2, dh, k, cp40, cp25;  // cp: ideal-gas C_p0 at 40 and 25 degC [J/(mol K)]
};
const Gas kGases[] = {{H2, 2.58, 2.01e-4, 0.39, 3.12e-5, 9.45, 4.9, 28.92, 28.84},
                      {N2, 2.37, 3.60e-5, 0.95, 4.85e-5, 20.88, 13.6, 29.13, 29.12},
                      {CH4, 2.79, 1.91e-5, 1.76, 1.90e-5, 23.13, 15.3, 36.27, 35.69},
                      {AR, 1.69, 1.63e-4, 5.0, 6.99e-5, 13.88, 6.1, 20.786, 20.786}};

struct Options {
  int cells = 60;            // the paper: 60 nodes
  int max_cycles = 400;
  int competition = 1;       // 0: each isotherm on its own; 1: extended (competitive) DSL; 2: IAST
  double k_scale = 1.0;
  double q_scale = 1.0;      // scale of every saturation capacity
  double h_scale = 1.0;      // bed-to-wall coefficient
  double cv_eq = 0.02;       // equalisation, blowdown and SPPE valves [mol/(s bar)]
  double cv_bf = 1e-3;       // backfill needle valve [mol/(s bar)]
  double h2_scale = 1.0;     // scale of the H2 capacities
  int second_equalisation = 0;  // 1: SPPE is an equalisation with the bed that ends its adsorption
  int long_purge = 0;        // 1: the durations of the text (BD 4 s, PG t_ad)
  double length = 0.345;     // PSA column [m]
  double temperature = 298.15;
  double p_low = 1.0;        // [bar]
  int dispersion = 1;        // 0: none; 1: Ruthven
  int isothermal = 0;
  double dead_time = 0.0;    // breakthrough: delay between the bed and the analyser [s]
  double ln = 22.414;
};

// Attribution runs from the environment: YANEZ_OPT="cells=120 competition=2".
Options OptionsFromEnvironment() {
  Options o;
  const char* env = std::getenv("YANEZ_OPT");
  if (!env) return o;
  std::stringstream ss(env);
  std::string token;
  while (ss >> token) {
    const size_t eq = token.find('=');
    const std::string key = token.substr(0, eq);
    const double v = std::atof(token.substr(eq + 1).c_str());
    if (key == "cells") o.cells = static_cast<int>(v);
    else if (key == "cycles") o.max_cycles = static_cast<int>(v);
    else if (key == "competition") o.competition = static_cast<int>(v);
    else if (key == "k_scale") o.k_scale = v;
    else if (key == "q_scale") o.q_scale = v;
    else if (key == "h_scale") o.h_scale = v;
    else if (key == "cv_eq") o.cv_eq = v;
    else if (key == "cv_bf") o.cv_bf = v;
    else if (key == "h2_scale") o.h2_scale = v;
    else if (key == "sppe") o.second_equalisation = static_cast<int>(v);
    else if (key == "long_purge") o.long_purge = static_cast<int>(v);
    else if (key == "length") o.length = v;
    else if (key == "temperature") o.temperature = v;
    else if (key == "p_low") o.p_low = v;
    else if (key == "dispersion") o.dispersion = static_cast<int>(v);
    else if (key == "isothermal") o.isothermal = static_cast<int>(v);
    else if (key == "dead_time") o.dead_time = v;
    else ADD_FAILURE() << "unknown YANEZ_OPT key " << key;
  }
  return o;
}

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.15g", v);
  return buf;
}

using Values = std::vector<std::pair<std::string, std::string>>;
void Set(Simulation& sim, const Values& values) {
  for (const auto& [path, text] : values) {
    try {
      sim.SetParameterText(path, text);
    } catch (const std::exception& e) {
      ADD_FAILURE() << "parameter " << path << " = " << text << ": " << e.what();
    }
  }
}

struct Column {
  double length, diameter, wall, mass;  // [m], [m], [m], [kg]
};

// Zeolite 5A, the column and the transport models that both decks share.
void BuildBed(Simulation& sim, const Column& c, bool helium, double h_in, const Options& o, Values& v) {
  UserData& d = sim.Data();
  std::vector<std::string> names;
  for (const auto& g : kGases) names.push_back(g.name);
  for (const auto& n : names) build::AddComponent(d, n);
  if (helium) build::AddComponent(d, HE);
  const AdsorbentID ads = build::AddAdsorbent(d, "Zeolite 5A (5ABFK)");
  build::SetIsotherm(d, ads, o.competition == 1 ? "extended_dual_site_langmuir_p" : "dual_site_langmuir_p", names);
  if (o.competition == 0)
    for (const auto& n : names) build::SetIsotherm(d, ads, "dual_site_langmuir_p", {n});
  if (o.competition == 2) build::SetMixingRule(d, ads, "iast");
  for (const auto& n : names) build::SetRateModel(d, ads, n, "ldf", "constant");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "5A");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetMomentum(d, layer, "ergun");
  build::SetDispersion(d, layer, o.dispersion ? "ruthven" : "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, h_in > 0.0 ? "constant" : "li_finlayson");
  build::SetExternalHeatTransfer(d, layer, "constant");

  const double bulk = c.mass / (kPi / 4.0 * c.diameter * c.diameter * c.length);
  v.insert(v.end(), {{"fluid.gas_heat_capacity_mode", "1"},
                     {"adsorbent[1].solid_density", Num(kParticleDensity)},
                     {"adsorbent[1].particle_void_fraction", "0.29"},
                     {"adsorbent[1].heat_capacity", "1000"},
                     {"bed.diameter", Num(c.diameter)},
                     {"wall.density", "7860"},
                     {"wall.heat_capacity", "477"},
                     {"wall.thermal_conductivity", "14.4"},
                     {"wall.thickness", Num(c.wall)},
                     {"layer[1].length", Num(c.length)},
                     {"layer[1].cells", std::to_string(o.cells)},
                     {"layer[1].bed_void_fraction", Num(1.0 - bulk / kParticleDensity)},
                     {"layer[1].particle_diameter", "0.00206"},
                     {"layer[1].heat_dispersion_coefficient", "0"},
                     {"layer[1].external_htc", "6"}});
  if (!o.dispersion) v.emplace_back("layer[1].dispersion_coefficient", "0");
  if (h_in > 0.0) v.emplace_back("layer[1].internal_htc", Num(h_in * o.h_scale));
  for (const auto& g : kGases) {
    const std::string iso = "adsorbent[1].isotherm[" + g.name + "].";
    const double q_scale = o.q_scale * (g.name == H2 ? o.h2_scale : 1.0);
    v.insert(v.end(), {{iso + "m1", Num(g.q1 * q_scale)},
                       {iso + "b1", Num(g.b1 * 1e-5)},
                       {iso + "q1", Num(g.dh * 1e3)},
                       {iso + "m2", Num(g.q2 * q_scale)},
                       {iso + "b2", Num(g.b2 * 1e-5)},
                       {iso + "q2", Num(g.dh * 1e3)},
                       {"adsorbent[1].kinetics[" + g.name + "].k", Num(g.k * o.k_scale)},
                       {"adsorbent[1].heat_of_adsorption[" + g.name + "]", Num(g.dh * 1e3)},
                       {"fluid.gas_heat_capacity[" + g.name + "]", Num(helium ? g.cp40 : g.cp25)}});
  }
  if (helium) v.emplace_back("fluid.gas_heat_capacity[" + HE + "]", "20.786");
}

using Composition = std::map<std::string, double>;
void SetComposition(Values& v, const std::string& prefix, const Composition& y) {
  for (const auto& [name, value] : y) v.emplace_back(prefix + "y[" + name + "]", Num(value));
}

// ---------------------------------------------------------------- breakthrough
struct Breakthrough {
  std::string name;
  Composition feed;       // mole fractions, He the balance
  double flow;            // [LN/min]
  double pressure;        // [bar]
  double t_end;           // [s]
  double h_in;            // Table A.4.4 [W/(m2 K)]; 0: Li-Finlayson
  double t0 = 40.0;       // initial, feed and ambient temperature [degC]
};

bool RunBreakthrough(Simulation& sim, const Breakthrough& b, const Options& o) {
  UserData& d = sim.Data();
  d.info.title = "Yanez 2020 - breakthrough " + b.name;
  Values v;
  BuildBed(sim, {0.338, 0.0316, 0.5 * (0.0349 - 0.0316), 0.19312}, true, b.h_in, o, v);
  const size_t step = build::AddStep(d, "Breakthrough");
  build::SetFlowBoundary(d, step, "bottom", "inlet");
  build::AddStream(d, step, "bottom", "Feed", "molar_flow", "constant");
  build::SetPressureBoundary(d, step, "top", "outlet", "constant");
  sim.RefreshParameters();
  Composition feed = {{H2, 0.0}, {N2, 0.0}, {CH4, 0.0}, {AR, 0.0}, {HE, 1.0}};
  for (const auto& [n, y] : b.feed) feed[n] = y, feed[HE] -= y;
  const std::string T = Num(b.t0 + 273.15), P = Num(b.pressure * 1e5);
  v.insert(v.end(), {{"bed.ambient_temperature", T},
                     {"initial.pressure", P},
                     {"initial.temperature", T},
                     {"initial.wall_temperature", T},
                     {"step[Breakthrough].time", Num(b.t_end)},
                     {"step[Breakthrough].bottom[Feed].molar_flow", Num(b.flow * kMolPerLN)},
                     {"step[Breakthrough].bottom[Feed].temperature", T},
                     {"step[Breakthrough].top.pressure", P},
                     {"css.method", "0"},
                     {"settings.max_log_points_per_step", "1000"}});
  SetComposition(v, "initial.", {{H2, 0.0}, {N2, 0.0}, {CH4, 0.0}, {AR, 0.0}, {HE, 1.0}});
  SetComposition(v, "step[Breakthrough].bottom[Feed].", feed);
  if (o.isothermal) v.emplace_back("energy_balance.energy_balance_mode", "1");
  Set(sim, v);
  d.cycle.number_of_cycles_ = 1;
  RunOptions options;
  options.on_message = [](LogLevel, const std::string&) {};
  const RunResult r = sim.Run(options);
  EXPECT_TRUE(r.Ok()) << r.message;
  return r.Ok();
}

validation::Series Outlet(const Simulation& sim, const std::string& component, double delay) {
  const TimeSeries ts = sim.Series("mole_fraction", component, SeriesLocation::Top);
  validation::Series s;
  for (size_t i = 0; i < ts.time.size(); ++i) s.t.push_back(ts.time[i] + delay), s.y.push_back(ts.values[i]);
  return validation::MakeStrictlyIncreasing(s);
}
validation::Series Temperature(const Simulation& sim, double z) {
  const TimeSeries ts = sim.Series("temperature", {}, SeriesLocation::Position, z);
  validation::Series s;
  for (size_t i = 0; i < ts.time.size(); ++i) s.t.push_back(ts.time[i]), s.y.push_back(ts.values[i] - 273.15);
  return validation::MakeStrictlyIncreasing(s);
}
const char* Short(const std::string& n) { return n == H2 ? "H2" : n == N2 ? "N2" : n == CH4 ? "CH4" : "Ar"; }

// ------------------------------------------------------------------------- PSA
struct PsaRun {
  const char* name;
  double p_high;  // [bar]
  double t_ad;    // [s]
  double pf;      // purge-to-feed ratio [mol/mol]
  bool argon = true;
};

struct Outcome {
  bool ok = false;
  std::string message;
  int cycles = 0;
  bool css = false;
  double purity = NAN, recovery = NAN;            // [%]
  double n2 = NAN, ar = NAN, ch4 = NAN;           // [ppm]
  double p_eq = NAN;                              // [bar]
  double p_bf = NAN;                              // [bar]
  double wall_s = 0.0;
};

void BuildPsa(Simulation& sim, const PsaRun& run, const Options& o) {
  UserData& d = sim.Data();
  d.info.title = "Yanez 2020 - H2 PSA, " + Num(run.p_high) + " bar, " + Num(run.t_ad) + " s, P/F " + Num(run.pf);
  d.info.description =
      "Four-bed PSA on zeolite 5A that purifies hydrogen from ammonia purge gas (H2/N2/CH4/Ar 58/25/15/2) "
      "with one equalisation, product purge and product backfill: Yanez et al., Sep. Purif. Technol. 240 (2020) "
      "116334, doi:10.1016/j.seppur.2019.116334; values from M. Yanez, PhD thesis, Universidad de Cantabria (2019).";
  Values v;
  BuildBed(sim, {o.length, 0.027, 0.0015, 0.1361}, false, 0.0, o, v);

  const size_t ad = build::AddStep(d, "Adsorption");
  build::SetFlowBoundary(d, ad, "bottom", "inlet");
  const size_t feed = build::AddStream(d, ad, "bottom", "Feed", "molar_flow", "constant");
  build::SetFlowBoundary(d, ad, "top", "outlet");
  const size_t product = build::AddValveStream(d, ad, "top", "Product", "constant");
  const size_t draw = build::AddStream(d, ad, "top", "Purge draw", "molar_flow", "constant");
  size_t provide_feed = 0, provide_out = 0, provide_product = 0;
  if (o.second_equalisation) {
    const size_t p = build::AddStep(d, "Providing");
    build::SetFlowBoundary(d, p, "bottom", "inlet");
    provide_feed = build::AddStream(d, p, "bottom", "Feed", "molar_flow", "constant");
    build::SetFlowBoundary(d, p, "top", "outlet");
    provide_out = build::AddValveStream(d, p, "top", "To bed", "constant");
    provide_product = build::AddValveStream(d, p, "top", "Product", "constant");
  }
  const size_t dpe = build::AddStep(d, "Equalisation down");
  build::SetFlowBoundary(d, dpe, "top", "outlet");
  const size_t dpe_out = build::AddValveStream(d, dpe, "top", "To bed", "constant");
  const size_t bd = build::AddStep(d, "Blowdown");
  build::SetFlowBoundary(d, bd, "bottom", "outlet");
  build::AddValveStream(d, bd, "bottom", "Off-gas", "constant");
  const size_t pg = build::AddStep(d, "Purge");
  build::SetFlowBoundary(d, pg, "top", "inlet");
  const size_t purge = build::AddStream(d, pg, "top", "Purge", "molar_flow", "constant");
  build::SetPressureBoundary(d, pg, "bottom", "outlet", "constant");
  build::AddStep(d, "Idle");
  const size_t fppe = build::AddStep(d, "Equalisation up");
  build::SetFlowBoundary(d, fppe, "top", "inlet");
  const size_t fppe_in = build::AddValveStream(d, fppe, "top", "From bed", "constant");
  const size_t bf = build::AddStep(d, "Backfill");
  build::SetFlowBoundary(d, bf, "top", "inlet");
  const size_t backfill = build::AddValveStream(d, bf, "top", "Backfill", "constant");
  const size_t sppe = build::AddStep(d, "Final pressurisation");
  build::SetFlowBoundary(d, sppe, "top", "inlet");
  const size_t final_fill = build::AddValveStream(d, sppe, "top", "Product in", "constant");
  build::Connect(d, dpe_out, fppe_in);
  build::SetBufferTank(d, purge, draw);
  build::SetBufferTank(d, backfill, product);
  if (o.second_equalisation) build::Connect(d, provide_out, final_fill);
  else build::SetBufferTank(d, final_fill, product);
  for (const auto& g : kGases) {
    if (o.second_equalisation) build::SetKPI(d, g.name, {feed, provide_feed}, {product, draw, provide_product}, {purge, backfill});
    else build::SetKPI(d, g.name, {feed}, {product, draw}, {purge, backfill, final_fill});
  }
  sim.RefreshParameters();

  const double t_short = 4.0, t_long = run.t_ad - 8.0;
  const double t_bd = o.long_purge ? t_short : t_long;
  const double t_pg = o.long_purge ? run.t_ad : 8.0;
  const double t_feed = o.second_equalisation ? run.t_ad - t_short : run.t_ad;
  const double t_idle = 2.0 * run.t_ad - 4.0 - t_bd - t_pg;
  const double n_feed = 2.0 * 22.414 / o.ln * kMolPerLN;
  const std::string T = Num(o.temperature), Ph = Num(run.p_high * 1e5), Pl = Num(o.p_low * 1e5);
  const Composition y_feed = run.argon ? Composition{{H2, 0.58}, {N2, 0.25}, {CH4, 0.15}, {AR, 0.02}}
                                       : Composition{{H2, 0.60}, {N2, 0.25}, {CH4, 0.15}, {AR, 0.0}};
  const Composition y_h2 = {{H2, 1.0}, {N2, 0.0}, {CH4, 0.0}, {AR, 0.0}};
  v.insert(v.end(), {{"bed.ambient_temperature", T},
                     {"initial.pressure", Ph},  // "Before operation, the PSA was pressurized with H2"
                     {"initial.temperature", T},
                     {"initial.wall_temperature", T},
                     {"step[Adsorption].time", Num(t_feed)},
                     {"step[Adsorption].bottom[Feed].molar_flow", Num(n_feed)},
                     {"step[Adsorption].top[Product].pressure", Ph},
                     {"step[Adsorption].top[Product].valve.cv", Num(o.cv_eq)},
                     {"step[Adsorption].top[Purge draw].molar_flow", Num(run.pf * n_feed * run.t_ad / t_feed)},
                     {"step[Equalisation down].time", Num(t_short)},
                     {"step[Equalisation down].top[To bed].pressure", Num(0.5e5 * (run.p_high + o.p_low))},
                     {"step[Equalisation down].top[To bed].valve.cv", Num(o.cv_eq)},
                     {"step[Blowdown].time", Num(t_bd)},
                     {"step[Blowdown].bottom[Off-gas].pressure", Pl},
                     {"step[Blowdown].bottom[Off-gas].valve.cv", Num(o.cv_eq)},
                     {"step[Purge].time", Num(t_pg)},
                     {"step[Purge].top[Purge].molar_flow", Num(run.pf * n_feed * run.t_ad / t_pg)},
                     {"step[Purge].bottom.pressure", Pl},
                     {"step[Idle].time", Num(t_idle)},
                     {"step[Equalisation up].time", Num(t_short)},
                     {"step[Equalisation up].top[From bed].pressure", Num(0.5e5 * (run.p_high + o.p_low))},
                     {"step[Equalisation up].top[From bed].valve.cv", Num(o.cv_eq)},
                     {"step[Backfill].time", Num(t_long)},
                     {"step[Backfill].top[Backfill].pressure", Ph},
                     {"step[Backfill].top[Backfill].valve.cv", Num(o.cv_bf)},
                     {"step[Final pressurisation].time", Num(t_short)},
                     {"step[Final pressurisation].top[Product in].pressure", Ph},
                     {"step[Final pressurisation].top[Product in].valve.cv", Num(o.cv_eq)},
                     {"css.method", "4"},
                     {"settings.acceleration_method", "2"},  // Anderson
                     {"settings.max_cycles_to_keep", "1"}});
  if (o.second_equalisation) {
    v.insert(v.end(), {{"step[Providing].time", Num(t_short)},
                       {"step[Providing].bottom[Feed].molar_flow", Num(n_feed)},
                       {"step[Providing].bottom[Feed].temperature", T},
                       {"step[Providing].top[To bed].pressure", Ph},
                       {"step[Providing].top[To bed].valve.cv", Num(o.cv_eq)},
                       {"step[Providing].top[Product].pressure", Ph},
                       {"step[Providing].top[Product].valve.cv", Num(o.cv_eq)},
                       {"step[Providing].top[Product].valve.check_valve", "true"},
                       {"step[Adsorption].top[Product].valve.check_valve", "true"}});
    SetComposition(v, "step[Providing].bottom[Feed].", y_feed);
  }
  SetComposition(v, "initial.", y_h2);
  SetComposition(v, "step[Adsorption].bottom[Feed].", y_feed);
  v.emplace_back("step[Adsorption].bottom[Feed].temperature", T);
  for (const std::string at : {"step[Purge].top[Purge].", "step[Equalisation up].top[From bed].",
                               "step[Backfill].top[Backfill].", "step[Final pressurisation].top[Product in]."}) {
    v.emplace_back(at + "temperature", T);
    SetComposition(v, at, y_h2);
  }
  if (o.isothermal) v.emplace_back("energy_balance.energy_balance_mode", "1");
  Set(sim, v);
  d.cycle.number_of_cycles_ = o.max_cycles;
}

Outcome RunPsa(Simulation& sim, const PsaRun& run, const Options& o) {
  BuildPsa(sim, run, o);
  RunOptions options;
  options.cycles = o.max_cycles;
  options.on_message = [](LogLevel, const std::string&) {};
  const RunResult r = sim.Run(options);
  Outcome out;
  out.ok = r.Ok();
  out.message = r.message;
  out.cycles = r.cycles_run;
  out.css = r.css_reached;
  out.wall_s = r.wall_time_s;
  if (!out.ok) return out;
  for (const auto& k : sim.KPIs(-1)) {
    if (k.component == H2) out.purity = 100.0 * k.purity, out.recovery = 100.0 * k.recovery;
    if (k.component == N2) out.n2 = 1e6 * k.purity;
    if (k.component == AR) out.ar = 1e6 * k.purity;
    if (k.component == CH4) out.ch4 = 1e6 * k.purity;
  }
  double sum = 0.0;
  for (const auto& e : sim.StepEndPressures(-1)) {
    if (e.step_name == "Equalisation down" || e.step_name == "Equalisation up") sum += 0.5 * e.top / 1e5;
    if (e.step_name == "Backfill") out.p_bf = e.top / 1e5;
  }
  out.p_eq = sum;
  return out;
}

// Table 4.10, runs 1-24, and Table 4.12.
const PsaRun kRuns[] = {{"Run01", 7, 90, 0.11}, {"Run02", 8, 75, 0.20}, {"Run03", 8, 75, 0.21}, {"Run04", 9, 75, 0.20},
                     {"Run05", 8, 60, 0.23}, {"Run06", 7, 60, 0.15}, {"Run07", 8, 75, 0.14}, {"Run08", 8, 75, 0.14},
                     {"Run09", 8, 75, 0.09}, {"Run10", 9, 90, 0.09}, {"Run11", 9, 90, 0.10}, {"Run12", 7, 60, 0.09},
                     {"Run13", 8, 90, 0.18}, {"Run14", 7, 75, 0.19}, {"Run15", 9, 60, 0.13}, {"Run16", 9, 60, 0.16},
                     {"Run17", 9, 90, 0.16}, {"Run18", 7, 90, 0.09}, {"Run19", 9, 75, 0.10}, {"Run20", 9, 75, 0.08},
                     {"Run21", 8, 90, 0.04}, {"Run22", 8, 75, 0.06}, {"Run23", 9, 60, 0.17}, {"Run24", 9, 90, 0.16},
                     {"Opt1", 9, 84, 0.11},  {"Opt2", 9, 83, 0.08},  {"Opt2_1", 9, 83, 0.08, false}, {"Opt3", 7, 90, 0.09}};

// The example deck, in deck file format version 3. The saved file must read
// back to the parameters of the run.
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

// ---------------------------------------------------------- asserted cases
// Regression bounds: the measured error rounded up (README "Bounds").
struct OutletBound {
  std::string component;
  double t_model;    // half-height time against the paper's Aspen model [-]
  double t_exp;      // the same against the experiment [-]
  double nrmse;      // curve against the paper's model, over the feed mole fraction [-]
};
struct BreakthroughCase {
  const char* name;
  Breakthrough run;
  std::string folder;
  std::vector<OutletBound> bounds;
  double tol_t_bottom = 0.0, tol_t_top = 0.0;  // RMSE [K]; 0: no thermocouple curve
};
class Yanez2020Breakthrough : public ::testing::TestWithParam<BreakthroughCase> {};

struct PsaCase {
  std::string run;
  int cells;
  double tol_recovery, tol_purity;  // [points]
};
class Yanez2020Psa : public ::testing::TestWithParam<PsaCase> {};

const PsaRun& FindRun(const std::string& name) {
  for (const PsaRun& r : kRuns)
    if (name == r.name) return r;
  throw std::runtime_error("no run " + name);
}

}  // namespace

TEST_P(Yanez2020Breakthrough, OutletAndTemperature) {
  const BreakthroughCase& c = GetParam();
  Simulation sim;
  ASSERT_TRUE(RunBreakthrough(sim, c.run, OptionsFromEnvironment()));
  using namespace validation;
  CaseReport report(kPaper, std::string("Breakthrough_") + c.name);
  auto& panel = report.AddPanel("Breakthrough on zeolite 5A: " + c.run.name, "Time [s]", "Outlet mole fraction");
  for (const auto& b : c.bounds) {
    const std::string gas = Short(b.component);
    const double feed = c.run.feed.at(b.component);
    const Series simulated = Outlet(sim, b.component, 0.0);
    const Series measured = LoadSeriesCsv(c.folder + "y_" + gas + "_measured.csv");
    report.CheckCrossingTime(gas + " half-height time vs experiment", simulated, measured, 0.5 * feed, b.t_exp, "Fig. 4.13, 4.15, 4.16");
    panel.Simulated(gas, simulated).Measured(gas, measured);
    if (b.t_model > 0.0) {
      const Series model = LoadSeriesCsv(c.folder + "y_" + gas + "_model.csv");
      report.CheckCrossingTime(gas + " half-height time vs paper model", simulated, model, 0.5 * feed, b.t_model, "Fig. 4.15, 4.16");
      report.CheckError(gas + " curve vs paper model", CurveRMSE(simulated, model) / feed, "nrmse", b.nrmse, "-",
                        "Fig. 4.15, 4.16", "RMSE over the feed mole fraction");
      panel.PaperModel(gas, model);
    }
  }
  if (c.tol_t_top <= 0.0) return;
  auto& heat = report.AddPanel("Bed temperature: " + c.run.name, "Time [s]", "Temperature [degC]");
  const std::string mid = c.run.name == "mix" ? "" : c.run.name + "_";
  for (const auto& [where, z, tol] : {std::tuple{"bottom", 0.025, c.tol_t_bottom}, std::tuple{"top", 0.313, c.tol_t_top}}) {
    const Series simulated = Temperature(sim, z);
    const Series measured = LoadSeriesCsv(c.folder + "T_" + where + "_" + mid + "measured.csv");
    report.CheckCurve(std::string("bed temperature at the ") + where + " thermocouple vs experiment", simulated, measured, tol, "K",
                      "Fig. 4.15, 4.16");
    heat.Simulated(where, simulated).Measured(where, measured);
  }
}

INSTANTIATE_TEST_SUITE_P(
    Yanez2020Test, Yanez2020Breakthrough,
    ::testing::Values(
        BreakthroughCase{"H2_1bar", {"H2", {{H2, 0.2}}, 0.5, 1.0, 200.0, 8.1}, "data/yanez_2020/fig4_15/", {{H2, 0.055, 0.34, 0.04}}},
        BreakthroughCase{"Ar_1bar", {"Ar", {{AR, 0.02}}, 0.5, 1.0, 300.0, 8.7}, "data/yanez_2020/fig4_15/", {{AR, 0.04, 0.20, 0.04}}},
        BreakthroughCase{"N2_1bar", {"N2", {{N2, 0.25}}, 0.5, 1.0, 700.0, 13.0}, "data/yanez_2020/fig4_15/", {{N2, 0.13, 0.11, 0.15}}, 0.40, 0.30},
        BreakthroughCase{"CH4_1bar", {"CH4", {{CH4, 0.15}}, 0.5, 1.0, 700.0, 9.8}, "data/yanez_2020/fig4_15/", {{CH4, 0.03, 0.07, 0.03}}, 0.55, 0.25},
        BreakthroughCase{"mixture_1bar",
                         {"mix", {{H2, 0.2}, {N2, 0.25}, {CH4, 0.15}, {AR, 0.02}}, 0.5, 1.0, 700.0, 15.3, 40.5},
                         "data/yanez_2020/fig4_16/",
                         {{H2, 0.06, 0.33, 0.12}, {AR, 0.06, 0.17, 0.24}, {N2, 0.125, 0.19, 0.21}, {CH4, 0.035, 0.155, 0.05}},
                         0.60, 0.50},
        BreakthroughCase{"H2_4p5bar", {"H2", {{H2, 0.2}}, 2.75, 4.5, 100.0, 0.0}, "data/yanez_2020/fig4_13_4p5bar/", {{H2, 0.0, 0.345, 0.0}}},
        BreakthroughCase{"Ar_4p5bar", {"Ar", {{AR, 0.02}}, 2.75, 4.5, 250.0, 0.0}, "data/yanez_2020/fig4_13_4p5bar/", {{AR, 0.0, 0.21, 0.0}}},
        BreakthroughCase{"N2_4p5bar", {"N2", {{N2, 0.25}}, 2.75, 4.5, 500.0, 0.0}, "data/yanez_2020/fig4_13_4p5bar/", {{N2, 0.0, 0.085, 0.0}}},
        BreakthroughCase{"CH4_4p5bar", {"CH4", {{CH4, 0.15}}, 2.75, 4.5, 500.0, 0.0}, "data/yanez_2020/fig4_13_4p5bar/", {{CH4, 0.0, 0.085, 0.0}}}),
    [](const auto& info) { return std::string(info.param.name); });

TEST_P(Yanez2020Psa, Table4_10) {
  const PsaCase& c = GetParam();
  const PsaRun& run = FindRun(c.run);
  Options o = OptionsFromEnvironment();
  if (!std::getenv("YANEZ_OPT")) o.cells = c.cells;
  Simulation sim;
  const Outcome r = RunPsa(sim, run, o);
  ASSERT_TRUE(r.ok) << r.message;
  EXPECT_TRUE(r.css) << "no cyclic steady state in " << r.cycles << " cycles";
  using namespace validation;
  CaseReport report(kPaper, "Table4.10_" + c.run);
  report.CheckAbs("H2 recovery vs experiment", r.recovery, Reference(kPaper, c.run, "H2_recovery"), c.tol_recovery);
  const RefValue purity = Reference(kPaper, c.run, "H2_purity");
  if (purity.note.find("lower bound") != std::string::npos)
    EXPECT_GE(r.purity, purity.value) << "the paper prints the purity as a lower bound";
  report.CheckAbs("H2 purity vs experiment", r.purity, purity, c.tol_purity);
  report.Info("N2 + Ar in the H2 product vs experiment", r.n2 + r.ar, Reference(kPaper, c.run, "N2_Ar"), "abs_error",
              "the engine's front is sharper than the measured one (README)");
  // CH4 is below the detection limit (100 ppm) in every measured run.
  if (Reference(kPaper, c.run, "CH4").value <= 100.0) EXPECT_LT(r.ch4, 100.0);
  // The reference run is the paper's example deck.
  if (c.run == "Run09" && !std::getenv("YANEZ_OPT")) SaveExampleDeck(sim, "../examples/decks/Yanez2020_H2_PSA_8bar.json");
}

// The six runs span the factors of the experimental design: 7 to 9 bar, 60 to
// 90 s, P/F 0.04 to 0.16. The README has the engine's results for all 28.
INSTANTIATE_TEST_SUITE_P(Yanez2020Test, Yanez2020Psa,
                         ::testing::Values(PsaCase{"Run09", 60, 9.6, 0.17}, PsaCase{"Run12", 30, 12.3, 0.19},
                                           PsaCase{"Run15", 30, 11.0, 0.03}, PsaCase{"Run18", 30, 10.3, 0.80},
                                           PsaCase{"Run21", 30, 10.1, 1.40}, PsaCase{"Run24", 30, 8.1, 0.03}),
                         [](const auto& info) { return info.param.run; });

class Yanez2020Test : public ::testing::Test {};

// Development and attribution probe: prints every quantity of the cases
// selected with YANEZ_CASES ("bt", "bt45", or run names).
TEST_F(Yanez2020Test, DISABLED_Attribution) {
  const Options o = OptionsFromEnvironment();
  const char* env = std::getenv("YANEZ_CASES");
  const std::string cases = env ? env : "Run09";
  std::stringstream ss(cases);
  std::string c;
  while (ss >> c) {
    if (c == "bt" || c == "bt45") {
      const bool hi = c == "bt45";
      const std::string dir = hi ? "data/yanez_2020/fig4_13_4p5bar/" : "data/yanez_2020/fig4_15/";
      const double q = hi ? 2.75 : 0.5, p = hi ? 4.5 : 1.0;
      std::vector<Breakthrough> all = {{"H2", {{H2, 0.2}}, q, p, hi ? 100. : 200., hi ? 0.0 : 8.1},
                                       {"Ar", {{AR, 0.02}}, q, p, hi ? 250. : 300., hi ? 0.0 : 8.7},
                                       {"N2", {{N2, 0.25}}, q, p, hi ? 500. : 700., hi ? 0.0 : 13.0},
                                       {"CH4", {{CH4, 0.15}}, q, p, hi ? 500. : 700., hi ? 0.0 : 9.8}};
      if (!hi) all.push_back({"mix", {{H2, 0.2}, {N2, 0.25}, {CH4, 0.15}, {AR, 0.02}}, q, p, 700., 15.3, 40.5});
      for (const auto& b : all) {
        Simulation sim;
        if (!RunBreakthrough(sim, b, o)) continue;
        const std::string d = b.name == "mix" ? "data/yanez_2020/fig4_16/" : dir;
        for (const auto& [n, y] : b.feed) {
          const auto s = Outlet(sim, n, o.dead_time);
          std::printf("[Yanez] bt %s P%.1f %s: t_half %.1f", b.name.c_str(), p, Short(n), validation::CrossingTime(s, 0.5 * y));
          for (const char* k : {"measured", "model"}) {
            if (hi && k[1] == 'o') continue;
            const auto r = validation::LoadSeriesCsv(d + "y_" + Short(n) + "_" + k + ".csv");
            std::printf("  %s %.1f (NRMSE %.3f)", k, validation::CrossingTime(r, 0.5 * y), validation::CurveRMSE(s, r) / y);
          }
          std::printf("  max %.4f\n", *std::max_element(s.y.begin(), s.y.end()));
        }
        if (hi || b.name == "H2" || b.name == "Ar") continue;
        for (const auto& [loc, z] : std::map<std::string, double>{{"bottom", 0.025}, {"top", 0.313}}) {
          const auto s = Temperature(sim, z);
          const std::string mid = b.name == "mix" ? "" : b.name + "_";
          const auto r = validation::LoadSeriesCsv(d + "T_" + loc + "_" + mid + "measured.csv");
          std::printf("[Yanez] bt %s T %s: max %.2f measured %.2f RMSE %.2f\n", b.name.c_str(), loc.c_str(),
                      *std::max_element(s.y.begin(), s.y.end()), *std::max_element(r.y.begin(), r.y.end()), validation::CurveRMSE(s, r));
        }
      }
      continue;
    }
    for (const PsaRun& run : kRuns) {
      if (c != run.name && c != "all") continue;
      Simulation sim;
      const Outcome r = RunPsa(sim, run, o);
      const auto ref = [&](const char* q) { return validation::Reference(kPaper, run.name, q).value; };
      std::printf("[Yanez] %-6s P%g t%g P/F %.2f: HR %.1f (%.1f)  HP %.3f (%.2f)  N2 %.0f Ar %.0f (%.0f) CH4 %.0f  p_eq %.2f p_bf %.2f  "
                  "cycles %d css %d %.0f s %s\n",
                  run.name, run.p_high, run.t_ad, run.pf, r.recovery, ref("H2_recovery"), r.purity, ref("H2_purity"), r.n2, r.ar,
                  ref("N2_Ar"), r.ch4, r.p_eq, r.p_bf, r.cycles, r.css, r.wall_s, r.ok ? "" : r.message.c_str());
      std::fflush(stdout);
    }
  }
}

}  // namespace adsim
