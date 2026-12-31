/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Ganesan & Grande (2026), "Impact of pressure equalization direction on product
// purity in Pressure Swing Adsorption (PSA) process", Adsorption 32, 36,
// doi:10.1007/s10450-026-00702-2 (open access). A measured four-bed biogas PSA
// (CH4/CO2 60/40) on the carbon molecular sieve KP-407, a kinetic separation, in
// which only the direction of the two pressure equalisations changes.
// See README.md in this folder for the provenance of every value, the
// model-form audit and the attribution runs.
//
// The seven steps of Fig. 1b on one bed (560 s):
//
//   A     140 s   feed at the bottom, CH4 product at the top at 3 bar; in the last
//                 20 s ("Adsorption 2") another bed takes a part of the feed for PF
//   D1    120 s   top, to the bed in E1
//   D2     20 s   top, to the bed in E2
//   EV    120 s   bottom, along the measured evacuation curve
//   E2     20 s   from the bed in D2: at the top, or at the bottom
//   E1    120 s   from the bed in D1: at the top, or at the bottom
//   PF     20 s   feed at the bottom, top closed
//
// The donor has a valve against the logged pressure of the receiver, and the
// receiver replays the flow of the donor. Thus the gas that leaves one bed enters
// the other bed in each cycle. Two connected valves conserve it only at cyclic
// steady state, and with fast valves the equalisation pressure then stays near
// its first-cycle value for hundreds of cycles.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"

#include "../../fixtures/validation_metrics.h"

namespace adsim {
namespace {

const std::string CH4 = "Methane", CO2 = "CarbonDioxide";
constexpr const char* kPaper = "ganesan_2026";
constexpr double kR = 8.31446261815324;
constexpr double kFeed = 600.0 / 22414.0 / 60.0;  // 600 sccm [mol/s]; 22.414 L/mol gives the printed productivities
constexpr double kLength = 0.2565;                // Table 1 [m]

// SI, Table S.I. 4: the multi-site Langmuir (Nitta) isotherm, CH4 then CO2.
struct MultiSite {
  double q_max[2], k0[2], dh[2], a[2];  // [mol/kg], [1/bar], [J/mol], [-]
};
constexpr MultiSite kPrinted = {{4.03, 4.71}, {1.31e-4, 5.15e-4}, {20065.0, 23387.0}, {2.77, 1.84}};
// L.A.M. Rocha, MSc thesis, Universidade do Porto (2016), Table 5.1: the same
// material (KP-407), measured. For attribution runs only.
constexpr MultiSite kRocha = {{3.493, 4.299}, {8.169e-5, 8.436e-5}, {21410.0, 23201.0}, {2.047, 1.663}};

// The loadings of the multi-site Langmuir isotherm at p (CH4, CO2) [bar].
std::pair<double, double> MultiSiteLoading(const MultiSite& m, double p_ch4, double p_co2, double T) {
  const double kp[2] = {m.k0[0] * std::exp(m.dh[0] / (kR * T)) * p_ch4, m.k0[1] * std::exp(m.dh[1] / (kR * T)) * p_co2};
  double lo = 0.0, hi = 1.0;  // the free fraction 1 - sum(q/q_max)
  for (int i = 0; i < 80; ++i) {
    const double f = 0.5 * (lo + hi);
    (f + kp[0] * std::pow(f, m.a[0]) + kp[1] * std::pow(f, m.a[1]) > 1.0 ? hi : lo) = f;
  }
  return {m.q_max[0] * kp[0] * std::pow(lo, m.a[0]), m.q_max[1] * kp[1] * std::pow(lo, m.a[1])};
}

// Extended dual-site Langmuir fits to those isotherms: m [mol/kg], b [1/Pa]
// (at infinite temperature), q [J/mol] of the two sites. README "Isotherm fit".
// The second site holds no CH4 in the first two fits, but CH4 still competes with
// CO2 for it, so its b2 is not zero.
struct DualSite {
  double m1, b1, q1, m2, b2, q2;
};
struct Fit {
  DualSite ch4, co2;
};
const Fit kFits[] = {
    {{2.0761, 2.4469e-9, 20161, 0.0, 1.9866e-8, 10995}, {0.79553, 8.4188e-9, 25271, 3.2736, 5.3675e-9, 22039}},          // printed
    {{2.1331, 1.7337e-9, 20935, 0.0, 3.7998e-8, 9497}, {0.77928, 4.5927e-9, 26787, 3.2879, 7.2267e-9, 21327}},          // printed, 4 times the CH4 weight
    {{1.7414, 1.4564e-9, 21490, 0.77579, 4.5066e-10, 19937}, {1.4910, 1.6958e-9, 23348, 2.3224, 4.1591e-10, 23126}},   // Rocha
    {{2.0037, 2.4329e-09, 20196, 0, 2.1028e-08, 11012}, {0.90379, 2.1862e-09, 24527, 3.0145, 1.1891e-09, 22236}}};  // the printed parameters with K0(CO2) = 1.15e-4 1/bar

std::pair<double, double> DualSiteLoading(const Fit& f, double p_ch4, double p_co2, double T) {
  const auto b = [&](double b0, double q) { return b0 * std::exp(q / (kR * T)) * 1e5; };
  const double a1 = b(f.ch4.b1, f.ch4.q1) * p_ch4, c1 = b(f.co2.b1, f.co2.q1) * p_co2;
  const double a2 = b(f.ch4.b2, f.ch4.q2) * p_ch4, c2 = b(f.co2.b2, f.co2.q2) * p_co2;
  return {f.ch4.m1 * a1 / (1 + a1 + c1) + f.ch4.m2 * a2 / (1 + a2 + c2),
          f.co2.m1 * c1 / (1 + a1 + c1) + f.co2.m2 * c2 / (1 + a2 + c2)};
}

enum Direction { kTopToTop = 0, kE2TopToBottom = 1, kBothTopToBottom = 2 };
const char* const kNames[] = {"TopToTop", "E2TopToBottom", "BothTopToBottom"};

struct Options {
  int cells = 20;
  int max_cycles = 400;           // cyclic steady state comes after 100 to 140
  double temperature = 298.15;   // Table 2 is at 298 K
  int isotherm = 0;              // index in kFits
  double ch4_capacity = 1.0;     // attribution: scales the CH4 loading
  double k_co2 = 1.58e-2, k_ch4 = 3.62e-5;  // Table S.I. 4 [1/s]
  int macropore = 1;             // 0: the micropore LDF alone
  double tortuosity = 3.0, pore_radius = 50e-9;
  int evacuation = 0;            // 0: measured curve; 1: linear in 120 s; 2: linear in 30 s
  double p_low = 0.1595;         // end of the measured curve [bar]
  double p_ads = 3.0;            // [bar]
  double split = 0.39;           // part of the feed that the bed in PF takes
  double cv = 3e-3;              // equalisation valves [mol/(s bar)]
  double extra_porosity = 0.0;   // attribution: a dead volume, spread over the bed
  int ltne = 1;                  // gas and solid temperatures
  int isothermal = 0;
  double h_wall = 18.5;          // [W/(m2 K)]
  int dispersion = 1;            // 1: Ruthven; 2: Wakao-Funazkri; 0: none
  int css = 1;                   // 0: run max_cycles with no acceleration
  double p0 = 3.0, y0 = 0.05;    // initial pressure [bar] and CO2 mole fraction
  // Donor end pressures [bar] with a line pressure drop; 0: the valve
  double p_d1 = 0.0, p_d2 = 0.0;
};

// Attribution runs from the environment: GANESAN_OPT="cells=40 k_co2=0.03".
Options OptionsFromEnvironment() {
  Options o;
  const char* env = std::getenv("GANESAN_OPT");
  if (!env) return o;
  std::stringstream ss(env);
  std::string token;
  while (ss >> token) {
    const size_t eq = token.find('=');
    const std::string key = token.substr(0, eq);
    const double v = std::atof(token.substr(eq + 1).c_str());
    if (key == "cells") o.cells = static_cast<int>(v);
    else if (key == "cycles") o.max_cycles = static_cast<int>(v);
    else if (key == "temperature") o.temperature = v;
    else if (key == "isotherm") o.isotherm = static_cast<int>(v);
    else if (key == "ch4_capacity") o.ch4_capacity = v;
    else if (key == "k_co2") o.k_co2 = v;
    else if (key == "k_ch4") o.k_ch4 = v;
    else if (key == "macropore") o.macropore = static_cast<int>(v);
    else if (key == "tortuosity") o.tortuosity = v;
    else if (key == "pore_radius") o.pore_radius = v;
    else if (key == "evacuation") o.evacuation = static_cast<int>(v);
    else if (key == "p_low") o.p_low = v;
    else if (key == "p_ads") o.p_ads = v;
    else if (key == "split") o.split = v;
    else if (key == "cv") o.cv = v;
    else if (key == "extra_porosity") o.extra_porosity = v;
    else if (key == "ltne") o.ltne = static_cast<int>(v);
    else if (key == "isothermal") o.isothermal = static_cast<int>(v);
    else if (key == "h_wall") o.h_wall = v;
    else if (key == "dispersion") o.dispersion = static_cast<int>(v);
    else if (key == "css") o.css = static_cast<int>(v);
    else if (key == "p0") o.p0 = v;
    else if (key == "y0") o.y0 = v;
    else if (key == "p_d1") o.p_d1 = v;
    else if (key == "p_d2") o.p_d2 = v;
    else ADD_FAILURE() << "unknown GANESAN_OPT key " << key;
  }
  return o;
}

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.15g", v);
  return buf;
}

using Values = std::vector<std::pair<std::string, std::string>>;

void Build(Simulation& sim, Direction direction, const Options& o) {
  UserData& d = sim.Data();
  d.info.title = std::string("Biogas PSA on a carbon molecular sieve, ") + kNames[direction];
  Values v;
  const std::string T = Num(o.temperature);

  // ---- bed
  for (const auto& c : {CH4, CO2}) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "CMS KP-407");
  build::SetIsotherm(d, ads, "extended_dual_site_langmuir_p", {CH4, CO2});
  for (const auto& c : {CH4, CO2}) build::SetRateModel(d, ads, c, "ldf", "series_resistance");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, o.ltne ? "ltne" : "lte");
  build::SetParticleHeatTransfer(d, "film");
  const size_t layer = build::AddLayer(d, "CMS");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetMomentum(d, layer, "ergun");
  build::SetDispersion(d, layer, o.dispersion == 1 ? "ruthven" : o.dispersion == 2 ? "wakao_funazkri" : "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  v.insert(v.end(), {{"adsorbent[1].solid_density", "1060"},
                     {"adsorbent[1].particle_void_fraction", Num(0.46 + o.extra_porosity)},
                     {"adsorbent[1].heat_capacity", "880"},
                     {"bed.diameter", "0.02"},
                     {"bed.ambient_temperature", T},
                     {"wall.density", "7860"},
                     {"wall.heat_capacity", "477"},
                     {"wall.thickness", "0.009"},
                     {"layer[1].length", Num(kLength)},
                     {"layer[1].cells", std::to_string(o.cells)},
                     {"layer[1].bed_void_fraction", "0.37"},
                     {"layer[1].particle_diameter", "0.0016"},
                     {"layer[1].heat_dispersion_coefficient", "0"},
                     {"layer[1].internal_htc", Num(o.h_wall)},
                     {"layer[1].external_htc", "45"}});
  if (o.dispersion == 0) v.emplace_back("layer[1].dispersion_coefficient", "0");
  Fit fit = kFits[o.isotherm];
  fit.ch4.m1 *= o.ch4_capacity;
  fit.ch4.m2 *= o.ch4_capacity;
  for (const auto& [name, s, k, dh] : {std::tuple{CH4, fit.ch4, o.k_ch4, 20065.0}, std::tuple{CO2, fit.co2, o.k_co2, 23387.0}}) {
    const std::string iso = "adsorbent[1].isotherm[" + name + "].", kin = "adsorbent[1].kinetics[" + name + "].";
    v.insert(v.end(), {{iso + "m1", Num(s.m1)}, {iso + "b1", Num(s.b1)}, {iso + "q1", Num(s.q1)},
                       {iso + "m2", Num(s.m2)}, {iso + "b2", Num(s.b2)}, {iso + "q2", Num(s.q2)},
                       {"adsorbent[1].heat_of_adsorption[" + name + "]", Num(dh)},
                       {kin + "k", Num(k)}});
    if (o.macropore)
      v.insert(v.end(), {{kin + "resistances.film", "true"},
                         {kin + "resistances.macropore", "true"},
                         {kin + "resistances.knudsen", "true"},
                         {kin + "macropore_void_fraction", "0.46"},
                         {kin + "tortuosity", Num(o.tortuosity)},
                         {kin + "pore_radius", Num(o.pore_radius)}});
  }

  // ---- cycle
  const std::string r2 = direction == kTopToTop ? "top" : "bottom";
  const std::string r1 = direction == kBothTopToBottom ? "bottom" : "top";
  const auto feed_step = [&](const std::string& name, double time, double flow, bool product) {
    const size_t step = build::AddStep(d, name);
    build::SetFlowBoundary(d, step, "bottom", "inlet");
    const size_t id = build::AddStream(d, step, "bottom", "Feed", "molar_flow", "constant");
    const std::string at = "step[" + name + "].";
    v.insert(v.end(), {{at + "time", Num(time)}, {at + "bottom[Feed].molar_flow", Num(flow)}, {at + "bottom[Feed].temperature", T},
                       {at + "bottom[Feed].y[" + CH4 + "]", "0.6"}, {at + "bottom[Feed].y[" + CO2 + "]", "0.4"}});
    size_t out = 0;
    if (product) {
      out = build::SetPressureBoundary(d, step, "top", "outlet", "constant");
      v.emplace_back(at + "top.pressure", Num(o.p_ads * 1e5));
    }
    return std::pair{id, out};
  };
  const auto donor = [&](const std::string& name, double time, double p_set, double p_first) {
    const size_t step = build::AddStep(d, name);
    const std::string at = "step[" + name + "].";
    v.emplace_back(at + "time", Num(time));
    if (p_set > 0.0) {  // a line pressure drop: the donor ends at a set pressure
      const size_t id = build::SetPressureBoundary(d, step, "top", "outlet", "exponential");
      v.insert(v.end(), {{at + "top.pressure_exponential_end", Num(p_set * 1e5)},
                         {at + "top.pressure_exponential_use_step_time", "false"},
                         {at + "top.pressure_exponential_time", "10"},
                         {at + "top.pressure_exponential_factor", "100"}});
      return id;
    }
    build::SetFlowBoundary(d, step, "top", "outlet");
    const size_t id = build::AddValveStream(d, step, "top", "To bed", "constant");
    v.insert(v.end(), {{at + "top[To bed].pressure", Num(p_first * 1e5)}, {at + "top[To bed].valve.cv", Num(o.cv)}});
    return id;
  };
  const auto receiver = [&](const std::string& name, double time, const std::string& end, double flow) {
    const size_t step = build::AddStep(d, name);
    build::SetFlowBoundary(d, step, end, "inlet");
    const size_t id = build::AddStream(d, step, end, "From bed", "molar_flow", "constant");
    const std::string at = "step[" + name + "].", stream = at + end + "[From bed].";
    v.insert(v.end(), {{at + "time", Num(time)}, {stream + "molar_flow", Num(flow)}, {stream + "temperature", T},
                       {stream + "y[" + CH4 + "]", "0.95"}, {stream + "y[" + CO2 + "]", "0.05"}});
    return id;
  };

  const auto [feed1, product1] = feed_step("Adsorption 1", 120.0, kFeed, true);
  const auto [feed2, product2] = feed_step("Adsorption 2", 20.0, (1.0 - o.split) * kFeed, true);
  const size_t d1 = donor("D1", 120.0, o.p_d1, 1.8);
  const size_t d2 = donor("D2", 20.0, o.p_d2, 1.2);
  const size_t ev = build::AddStep(d, "Evacuation");
  build::SetPressureBoundary(d, ev, "bottom", "outlet", o.evacuation ? "linear" : "exponential");
  const std::string p_ev = "step[Evacuation].bottom.pressure_";
  v.emplace_back("step[Evacuation].time", "120");
  if (o.evacuation) {
    v.insert(v.end(), {{p_ev + "linear_end", "15000"},
                       {p_ev + "linear_use_step_time", "false"},
                       {p_ev + "linear_time", o.evacuation == 1 ? "120" : "30"}});
  } else {
    // Fig. 2a: P = 0.1595 + (P0 - 0.1595) exp(-0.288 t) [bar, s] (data README)
    v.insert(v.end(), {{p_ev + "exponential_end", Num(o.p_low * 1e5)},
                       {p_ev + "exponential_use_step_time", "false"},
                       {p_ev + "exponential_time", "10"},
                       {p_ev + "exponential_factor", Num(std::exp(2.88))}});
  }
  const size_t e2 = receiver("E2", 20.0, r2, 1e-4);
  const size_t e1 = receiver("E1", 120.0, r1, 1.7e-5);
  build::Connect(d, d2, e2);
  build::Connect(d, d1, e1);
  const size_t feed3 = feed_step("Feed pressurisation", 20.0, o.split * kFeed, false).first;
  for (const auto& c : {CH4, CO2}) build::SetKPI(d, c, {feed1, feed2, feed3}, {product1, product2});

  v.insert(v.end(), {{"initial.pressure", Num(o.p0 * 1e5)},
                     {"initial.temperature", T},
                     {"initial.wall_temperature", T},
                     {"initial.y[" + CH4 + "]", Num(1.0 - o.y0)},
                     {"initial.y[" + CO2 + "]", Num(o.y0)},
                     {"css.method", o.css ? "4" : "0"},
                     {"css.min_cycles", "30"},
                     {"settings.acceleration_method", o.css ? "2" : "0"},  // Anderson
                     {"settings.max_cycles_to_keep", "1"}});
  if (o.isothermal) v.emplace_back("energy_balance.energy_balance_mode", "1");
  sim.RefreshParameters();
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
  bool ok = false, css = false, healthy = false;
  std::string message;
  int cycles = 0;
  double purity = NAN, recovery = NAN, tail = NAN;  // CH4 product, CH4 recovery, CO2 in the tail gas [%]
  double d1 = NAN, d2 = NAN, e2 = NAN, e1 = NAN, pf = NAN;  // end pressures [bar]
  double closure[2] = {NAN, NAN};  // (in - out) / in of CH4 and CO2 [-]
  double exchange = NAN;           // largest |donor - receiver| / donor moles of the two equalisations [-]
  validation::Series pressure, temperature[3];  // one cycle; x/L = 0.15, 0.40, 0.625
  double wall_s = 0.0;
};
constexpr double kThermocouples[3] = {0.15, 0.40, 0.625};

double Moles(const Simulation& sim, const StreamInfo& s, const std::string& component = {}) {
  const TimeSeries n = component.empty() ? sim.StreamSeries(s.step, s.name, "molar_flow_rate")
                                         : sim.StreamSeries(s.step, s.name, "molar_flow", component);
  double sum = 0.0;
  for (size_t i = 1; i < n.time.size(); ++i) sum += 0.5 * (n.values[i] + n.values[i - 1]) * (n.time[i] - n.time[i - 1]);
  return std::abs(sum);
}

Outcome RunCycle(Direction direction, const Options& o) {
  Simulation sim;
  Build(sim, direction, o);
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
  for (const auto& k : sim.KPIs(-1))
    if (k.component == CH4) out.purity = 100.0 * k.purity, out.recovery = 100.0 * k.recovery;

  std::map<std::string, double> total;
  double in[2] = {0, 0}, product[2] = {0, 0}, tail[2] = {0, 0};
  for (const StreamInfo& s : sim.Streams()) {
    total[s.step_name] += s.location == BoundaryLocation::TOP || s.step_name[0] == 'E' ? Moles(sim, s) : 0.0;
    for (int c = 0; c < 2; ++c) {
      const std::string& name = c == 0 ? CH4 : CO2;
      const bool ads = s.step_name.rfind("Adsorption", 0) == 0;
      if (s.step_name == "Evacuation") tail[c] += Moles(sim, s, name);
      else if (ads && s.location == BoundaryLocation::TOP) product[c] += Moles(sim, s, name);
      else if (ads || s.step_name == "Feed pressurisation") in[c] += Moles(sim, s, name);
    }
  }
  for (int c = 0; c < 2; ++c) out.closure[c] = (in[c] - product[c] - tail[c]) / in[c];
  out.tail = 100.0 * tail[1] / (tail[0] + tail[1]);
  out.exchange = std::max(std::abs(1.0 - total["E1"] / total["D1"]), std::abs(1.0 - total["E2"] / total["D2"]));

  for (const auto& e : sim.StepEndPressures(-1)) {
    if (e.step_name == "D1") out.d1 = e.top / 1e5;
    if (e.step_name == "D2") out.d2 = e.top / 1e5;
    if (e.step_name == "E2") out.e2 = e.top / 1e5;
    if (e.step_name == "E1") out.e1 = e.top / 1e5;
    if (e.step_name == "Feed pressurisation") out.pf = e.top / 1e5;
  }
  const auto series = [](const TimeSeries& ts, double scale) {
    validation::Series s;
    for (size_t i = 0; i < ts.time.size(); ++i) s.t.push_back(ts.time[i] - ts.time.front()), s.y.push_back(ts.values[i] * scale);
    return validation::MakeStrictlyIncreasing(s);
  };
  out.pressure = series(sim.Series("pressure", {}, SeriesLocation::Position, 0.5 * kLength), 1e-5);
  for (int i = 0; i < 3; ++i)
    out.temperature[i] = series(sim.Series("temperature", {}, SeriesLocation::Position, kThermocouples[i] * kLength), 1.0);
  return out;
}

void Print(Direction direction, const Outcome& r) {
  std::printf("[Ganesan] %-15s CH4 %.3f rec %.2f CO2 tail %.2f | D1 %.3f D2 %.3f E2 %.3f E1 %.3f PF %.3f | closure %.1e %.1e exchange %.1e | "
              "cycles %d css %d %.0f s %s\n",
              kNames[direction], r.purity, r.recovery, r.tail, r.d1, r.d2, r.e2, r.e1, r.pf, r.closure[0], r.closure[1], r.exchange,
              r.cycles, r.css, r.wall_s, r.ok ? "" : r.message.c_str());
  std::fflush(stdout);
}

// CH4 takes 50 cycles to come to its steady loading (1/k = 7.7 h), so a small
// change between two cycles is not enough: the moles of the cycle must close.
void ExpectSteady(const Outcome& r) {
  EXPECT_TRUE(r.css) << "no cyclic steady state in " << r.cycles << " cycles";
  EXPECT_LT(std::abs(r.closure[0]), 1e-3) << "CH4 still accumulates";
  EXPECT_LT(std::abs(r.closure[1]), 1e-3) << "CO2 still accumulates";
  EXPECT_LT(r.exchange, 1e-3) << "the gas that leaves the donor is not the gas that enters the receiver";
}

}  // namespace

class Ganesan2026Test : public ::testing::Test {};

// The dual-site fits against the multi-site Langmuir isotherm of the paper, over
// 290 to 306 K, 0.05 to 3 bar and all compositions.
TEST_F(Ganesan2026Test, IsothermFit) {
  double sum[2] = {0, 0}, worst[2] = {0, 0};
  int n[2] = {0, 0};
  for (double T : {290.0, 298.15, 306.0})
    for (double p : {0.05, 0.15, 0.3, 0.6, 1.2, 1.8, 2.4, 3.0})
      for (double y : {0.0, 0.02, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 0.95, 1.0}) {
        const auto q = MultiSiteLoading(kPrinted, p * (1 - y), p * y, T);
        const auto f = DualSiteLoading(kFits[0], p * (1 - y), p * y, T);
        const double ref[2] = {q.first, q.second}, fit[2] = {f.first, f.second};
        for (int c = 0; c < 2; ++c) {
          if (ref[c] < 0.02) continue;
          const double e = fit[c] / ref[c] - 1.0;
          sum[c] += e * e, worst[c] = std::max(worst[c], std::abs(e)), ++n[c];
        }
      }
  validation::CaseReport report(kPaper, "IsothermFit");
  // Measured: CH4 0.106 (max 0.51), CO2 0.0169 (max 0.045).
  report.CheckError("CH4 loading, dual-site fit vs multi-site Langmuir", std::sqrt(sum[0] / n[0]), "rel_error", 0.11, "-",
                    "SI, Table S.I. 4", "RMS of the relative error over 290-306 K, 0.05-3 bar, all compositions");
  report.CheckError("CO2 loading, dual-site fit vs multi-site Langmuir", std::sqrt(sum[1] / n[1]), "rel_error", 0.018, "-",
                    "SI, Table S.I. 4", "RMS of the relative error over 290-306 K, 0.05-3 bar, all compositions");
  EXPECT_LT(worst[1], 0.05);
}

// Tables 2 and 3: the three equalisation configurations, and the change of the
// purity with the direction, which is the experiment of the paper.
TEST_F(Ganesan2026Test, EqualisationDirection) {
  using namespace validation;
  const Options o = OptionsFromEnvironment();
  Outcome r[3];
  for (int i = 0; i < 3; ++i) {
    r[i] = RunCycle(static_cast<Direction>(i), o);
    ASSERT_TRUE(r[i].ok) << kNames[i] << ": " << r[i].message;
    Print(static_cast<Direction>(i), r[i]);
    ExpectSteady(r[i]);
    // The two beds of an equalisation end at one pressure. The CSS test does not
    // see this: it compares the bed at the end of the cycle.
    EXPECT_NEAR(r[i].d1, r[i].e1, 0.005);
    EXPECT_NEAR(r[i].d2, r[i].e2, 0.005);
  }

  // Regression bounds: the measured errors rounded up (README "Bounds").
  const double tol_exp[] = {4.8, 4.9, 4.7}, tol_model[] = {5.0, 4.8, 4.6}, tol_tail[] = {4.3, 4.4, 6.5};
  for (int i = 0; i < 3; ++i) {
    CaseReport report(kPaper, kNames[i]);
    report.CheckAbs("CH4 purity vs experiment", r[i].purity, Reference(kPaper, kNames[i], "CH4_purity_exp"), tol_exp[i]);
    report.CheckAbs("CH4 purity vs paper model", r[i].purity, Reference(kPaper, kNames[i], "CH4_purity_model"), tol_model[i]);
    report.CheckAbs("CO2 in the tail gas vs experiment", r[i].tail, Reference(kPaper, kNames[i], "CO2_tail_exp"), tol_tail[i]);
    report.Info("CH4 recovery vs experiment", r[i].recovery, Reference(kPaper, kNames[i], "CH4_recovery_exp"), "abs_error",
                "the measured value follows from the compositions, so it is not an independent measurement");
    if (i != kTopToTop) continue;
    report.CheckAbs("pressure after D1 vs experiment", r[i].d1, Reference(kPaper, kNames[i], "P_after_D1_exp"), 0.15);
    report.CheckAbs("pressure after D2 vs experiment", r[i].d2, Reference(kPaper, kNames[i], "P_after_D2_exp"), 0.20);
    report.CheckAbs("pressure after D1 vs paper model", r[i].d1, Reference(kPaper, kNames[i], "P_after_D1_model"), 0.09);
    report.CheckAbs("pressure after D2 vs paper model", r[i].d2, Reference(kPaper, kNames[i], "P_after_D2_model"), 0.15);
    const std::string data = "data/ganesan_2026/";
    const Series p_exp = LoadSeriesCsv(data + "fig2a_pressure_exp.csv");
    report.CheckCurve("bed pressure over one cycle vs experiment", r[i].pressure, p_exp, 0.18, "bar", "Fig. 2a (digitised)");
    report.AddPanel("Bed pressure over one cycle, top-to-top equalisation", "Time [s]", "Pressure [bar]")
        .Simulated("pressure", r[i].pressure)
        .Measured("pressure", p_exp)
        .PaperModel("pressure", LoadSeriesCsv(data + "fig2a_pressure_model.csv"));
    auto& heat = report.AddPanel("Bed temperature over one cycle, top-to-top equalisation", "Time [s]", "Temperature [K]");
    const char* const file[] = {"x015", "x040", "x0625"};
    const char* const label[] = {"x/L = 0.15", "x/L = 0.40", "x/L = 0.625"};
    const double tol_t[] = {4.1, 3.4, 1.4};  // measured 3.89, 3.18, 1.27
    for (int k = 0; k < 3; ++k) {
      const Series t_exp = LoadSeriesCsv(data + "fig2b_temperature_" + file[k] + "_exp.csv");
      report.CheckCurve(std::string("bed temperature at ") + label[k] + " vs experiment", r[i].temperature[k], t_exp, tol_t[k], "K",
                        "Fig. 2b (digitised)");
      heat.Simulated(label[k], r[i].temperature[k]).Measured(label[k], t_exp);
    }
  }

  // The acceptance test of this case: the change of the purity relative to
  // top-to-top equalisation, within 0.4 percentage points of the experiment.
  CaseReport report(kPaper, "DirectionEffect");
  const double e2 = r[1].purity - r[0].purity, both = r[2].purity - r[0].purity;
  report.CheckAbs("change of the CH4 purity, E2 top to bottom, vs experiment", e2, Reference(kPaper, "DirectionEffect", "E2_exp"), 0.4);
  report.CheckAbs("change of the CH4 purity, E1 and E2 top to bottom, vs experiment", both, Reference(kPaper, "DirectionEffect", "Both_exp"), 0.4);
  report.Info("change of the CH4 purity, E2 top to bottom, vs paper model", e2, Reference(kPaper, "DirectionEffect", "E2_model"), "abs_error", "");
  report.Info("change of the CH4 purity, E1 and E2 top to bottom, vs paper model", both, Reference(kPaper, "DirectionEffect", "Both_model"), "abs_error", "");
  EXPECT_LT(both, e2);
  EXPECT_LT(e2, 0.0);
}

// Table S.I. 11: 0.05 bar in the top-to-bottom line. The donor ends at a set
// pressure 0.05 bar above the receiver, and the receiver replays its flow.
TEST_F(Ganesan2026Test, LinePressureDrop) {
  using namespace validation;
  for (const Direction direction : {kE2TopToBottom, kBothTopToBottom}) {
    Options o = OptionsFromEnvironment();
    // The end pressures that give a difference of 0.05 bar.
    if (o.p_d2 <= 0.0) o.p_d2 = direction == kE2TopToBottom ? 1.0367 : 1.0545;
    if (o.p_d1 <= 0.0 && direction == kBothTopToBottom) o.p_d1 = 1.936;
    const Outcome r = RunCycle(direction, o);
    ASSERT_TRUE(r.ok) << kNames[direction] << ": " << r.message;
    Print(direction, r);
    ExpectSteady(r);
    EXPECT_NEAR(r.d2 - r.e2, 0.05, 0.005);
    if (direction == kBothTopToBottom) EXPECT_NEAR(r.d1 - r.e1, 0.05, 0.005);
    CaseReport report(kPaper, std::string(kNames[direction]) + "_LinePressureDrop");
    report.CheckAbs("CO2 in the tail gas vs experiment", r.tail, Reference(kPaper, kNames[direction], "CO2_tail_exp"),
                    direction == kE2TopToBottom ? 4.3 : 6.2);
    report.CheckAbs("CO2 in the tail gas vs paper model with the pressure drop", r.tail, Reference(kPaper, kNames[direction], "CO2_tail_model_dP"),
                    direction == kE2TopToBottom ? 4.0 : 5.8);
  }
}

// Development and attribution probe: GANESAN_OPT for the options, GANESAN_CASES
// for the configurations ("0 1 2", the default).
TEST_F(Ganesan2026Test, DISABLED_Attribution) {
  const Options o = OptionsFromEnvironment();
  const char* env = std::getenv("GANESAN_CASES");
  std::stringstream ss(env ? env : "0 1 2");
  int i = 0;
  while (ss >> i) Print(static_cast<Direction>(i), RunCycle(static_cast<Direction>(i), o));
}

}  // namespace adsim
