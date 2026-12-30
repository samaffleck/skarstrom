/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Ferreira, Bárcia, Whitley & Mendes (2015), "Single-Stage Vacuum Pressure Swing
// Adsorption for Producing High-Purity Oxygen from Air", Ind. Eng. Chem. Res.
// 54, 9591-9604, doi:10.1021/acs.iecr.5b02151, from the open-access source of
// the same work: D. Ferreira, PhD thesis, Universidade do Porto (2016),
// Chapters III and IV. See README.md in this folder for the provenance of every
// value, the model-form audit and the attribution runs.
//
// 1. Breakthrough of N2, O2, Ar and air on AgLiLSX (Section 3.3.2).
// 2. A measured two-bed VPSA that makes 99 % oxygen from air (Section 4.3.1).
//    The cycle (Table 4.3) on one bed, each half cycle t_E + t_B + t_PR + t_AD:
//
//      E    4 s          top valve, connected to E (up) of the other bed
//      VA   t_B + t_PR   vacuum pump at the bottom
//      VP   t_AD         vacuum pump at the bottom, product purge at the top
//      E    4 s          top valve, connected to E (down)
//      B    t_B          backfill at the top from the storage column
//      PR   t_PR         feed at the bottom, top closed
//      AD   t_AD         feed at the bottom, oxygen at the top

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"

#include "../../fixtures/atomic_write.h"
#include "../../fixtures/validation_metrics.h"

namespace adsim {
namespace {

const std::string N2 = "Nitrogen", O2 = "Oxygen", AR = "Argon", HE = "Helium";
constexpr const char* kPaper = "ferreira_2015";
constexpr double kMolPerLN = 1.0 / (22.414 * 60.0);  // 1 LSTP/min in mol/s

// Table 3.3 / Table 4.1 (b in 1/bar, dH in kJ/mol) and Table 3.6 (k in 1/s).
struct Gas {
  std::string name;
  double q1, b1, h1, q2, b2, h2, k, cp;
  double molar_mass, d_m;  // [kg/mol]; D_m at 1 bar and 25 degC [m2/s], Chapman-Enskog (N2-O2, O2-N2, Ar-O2)
};
const Gas kGases[] = {{N2, 0.729, 0.020e-3, 31.1, 2.66, 0.051e-3, 17.6, 0.13, 29.12, 0.0280135, 2.07e-5},
                      {O2, 3.79, 0.151e-3, 14.0, 0.0, 0.0, 0.0, 0.24, 29.38, 0.0319988, 2.07e-5},
                      {AR, 3.29, 0.134e-3, 15.0, 0.0, 0.0, 0.0, 0.23, 20.786, 0.039948, 1.97e-5}};

struct Options {
  int cells = 40;            // the paper: 40 nodes
  int max_cycles = 2000;
  int kinetics = 1;          // 0: the breakthrough constants of Table 3.6; 1: Eq. 4.5 (macropore);
                             // 2: the same with the capacity factor rho_p q/c
  double k_scale = 1.0;
  double tortuosity = 3.0;
  double q_scale = 1.0;
  double eps_p = 0.605;      // particle porosity of the gas hold-up
  double cv_eq = 0.05;       // equalisation valve [mol/(s bar)]
  double cv_vac = 0.025;     // vacuum line and pump [mol/(s bar)]
  double cv_feed = 0.047;    // feed valve in pressurisation [mol/(s bar)]
  double p_pump = 0.14;      // ultimate pressure of the pump [bar]
  double n_bf = 9.2e-3;      // backfill flow [mol/s]
  double h_ext = 10.0;       // wall to ambient [W/(m2 K)]
  double h_in = 0.0;         // gas to wall [W/(m2 K)]; 0: Li-Finlayson
  double wall_cp = 500.0;    // [J/(kg K)]; the paper's wall has no heat capacity (Eq. 4.14)
  double temperature = 298.15;
  int isothermal = 0;
  int competition = 1;       // 1: extended DSL (Chapter IV); 2: IAST (Chapter III)
  int history = 0;           // 1: print the pressure history
  int acceleration = 2;      // 0: none; 1: Aitken; 2: Anderson; 3: Newton-Krylov
};

// Attribution runs from the environment: FERREIRA_OPT="cells=80 kinetics=0".
Options OptionsFromEnvironment() {
  Options o;
  const char* env = std::getenv("FERREIRA_OPT");
  if (!env) return o;
  const std::map<std::string, double*> reals = {
      {"k_scale", &o.k_scale}, {"tortuosity", &o.tortuosity}, {"q_scale", &o.q_scale}, {"eps_p", &o.eps_p}, {"cv_eq", &o.cv_eq},
      {"cv_vac", &o.cv_vac},   {"cv_feed", &o.cv_feed},       {"p_pump", &o.p_pump},   {"n_bf", &o.n_bf},
      {"h_ext", &o.h_ext},     {"h_in", &o.h_in},             {"wall_cp", &o.wall_cp},     {"temperature", &o.temperature}};
  const std::map<std::string, int*> ints = {{"cells", &o.cells},           {"cycles", &o.max_cycles},
                                            {"kinetics", &o.kinetics},     {"isothermal", &o.isothermal},
                                            {"competition", &o.competition}, {"history", &o.history},
                                            {"acceleration", &o.acceleration}};
  std::stringstream ss(env);
  std::string token;
  while (ss >> token) {
    const size_t eq = token.find('=');
    const std::string key = token.substr(0, eq);
    const double v = std::atof(token.substr(eq + 1).c_str());
    if (reals.count(key)) *reals.at(key) = v;
    else if (ints.count(key)) *ints.at(key) = static_cast<int>(v);
    else ADD_FAILURE() << "unknown FERREIRA_OPT key " << key;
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
  double length, diameter, wall;  // [m]
};

// Eq. 4.5 and 4.6 as the lumped coefficient k(T, P) of each cell [1/s]:
//   k = 60 eps_p / (tau d_p^2) / (1/D_K + 1/D_m),  D_K = (2/3) r_pore sqrt(8 R T / (pi M)),
//   D_m = D_m(1 bar, 25 degC) (T / 298.15)^1.75 (1e5 / P).
// It has no capacity factor, which every macropore term of the engine has. D_K
// is 5 % of D_m at 1 bar: the binary D_m in place of the mixture's changes k by
// less than 0.1 %.
std::string MacroporeRate(const Gas& g, const Options& o) {
  const double geometry = 60.0 * 0.605 * o.k_scale / (o.tortuosity * 0.00102 * 0.00102);
  const double knudsen = (2.0 / 3.0) * 3.6e-9 * std::sqrt(8.0 * 8.314462618 / (3.14159265358979 * g.molar_mass));
  char buf[160];
  std::snprintf(buf, sizeof(buf), "%.6g/(1/(%.6g*sqrt(T)) + (P/1e5)/(%.3g*(T/298.15)^1.75))", geometry, knudsen, g.d_m);
  return buf;
}

// AgLiLSX, the column and the transport models that both decks share.
void BuildBed(Simulation& sim, const Column& c, bool helium, const Options& o, Values& v) {
  UserData& d = sim.Data();
  std::vector<std::string> names;
  for (const auto& g : kGases) names.push_back(g.name);
  for (const auto& n : names) build::AddComponent(d, n);
  if (helium) build::AddComponent(d, HE);
  const AdsorbentID ads = build::AddAdsorbent(d, "AgLiLSX (Air Products)");
  build::SetIsotherm(d, ads, o.competition == 1 ? "extended_dual_site_langmuir_p" : "dual_site_langmuir_p", names);
  if (o.competition == 2) build::SetMixingRule(d, ads, "iast");
  for (const auto& n : names) build::SetRateModel(d, ads, n, "ldf", o.kinetics == 2 ? "macropore_knudsen" : "constant");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  const size_t layer = build::AddLayer(d, "AgLiLSX");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetMomentum(d, layer, "ergun");
  build::SetDispersion(d, layer, "edwards_richardson");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, o.h_in > 0.0 ? "constant" : "li_finlayson");
  build::SetExternalHeatTransfer(d, layer, "constant");
  v.insert(v.end(), {{"fluid.gas_heat_capacity_mode", "1"},
                     {"adsorbent[1].solid_density", "1218"},
                     {"adsorbent[1].particle_void_fraction", Num(o.eps_p)},
                     {"adsorbent[1].heat_capacity", "1172"},
                     {"bed.diameter", Num(c.diameter)},
                     {"wall.density", "8000"},
                     {"wall.heat_capacity", Num(o.wall_cp)},
                     {"wall.thermal_conductivity", "16"},
                     {"wall.thickness", Num(c.wall)},
                     {"layer[1].length", Num(c.length)},
                     {"layer[1].cells", std::to_string(o.cells)},
                     {"layer[1].bed_void_fraction", "0.36"},
                     {"layer[1].particle_diameter", "0.00102"},
                     {"layer[1].heat_dispersion_coefficient", "0.3"},
                     {"layer[1].external_htc", Num(o.h_ext)}});
  if (o.h_in > 0.0) v.emplace_back("layer[1].internal_htc", Num(o.h_in));
  for (const auto& g : kGases) {
    const std::string iso = "adsorbent[1].isotherm[" + g.name + "].";
    const std::string kin = "adsorbent[1].kinetics[" + g.name + "].";
    v.insert(v.end(), {{iso + "m1", Num(g.q1 * o.q_scale)},
                       {iso + "b1", Num(g.b1 * 1e-5)},
                       {iso + "q1", Num(g.h1 * 1e3)},
                       {iso + "m2", Num(g.q2 * o.q_scale)},
                       {iso + "b2", Num(g.b2 * 1e-5)},
                       {iso + "q2", Num(g.h2 * 1e3)},
                       {"fluid.gas_heat_capacity[" + g.name + "]", Num(g.cp)}});
    // The heat of adsorption: the loading-weighted mean of the two sites of N2
    // at 1 bar and 25 degC, 0.62 and 0.15 mol/kg.
    v.emplace_back("adsorbent[1].heat_of_adsorption[" + g.name + "]", Num((g.name == N2 ? 28.5 : g.h1) * 1e3));
    if (o.kinetics == 1) {
      v.emplace_back(kin + "k", MacroporeRate(g, o));
    } else if (o.kinetics == 2) {
      v.insert(v.end(), {{kin + "capacity_factor_mode", "secant"},
                         {kin + "tortuosity", Num(o.tortuosity / o.k_scale)},
                         {kin + "macropore_void_fraction", "0.605"},
                         {kin + "pore_radius", "3.6e-9"}});
    } else {
      v.emplace_back(kin + "k", Num(g.k * o.k_scale));
    }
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
  Composition feed;
  std::string initial;     // the gas that fills the bed
  double t_end;            // [s]
};

bool RunBreakthrough(Simulation& sim, const Breakthrough& b, Options o) {
  o.kinetics = 0;
  UserData& d = sim.Data();
  d.info.title = "Ferreira 2015 - breakthrough " + b.name;
  Values v;
  BuildBed(sim, {0.34, 0.032, 0.0015}, true, o, v);
  const size_t step = build::AddStep(d, "Breakthrough");
  build::SetFlowBoundary(d, step, "bottom", "inlet");
  build::AddStream(d, step, "bottom", "Feed", "molar_flow", "constant");
  build::SetPressureBoundary(d, step, "top", "outlet", "constant");
  sim.RefreshParameters();
  Composition feed = {{N2, 0.0}, {O2, 0.0}, {AR, 0.0}, {HE, 0.0}}, initial = feed;
  for (const auto& [n, y] : b.feed) feed[n] = y;
  initial[b.initial] = 1.0;
  const std::string T = Num(o.temperature), P = "1.4e5";
  v.insert(v.end(), {{"bed.ambient_temperature", T},
                     {"initial.pressure", P},
                     {"initial.temperature", T},
                     {"initial.wall_temperature", T},
                     {"step[Breakthrough].time", Num(b.t_end)},
                     {"step[Breakthrough].bottom[Feed].molar_flow", Num(0.5 * kMolPerLN)},
                     {"step[Breakthrough].bottom[Feed].temperature", T},
                     {"step[Breakthrough].top.pressure", P},
                     {"css.method", "0"},
                     {"settings.max_log_points_per_step", "1000"}});
  SetComposition(v, "initial.", initial);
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

validation::Series Outlet(const Simulation& sim, const std::string& component) {
  const TimeSeries ts = sim.Series("mole_fraction", component, SeriesLocation::Top);
  validation::Series s;
  for (size_t i = 0; i < ts.time.size(); ++i) s.t.push_back(ts.time[i]), s.y.push_back(ts.values[i]);
  return validation::MakeStrictlyIncreasing(s);
}

// ------------------------------------------------------------------------ VPSA
struct VpsaRun {
  int number;
  double t_pr, t_ad, t_b;  // [s]
  double f_pg;             // purge flow [LSTP/min]
  double p_high;           // [bar]
  double purity, recovery;           // measured [%]
  double purity_sim, recovery_sim;   // the authors' Aspen simulation [%]
};

struct Outcome {
  bool ok = false;
  std::string message;
  int cycles = 0;
  bool css = false;
  double purity = NAN, recovery = NAN, argon = NAN, nitrogen = NAN;  // [%]
  double feed = NAN;                                                 // mean over the cycle [LSTP/min]
  std::map<std::string, double> p_end;                               // [bar]
  double wall_s = 0.0;
  double t_min = NAN, t_max = NAN;
};

const char* kSteps[] = {"Equalisation down", "Evacuation", "Vacuum purge", "Equalisation up",
                        "Backfill",          "Pressurisation", "Adsorption"};

void BuildVpsa(Simulation& sim, const VpsaRun& run, const Options& o) {
  UserData& d = sim.Data();
  d.info.title = "Ferreira 2015 - O2 VPSA, run " + std::to_string(run.number);
  d.info.description =
      "Two-bed vacuum pressure swing adsorption on AgLiLSX that makes 99 % oxygen from dry air in one stage: "
      "Ferreira et al., Ind. Eng. Chem. Res. 54 (2015) 9591-9604, doi:10.1021/acs.iecr.5b02151; values from "
      "D. Ferreira, PhD thesis, Universidade do Porto (2016), Chapters III and IV.";
  Values v;
  BuildBed(sim, {0.404, 0.042, 0.002}, false, o, v);

  const size_t ed = build::AddStep(d, kSteps[0]);
  build::SetFlowBoundary(d, ed, "top", "outlet");
  const size_t ed_out = build::AddValveStream(d, ed, "top", "To bed", "constant");
  const size_t va = build::AddStep(d, kSteps[1]);
  build::SetFlowBoundary(d, va, "bottom", "outlet");
  build::AddValveStream(d, va, "bottom", "Vacuum", "constant");
  const size_t vp = build::AddStep(d, kSteps[2]);
  build::SetFlowBoundary(d, vp, "bottom", "outlet");
  build::AddValveStream(d, vp, "bottom", "Vacuum", "constant");
  build::SetFlowBoundary(d, vp, "top", "inlet");
  const size_t purge = build::AddStream(d, vp, "top", "Purge", "molar_flow", "constant");
  const size_t eu = build::AddStep(d, kSteps[3]);
  build::SetFlowBoundary(d, eu, "top", "inlet");
  const size_t eu_in = build::AddValveStream(d, eu, "top", "From bed", "constant");
  const size_t bf = build::AddStep(d, kSteps[4]);
  build::SetFlowBoundary(d, bf, "top", "inlet");
  const size_t backfill = build::AddStream(d, bf, "top", "Backfill", "molar_flow", "constant");
  const size_t pr = build::AddStep(d, kSteps[5]);
  build::SetFlowBoundary(d, pr, "bottom", "inlet");
  const size_t feed_pr = build::AddValveStream(d, pr, "bottom", "Feed", "constant");
  const size_t ad = build::AddStep(d, kSteps[6]);
  const size_t feed_ad = build::SetPressureBoundary(d, ad, "bottom", "inlet", "linear");
  build::SetFlowBoundary(d, ad, "top", "outlet");
  const size_t product = build::AddStream(d, ad, "top", "Product", "molar_flow", "constant");
  const size_t purge_draw = build::AddStream(d, ad, "top", "Purge draw", "molar_flow", "constant");
  const size_t backfill_draw = build::AddStream(d, ad, "top", "Backfill draw", "molar_flow", "constant");
  build::Connect(d, ed_out, eu_in);
  build::SetBufferTank(d, purge, purge_draw);
  build::SetBufferTank(d, backfill, backfill_draw);
  for (const auto& g : kGases)
    build::SetKPI(d, g.name, {feed_pr, feed_ad}, {product}, {});
  sim.RefreshParameters();

  const double t_e = 4.0, t_half = t_e + run.t_b + run.t_pr + run.t_ad;
  const std::string T = Num(o.temperature), Ph = Num(run.p_high * 1e5), Pmid = Num(0.53 * run.p_high * 1e5);
  const std::string Pvac = Num(std::max(o.p_pump, 0.01) * 1e5);
  const double n_purge = run.f_pg * kMolPerLN;
  const Composition air = {{N2, 0.78}, {O2, 0.21}, {AR, 0.01}}, oxygen = {{N2, 0.0}, {O2, 0.99}, {AR, 0.01}};
  const auto S = [](int i) { return "step[" + std::string(kSteps[i]) + "]."; };
  v.insert(v.end(), {{"bed.ambient_temperature", T},
                     {"initial.pressure", Ph},
                     {"initial.temperature", T},
                     {"initial.wall_temperature", T},
                     {S(0) + "time", Num(t_e)},
                     {S(0) + "top[To bed].pressure", Pmid},
                     {S(0) + "top[To bed].valve.cv", Num(o.cv_eq)},
                     {S(1) + "time", Num(run.t_b + run.t_pr)},
                     {S(1) + "bottom[Vacuum].pressure", Pvac},
                     {S(1) + "bottom[Vacuum].valve.cv", Num(o.cv_vac)},
                     {S(2) + "time", Num(run.t_ad)},
                     {S(2) + "bottom[Vacuum].pressure", Pvac},
                     {S(2) + "bottom[Vacuum].valve.cv", Num(o.cv_vac)},
                     {S(2) + "top[Purge].molar_flow", Num(n_purge)},
                     {S(3) + "time", Num(t_e)},
                     {S(3) + "top[From bed].pressure", Pmid},
                     {S(3) + "top[From bed].valve.cv", Num(o.cv_eq)},
                     {S(4) + "time", Num(run.t_b)},
                     {S(4) + "top[Backfill].molar_flow", Num(o.n_bf)},
                     {S(5) + "time", Num(run.t_pr)},
                     {S(5) + "bottom[Feed].pressure", Ph},
                     {S(5) + "bottom[Feed].valve.cv", Num(o.cv_feed)},
                     {S(5) + "bottom[Feed].temperature", T},
                     {S(6) + "time", Num(run.t_ad)},
                     {S(6) + "bottom.pressure_linear_end", Ph},
                     {S(6) + "bottom.temperature", T},
                     {S(6) + "top[Product].molar_flow", Num(0.1 * kMolPerLN * t_half / run.t_ad)},
                     {S(6) + "top[Purge draw].molar_flow", Num(n_purge)},
                     {S(6) + "top[Backfill draw].molar_flow", Num(o.n_bf * run.t_b / run.t_ad)},
                     {"css.method", "4"},
                     {"settings.acceleration_method", std::to_string(o.acceleration)},
                     {"settings.max_cycles_to_keep", "1"}});
  SetComposition(v, "initial.", oxygen);
  SetComposition(v, S(5) + "bottom[Feed].", air);
  SetComposition(v, S(6) + "bottom.", air);
  for (const std::string& at : {S(2) + "top[Purge].", S(3) + "top[From bed].", S(4) + "top[Backfill]."}) {
    v.emplace_back(at + "temperature", T);
    SetComposition(v, at, oxygen);
  }
  if (o.isothermal) v.emplace_back("energy_balance.energy_balance_mode", "1");
  Set(sim, v);
  d.cycle.number_of_cycles_ = o.max_cycles;
}

Outcome RunVpsa(Simulation& sim, const VpsaRun& run, const Options& o) {
  BuildVpsa(sim, run, o);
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
    if (k.component == O2) out.purity = 100.0 * k.purity, out.recovery = 100.0 * k.recovery;
    if (k.component == AR) out.argon = 100.0 * k.purity;
    if (k.component == N2) out.nitrogen = 100.0 * k.purity;
  }
  // The product is 0.10 LSTP/min; the recovery and the purity then fix the feed.
  out.feed = 0.1 * out.purity / (0.21 * out.recovery);
  for (const auto& e : sim.StepEndPressures(-1)) out.p_end[e.step_name] = e.top / 1e5;
  return out;
}

// Table 4.5 (runs 1-30) and Table 4.7 (runs 31-34).
const VpsaRun kRuns[] = {
    {1, 4, 6, 0.5, 0.4, 1.6, 99.10, 5.87, 99.03, 6.01},     {2, 7, 9, 1, 0.1, 1.5, 99.01, 7.72, 99.01, 7.67},
    {3, 4, 12, 0.5, 0.1, 1.6, 98.98, 7.33, 98.88, 7.31},    {4, 10, 12, 0.5, 0.4, 1.6, 98.88, 8.58, 98.90, 8.59},
    {5, 7, 9, 1, 0.25, 1.5, 99.03, 7.76, 99.04, 7.71},      {6, 10, 12, 1.5, 0.4, 1.4, 98.90, 9.49, 98.92, 9.69},
    {7, 4, 12, 1.5, 0.4, 1.6, 98.98, 7.36, 98.96, 7.31},    {8, 10, 12, 1.5, 0.1, 1.6, 98.90, 9.06, 98.89, 9.15},
    {9, 10, 9, 1, 0.25, 1.5, 98.95, 8.46, 99.02, 8.43},     {10, 10, 6, 0.5, 0.1, 1.6, 99.02, 7.42, 99.04, 7.32},
    {11, 7, 9, 0.5, 0.25, 1.5, 98.99, 7.57, 99.01, 7.55},   {12, 7, 9, 1, 0.25, 1.4, 99.00, 8.04, 99.05, 8.00},
    {13, 4, 12, 0.5, 0.4, 1.4, 98.95, 7.79, 98.95, 7.84},   {14, 10, 6, 1.5, 0.4, 1.6, 99.02, 7.63, 99.05, 7.66},
    {15, 10, 6, 0.5, 0.4, 1.4, 99.01, 7.95, 99.07, 8.12},   {16, 7, 9, 1, 0.25, 1.5, 99.03, 7.68, 99.04, 7.71},
    {17, 4, 9, 1, 0.25, 1.5, 99.04, 7.01, 99.07, 6.97},     {18, 7, 9, 1, 0.25, 1.5, 99.02, 7.70, 99.04, 7.71},
    {19, 7, 9, 1.5, 0.25, 1.5, 99.02, 7.80, 99.06, 7.72},   {20, 7, 9, 1, 0.4, 1.5, 99.02, 7.59, 99.03, 7.62},
    {21, 7, 12, 1, 0.25, 1.5, 98.98, 8.39, 98.95, 8.40},    {22, 4, 12, 1.5, 0.1, 1.4, 98.98, 8.26, 99.00, 8.20},
    {23, 4, 6, 1.5, 0.1, 1.6, 99.11, 6.15, 99.10, 6.15},    {24, 7, 9, 1, 0.25, 1.5, 99.03, 7.69, 99.04, 7.71},
    {25, 10, 12, 0.5, 0.1, 1.4, 98.83, 9.63, 98.86, 9.51},  {26, 7, 9, 1, 0.25, 1.6, 99.03, 7.44, 99.03, 7.37},
    {27, 4, 6, 0.5, 0.1, 1.4, 99.02, 6.53, 99.01, 6.56},    {28, 7, 6, 1, 0.25, 1.5, 99.07, 6.98, 99.07, 6.95},
    {29, 10, 6, 1.5, 0.1, 1.4, 99.02, 8.35, 99.04, 8.40},   {30, 4, 6, 1.5, 0.4, 1.4, 99.10, 6.61, 99.14, 6.64},
    {31, 5, 6, 1.2, 0.1, 1.6, 99.12, 6.35, 99.07, 6.25},    {32, 5.5, 6, 1.5, 0.4, 1.4, 99.12, 6.49, 99.12, 7.03},
    {33, 9, 8.5, 1.5, 0.4, 1.4, 99.00, 8.34, 99.05, 8.57},  {34, 4, 6, 1.5, 0.3, 1.4, 99.09, 6.58, 99.15, 6.69}};

const VpsaRun& FindRun(int number) {
  for (const VpsaRun& r : kRuns)
    if (number == r.number) return r;
  throw std::runtime_error("no run " + std::to_string(number));
}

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
struct BreakthroughCase {
  const char* name;
  Breakthrough run;
  std::map<std::string, double> bounds;  // relative error of the breakthrough time, per gas
};
class Ferreira2015Breakthrough : public ::testing::TestWithParam<BreakthroughCase> {};

struct VpsaCase {
  int run;
  double tol_purity_exp, tol_recovery_exp;      // [points]
  double tol_purity_model, tol_recovery_model;  // [points]
};
class Ferreira2015Vpsa : public ::testing::TestWithParam<VpsaCase> {};

// Fig. 4.4: the measured pressure of column 1 of run 31. The figure starts
// 19 s after the start of the equalisation of column 1, and it draws the
// half cycle of 16.2 s as 16 s.
validation::Series MeasuredPressure() {
  const auto figure = validation::LoadSeriesCsv("data/ferreira_2015/fig4_4/P_column1_measured.csv");
  validation::Series s;
  for (size_t i = 0; i < figure.t.size(); ++i) {
    if (figure.t[i] < 13.0 || figure.t[i] >= 45.0) continue;
    s.t.push_back((figure.t[i] - 13.0) * 16.2 / 16.0);
    s.y.push_back(figure.y[i]);
  }
  return s;
}

}  // namespace

TEST_P(Ferreira2015Breakthrough, PrintedTimes) {
  const BreakthroughCase& c = GetParam();
  Simulation sim;
  ASSERT_TRUE(RunBreakthrough(sim, c.run, OptionsFromEnvironment()));
  using namespace validation;
  const std::string name = std::string("Breakthrough_") + c.name;
  CaseReport report(kPaper, name);
  for (const auto& [gas, tol] : c.bounds)
    report.CheckRel(gas + " breakthrough time vs experiment", CrossingTime(Outlet(sim, gas), 0.5 * c.run.feed.at(gas)),
                    Reference(kPaper, name, gas + "_time"), tol, "engine: half of the feed mole fraction");
}

INSTANTIATE_TEST_SUITE_P(
    Ferreira2015Test, Ferreira2015Breakthrough,
    ::testing::Values(
        BreakthroughCase{"N2", {"N2", {{N2, 1.0}}, HE, 900.0}, {{N2, 0.055}}},
        BreakthroughCase{"O2", {"O2", {{O2, 1.0}}, HE, 400.0}, {{O2, 0.08}}},
        BreakthroughCase{"Ar", {"Ar", {{AR, 1.0}}, HE, 400.0}, {{AR, 0.065}}},
        BreakthroughCase{"air", {"air in He", {{N2, 0.78}, {O2, 0.21}, {AR, 0.01}}, HE, 900.0}, {{N2, 0.035}, {O2, 0.095}, {AR, 0.08}}},
        BreakthroughCase{"air_O2_bed", {"air in O2", {{N2, 0.78}, {O2, 0.21}, {AR, 0.01}}, O2, 900.0}, {{N2, 0.025}, {AR, 0.065}}}),
    [](const auto& info) { return std::string(info.param.name); });

TEST_P(Ferreira2015Vpsa, LabUnit) {
  const VpsaCase& c = GetParam();
  const VpsaRun& run = FindRun(c.run);
  Simulation sim;
  const Outcome r = RunVpsa(sim, run, OptionsFromEnvironment());
  ASSERT_TRUE(r.ok) << r.message;
  EXPECT_TRUE(r.css) << "no cyclic steady state in " << r.cycles << " cycles";
  using namespace validation;
  const std::string name = "Run" + std::to_string(c.run);
  CaseReport report(kPaper, name);
  report.CheckAbs("O2 purity vs experiment", r.purity, Reference(kPaper, name, "O2_purity"), c.tol_purity_exp);
  report.CheckAbs("O2 recovery vs experiment", r.recovery, Reference(kPaper, name, "O2_recovery"), c.tol_recovery_exp);
  report.CheckAbs("O2 purity vs paper model", r.purity, Reference(kPaper, name, "O2_purity_model"), c.tol_purity_model);
  report.CheckAbs("O2 recovery vs paper model", r.recovery, Reference(kPaper, name, "O2_recovery_model"), c.tol_recovery_model);
  if (c.run != 31) return;

  const TimeSeries top = sim.Series("pressure", {}, SeriesLocation::Top);
  Series simulated;
  for (size_t i = 0; i < top.time.size(); ++i) simulated.t.push_back(top.time[i]), simulated.y.push_back(top.values[i] / 1e5);
  simulated = MakeStrictlyIncreasing(simulated);
  const Series measured = MeasuredPressure();
  report.CheckCurve("column pressure over the cycle vs experiment", simulated, measured, 0.05, "bar", "Fig. 4.4 (digitised symbols)", 0.0,
                    "the valve and pump coefficients are set with this curve");
  report.AddPanel("Column pressure over the cycle at steady state, run 31 (Fig. 4.4)", "Time in the cycle [s]", "Pressure [bar]")
      .Simulated("column 1", simulated)
      .Measured("column 1", measured);
  // The reference run is the paper's example deck.
  if (!std::getenv("FERREIRA_OPT")) SaveExampleDeck(sim, "../examples/decks/Ferreira2015_O2_VPSA_run31.json");
}

// Run 31 sets the valve and pump coefficients; the others are predictions with
// the same coefficients. They span the factors of the experimental design. The
// README has the engine's results for all 34 runs.
INSTANTIATE_TEST_SUITE_P(Ferreira2015Test, Ferreira2015Vpsa,
                         ::testing::Values(VpsaCase{31, 0.05, 0.85, 0.10, 0.75}, VpsaCase{3, 0.13, 0.88, 0.06, 0.85},
                                           VpsaCase{10, 0.15, 0.94, 0.17, 0.84}, VpsaCase{24, 0.07, 0.88, 0.06, 0.90},
                                           VpsaCase{25, 0.08, 0.95, 0.04, 0.83}, VpsaCase{30, 0.13, 0.82, 0.09, 0.85}),
                         [](const auto& info) { return "Run" + std::to_string(info.param.run); });

class Ferreira2015Test : public ::testing::Test {};

// Development and attribution probe: prints every quantity of the cases
// selected with FERREIRA_CASES ("bt", run numbers, or "all").
TEST_F(Ferreira2015Test, DISABLED_Attribution) {
  const Options o = OptionsFromEnvironment();
  const char* env = std::getenv("FERREIRA_CASES");
  std::stringstream ss(env ? env : "31");
  std::string c;
  while (ss >> c) {
    if (c == "bt") {
      const Breakthrough all[] = {{"N2", {{N2, 1.0}}, HE, 900.0},
                                  {"O2", {{O2, 1.0}}, HE, 400.0},
                                  {"Ar", {{AR, 1.0}}, HE, 400.0},
                                  {"air in He", {{N2, 0.78}, {O2, 0.21}, {AR, 0.01}}, HE, 900.0},
                                  {"air in O2", {{N2, 0.78}, {O2, 0.21}, {AR, 0.01}}, O2, 900.0}};
      for (const auto& b : all) {
        Simulation sim;
        if (!RunBreakthrough(sim, b, o)) continue;
        for (const auto& [n, y] : b.feed) {
          const auto s = Outlet(sim, n);
          std::printf("[Ferreira] bt %-9s %-8s", b.name.c_str(), n.c_str());
          for (double f : {0.05, 0.5, 0.95}) std::printf("  t(%.2f) %.1f", f, validation::CrossingTime(s, f * y));
          std::printf("  max %.4f\n", *std::max_element(s.y.begin(), s.y.end()));
        }
      }
      continue;
    }
    for (const VpsaRun& run : kRuns) {
      if (c != "all" && std::atoi(c.c_str()) != run.number) continue;
      Simulation sim;
      const Outcome r = RunVpsa(sim, run, o);
      std::printf("[Ferreira] run %2d PR%g AD%g B%g PG%.2f PH%.1f: Pur %.2f (%.2f, %.2f)  Rec %.2f (%.2f, %.2f)  Ar %.3f N2 %.4f  feed %.2f  P",
                  run.number, run.t_pr, run.t_ad, run.t_b, run.f_pg, run.p_high, r.purity, run.purity, run.purity_sim,
                  r.recovery, run.recovery, run.recovery_sim, r.argon, r.nitrogen, r.feed);
      for (const char* s : kSteps) std::printf(" %.3f", r.p_end.count(s) ? r.p_end.at(s) : NAN);
      std::printf("  cycles %d css %d %.0f s %s\n", r.cycles, r.css, r.wall_s, r.message.c_str());
      if (o.history && r.ok) {
        const TimeSeries ts = sim.Series("pressure", {}, SeriesLocation::Top);
        for (size_t i = 0; i < ts.time.size(); ++i) std::printf("[Ferreira] hist %.3f %.4f\n", ts.time[i], ts.values[i] / 1e5);
      }
      std::fflush(stdout);
    }
  }
}

}  // namespace adsim
