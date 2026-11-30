/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Reactions with adsorbed species in the balances (objects/reaction.h,
// UpdateReactions in equations/adsorbent_equations.h): the loading balance
// dq/dt = J + R, the gas source over both phases, and the heat of adsorption
// on J only.
//
//  (a) a reaction-only loading (Inert isotherm) is an unknown; with uptake
//      k_a C theta_free and desorption k_d theta at a held gas concentration,
//      theta(t) = theta_eq (1 - exp(-(k_a C + k_d) t / q_ref));
//  (b) equivalence (no double counting of heat): LDF on a linear isotherm
//      with a heat of adsorption against the same solid with an Inert
//      isotherm and the reaction C -> C* at rate k (K p - q) with
//      dH_r = -dH: every state, the temperature included, agrees;
//  (c) an adsorbed reaction of zero rate on a non-Inert pair changes no
//      residual: bit for bit with the Jacobian's reaction increment off (that
//      increment applies to every column a reaction involves, whatever its
//      rate, so with it on the loading column's increment can differ);
//  (d) closure per component and per element over a capture-methanation
//      step pair: in + G = d(gas holdup) + d(sum rho_b q V);
//  (e) a mixed layer: a reaction on solid A changes q_A only, and its extent
//      scales with A's mass fraction;
//  (f) the mass-balance CSS methods converge on a capture-methanation cycle.
//
// Fast tier: 10-30 cells, short steps.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/fluid.h"
#include "adsim/objects/reaction.h"
#include "adsim/simulation.h"
#include "adsim/solver/jacobian.h"
#include "adsim/solver/kpis.h"

namespace adsim {
namespace {

const std::string N2 = "Nitrogen", CO2 = "CarbonDioxide", H2 = "Hydrogen", CH4 = "Methane", H2O = "Water";
const std::string CO2s = "CarbonDioxide*";
constexpr double kR = 8.31446261815324;

std::string Num(double v) {
  char buf[40];
  std::snprintf(buf, sizeof(buf), "%.17g", v);
  return buf;
}

struct Rxn {
  std::string name;
  std::map<std::string, double> nu;
  std::string expression;   // the expression kind when set, else `kind`
  double k = 0.0;           // pre-exponential factor of the other kinds
  double heat = 0.0;        // [J/mol]
  std::string kind = "power_law";
  std::map<std::string, std::string> values{};  // more fields: leaf after "reaction[R]." -> text
};

struct Options {
  std::vector<std::string> components{N2, CO2};
  std::map<std::string, double> y_feed{{N2, 0.9}, {CO2, 0.1}};
  std::map<std::string, double> y_initial{{N2, 1.0}};
  std::vector<Rxn> reactions;
  std::map<std::string, double> capacity;  // reference capacities
  std::string co2_isotherm = "inert";      // of CO2 on the catalyst
  double henry_k = 0.0, henry_Q = 0.0;     // its parameters
  double ldf_k = 0.5;
  double heat_of_adsorption = 0.0;         // of CO2 on the catalyst [J/mol]
  double velocity = 0.1;
  double length = 0.1;
  int cells = 20;
  double step_time = 10.0;
  bool isothermal = true;
  double temperature = 400.0;
  double solid_density = 1000.0;
  double eb = 0.4;
  // A second solid in the layer (mass fraction 1 - catalyst_fraction).
  double catalyst_fraction = 1.0;
};

struct Bed {
  Simulation sim;
  AdsorbentID cat = 0, other = 0;
  size_t layer = 0, feed = 0, feed_in = 0, outlet = 0;
  std::vector<ReactionID> rxn;
  Options o;
};

void Build(Bed& b, const Options& o) {
  b.o = o;
  UserData& d = b.sim.Data();
  for (const auto& c : o.components) build::AddComponent(d, c);
  b.cat = build::AddAdsorbent(d, "Catalyst");
  if (o.co2_isotherm != "inert") build::SetIsotherm(d, b.cat, o.co2_isotherm, {CO2});
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  build::SetThermalEquilibrium(d, "lte");
  b.layer = build::AddLayer(d, "Bed");
  if (o.catalyst_fraction < 1.0) {
    b.other = build::AddAdsorbent(d, "Other");
    build::SetLayerComposition(d, b.layer, {{b.cat, o.catalyst_fraction}, {b.other, 1.0 - o.catalyst_fraction}});
  } else {
    build::SetLayerComposition(d, b.layer, {{b.cat, 1.0}});
  }
  build::SetMomentum(d, b.layer, "kozeny_carman");
  build::SetDispersion(d, b.layer, "constant");
  build::SetHeatDispersion(d, b.layer, "constant");
  build::SetInternalHeatTransfer(d, b.layer, "constant");
  build::SetExternalHeatTransfer(d, b.layer, "constant");
  b.feed = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, b.feed, "bottom", "inlet");
  b.feed_in = build::AddStream(d, b.feed, "bottom", "Feed inlet", "velocity", "constant");
  b.outlet = build::SetPressureBoundary(d, b.feed, "top", "outlet", "constant");
  for (const auto& r : o.reactions)
    b.rxn.push_back(build::AddReaction(d, b.cat, r.name, r.nu, r.expression.empty() ? r.kind : "expression"));
  b.sim.RefreshParameters();

  std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.05"},
      {"adsorbent[Catalyst].solid_density", Num(o.solid_density)},
      {"adsorbent[Catalyst].heat_capacity", "900"},
      {"adsorbent[Catalyst].particle_void_fraction", "0.4"},
      {"adsorbent[Catalyst].heat_of_adsorption[CarbonDioxide]", Num(o.heat_of_adsorption)},
      {"layer[Bed].length", Num(o.length)},
      {"layer[Bed].cells", Num(o.cells)},
      {"layer[Bed].bed_void_fraction", Num(o.eb)},
      {"layer[Bed].particle_diameter", "0.005"},
      {"initial.pressure", "1e5"},
      {"initial.temperature", Num(o.temperature)},
      {"step[Feed].time", Num(o.step_time)},
      {"step[Feed].bottom[Feed inlet].velocity", Num(o.velocity)},
      {"step[Feed].bottom[Feed inlet].temperature", Num(o.temperature)},
      {"step[Feed].top.pressure", "1e5"},
  };
  if (b.other) {
    values.push_back({"adsorbent[Other].solid_density", Num(o.solid_density)});
    values.push_back({"adsorbent[Other].heat_capacity", "900"});
  }
  if (o.co2_isotherm == "henry") {
    values.push_back({"adsorbent[Catalyst].isotherm[CarbonDioxide].k", Num(o.henry_k)});
    values.push_back({"adsorbent[Catalyst].isotherm[CarbonDioxide].Q", Num(o.henry_Q)});
  }
  for (const auto& c : o.components) {
    auto f = o.y_feed.find(c);
    values.push_back({"step[Feed].bottom[Feed inlet].y[" + c + "]", Num(f == o.y_feed.end() ? 0.0 : f->second)});
    auto i = o.y_initial.find(c);
    values.push_back({"initial.y[" + c + "]", Num(i == o.y_initial.end() ? 0.0 : i->second)});
  }
  for (const auto& r : o.reactions) {
    const std::string head = "adsorbent[Catalyst].reaction[" + r.name + "].";
    if (r.expression.empty()) values.push_back({head + "rate.pre_exp_factor", Num(r.k)});
    else values.push_back({head + "rate.expression", r.expression});
    values.push_back({head + "heat_of_reaction", Num(r.heat)});
    values.push_back({head + "heat_mode", "constant"});
    for (const auto& [leaf, text] : r.values) values.push_back({head + leaf, text});
  }
  for (const auto& [c, q] : o.capacity)
    values.push_back({"adsorbent[Catalyst].reference_capacity[" + c + "]", Num(q)});
  // A reaction-only loading has no rate-model entries (its rate model is ignored).
  if (b.sim.Parameters().Find("adsorbent[Catalyst].kinetics[CarbonDioxide].k"))
    values.push_back({"adsorbent[Catalyst].kinetics[CarbonDioxide].k", Num(o.ldf_k)});
  for (const auto& [path, text] : values) b.sim.SetParameterText(path, text);

  // Cpa = 0: the adsorbed phase holds no sensible heat.
  for (auto& [c, cpa] : d.fluid.adsorbed_heat_capacity_) cpa = 0.0;
  d.fluid.adsorbed_heat_capacity_mode_ = AdsorbedHeatCapacityMode::CONSTANT;
  d.settings.advection_scheme_ = AdvectionScheme::Upwind;
  d.settings.css.method_ = CSSMethod::NONE;
  d.cycle.number_of_cycles_ = 1;
  d.bed.equations_.energy_balance_mode_ =
      o.isothermal ? EnergyBalanceMode::ISOTHERMAL : EnergyBalanceMode::NON_ISOTHERMAL;
}

RunResult RunBed(Bed& b, int cycles = 1) {
  RunOptions options;
  options.cycles = cycles;
  options.on_message = [](LogLevel, const std::string&) {};
  return b.sim.Run(options);
}

std::vector<double> LastRow(const Simulation& sim, ComponentVariableType t, const std::string& c, int step = 0) {
  const auto e = sim.Log().GetComponentVariable(0, step, t, c);
  return e.values.empty() ? std::vector<double>{} : e.values.back();
}

// ---- (a) -----------------------------------------------------------------------

TEST(AdsorbedReactions, ReactionOnlyLoadingFollowsTheAnalyticUptake) {
  Options o;
  // The gas is fed at the composition the bed starts with; a small capacity
  // keeps the uptake's draw on the gas below 1e-3 of the CO2 flow.
  o.y_initial = o.y_feed;
  o.velocity = 0.5;
  o.length = 0.02;
  o.cells = 10;
  o.step_time = 30.0;
  const double T = o.temperature, C = 0.1 * 1e5 / (kR * T);  // [mol/m3]
  const double q_ref = 0.01;                                    // [mol/kg]
  const double kd = 5e-4, ka = 5e-4 / C;                        // k_a C = k_d [mol/(kg s)]
  o.capacity = {{CO2, q_ref}};
  o.reactions = {{"Sorption", {{CO2, -1}, {CO2s, 1}},
                  Num(ka) + " * c_CarbonDioxide * theta_free - " + Num(kd) + " * theta_CarbonDioxide"}};
  Bed b;
  Build(b, o);
  const RunResult run = RunBed(b);
  ASSERT_TRUE(run.Ok()) << run.message;
  UserData& d = b.sim.Data();
  // The loading is an unknown, with no transfer flux.
  EXPECT_FALSE(d.state.IsInertLoading(b.cat, CO2));
  EXPECT_TRUE(d.state.IsInertLoading(b.cat, N2));
  const auto* rl = d.state.FindReactionLoading(b.cat, CO2);
  ASSERT_NE(rl, nullptr);
  EXPECT_TRUE(rl->reaction_only);

  const auto q = b.sim.Log().GetComponentVariable(0, 0, ComponentVariableType::ADSORBED_CONCENTRATION, CO2);
  const auto Cl = b.sim.Log().GetComponentVariable(0, 0, ComponentVariableType::COMPONENT_MOLAR_CONCENTRATION, CO2);
  const auto R = b.sim.Log().GetReactionLoadingSource(0, 0, b.cat, CO2);
  ASSERT_FALSE(q.values.empty());
  ASSERT_EQ(R.values.size(), q.values.size());
  const size_t cell = static_cast<size_t>(o.cells) / 2;
  const double t0 = q.times.front();
  double worst = 0.0;
  for (size_t t = 0; t < q.times.size(); ++t) {
    const double c = Cl.values[t][cell];
    EXPECT_NEAR(c / C, 1.0, 2e-3);
    const double a = ka * c, theta_eq = a / (a + kd);
    const double theta = theta_eq * (1.0 - std::exp(-(a + kd) * (q.times[t] - t0) / q_ref));
    worst = std::max(worst, std::abs(q.values[t][cell] / q_ref - theta));
    // The logged loading source is the net rate.
    const double th = q.values[t][cell] / q_ref;
    EXPECT_NEAR(R.values[t][cell], ka * c * (1.0 - th) - kd * th, 1e-9);
  }
  EXPECT_LT(worst, 2e-3) << worst;
  // Near the end the coverage approaches theta_eq = 1/2.
  EXPECT_GT(q.values.back()[cell] / q_ref, 0.45);
}

// ---- (b) -----------------------------------------------------------------------

TEST(AdsorbedReactions, ReactionUptakeEqualsLdfIncludingTheHeat) {
  // Linear isotherm q* = K exp(Q / (R T)) p, LDF k, heat of adsorption dH.
  const double K = 2e-5, Q = 1.5e4, k = 0.2, dH = 3.5e4;
  Options o;
  o.isothermal = false;
  o.cells = 15;
  o.step_time = 8.0;
  o.velocity = 0.05;
  o.temperature = 320.0;
  Options a = o;
  a.co2_isotherm = "henry";
  a.henry_k = K;
  a.henry_Q = Q;
  a.ldf_k = k;
  a.heat_of_adsorption = dH;
  Options r = o;
  r.capacity = {{CO2, 1.0}};
  // The heat of adsorption on the named pair stays dH: it multiplies J = 0.
  r.heat_of_adsorption = dH;
  r.reactions = {{"Sorption", {{CO2, -1}, {CO2s, 1}},
                  Num(k) + " * (" + Num(K) + " * exp(" + Num(Q) + " / (R * T)) * p_CarbonDioxide - q_CarbonDioxide)",
                  0.0, -dH}};
  Bed ldf, rxn;
  Build(ldf, a);
  Build(rxn, r);
  for (Bed* b : {&ldf, &rxn}) {
    b->sim.SetParameterText("settings.reltol", "1e-8");
    const RunResult run = RunBed(*b);
    ASSERT_TRUE(run.Ok()) << run.message;
  }
  auto row = [](const Simulation& s, VariableType t) { return s.Log().GetVariable(0, 0, t).values.back(); };
  const auto Ta = row(ldf.sim, VariableType::TEMPERATURE), Tb = row(rxn.sim, VariableType::TEMPERATURE);
  double rise = 0.0;
  for (size_t i = 1; i + 1 < Ta.size(); ++i) {
    rise = std::max(rise, Ta[i] - o.temperature);
    EXPECT_NEAR(Ta[i], Tb[i], 1e-3) << i;
  }
  EXPECT_GT(rise, 0.5);  // the heat of adsorption shows
  const auto Pa = row(ldf.sim, VariableType::PRESSURE), Pb = row(rxn.sim, VariableType::PRESSURE);
  for (size_t i = 1; i + 1 < Pa.size(); ++i) EXPECT_NEAR(Pa[i], Pb[i], 1e-2) << i;
  for (const auto t : {ComponentVariableType::MOLE_FRACTION, ComponentVariableType::ADSORBED_CONCENTRATION}) {
    const auto xa = LastRow(ldf.sim, t, CO2), xb = LastRow(rxn.sim, t, CO2);
    double scale = 0.0;
    for (double v : xa) scale = std::max(scale, std::abs(v));
    ASSERT_GT(scale, 0.0);
    for (size_t i = 1; i + 1 < xa.size(); ++i) EXPECT_NEAR(xa[i], xb[i], 1e-4 * scale) << i;
  }
}

// ---- (c) -----------------------------------------------------------------------

TEST(AdsorbedReactions, ZeroRateAdsorbedReactionIsBitIdentical) {
  Options o;
  o.components = {N2, CO2, H2, "CarbonMonoxide", H2O};
  o.co2_isotherm = "henry";
  o.henry_k = 1e-5;
  o.cells = 15;
  o.step_time = 5.0;
  // A gas reaction of zero rate in both decks, so both have reactions.
  o.reactions = {{"Gas", {{CO2, -1}, {H2, -1}, {"CarbonMonoxide", 1}, {H2O, 1}}, "", 0.0}};
  Bed plain;
  Build(plain, o);
  o.reactions.push_back({"Surface", {{CO2, -1}, {CO2s, 1}}, "", 0.0});
  Bed with;
  Build(with, o);
  BandedJacobian::SetReactionIncrementForTesting(false);
  for (Bed* b : {&plain, &with}) {
    const RunResult run = RunBed(*b);
    EXPECT_TRUE(run.Ok()) << run.message;
  }
  BandedJacobian::SetReactionIncrementForTesting(true);
  EXPECT_EQ(with.sim.Data().state.reaction_loading_fields.size(), 1u);
  const auto& a = plain.sim.Log().GetLog(0, 0);
  const auto& b = with.sim.Log().GetLog(0, 0);
  ASSERT_EQ(a.step_data.times, b.step_data.times);
  for (auto t : {VariableType::PRESSURE, VariableType::VELOCITY})
    EXPECT_EQ(a.variables.at(t).values, b.variables.at(t).values);
  for (const auto& c : o.components)
    for (auto t : {ComponentVariableType::MOLE_FRACTION, ComponentVariableType::ADSORBED_CONCENTRATION})
      EXPECT_EQ(a.component_variables.at(c).at(t).values, b.component_variables.at(c).at(t).values) << c;
}

// ---- (d), (f) ------------------------------------------------------------------

// Capture (CO2 in N2 onto the DFM), then methanation (H2 through it):
// CO2 <-> CO2* at k_a (c_CO2 - theta_CO2 / K), CO2* + 4 H2 -> CH4 + 2 H2O at
// k_m theta_CO2 c_H2, on a solid with inert isotherms (the rate kinds read
// the coverage; the expression kind parses its formula per cell, too slow
// for a cycle in this tier).
void BuildDfmCycle(Bed& b, int cells = 15) {
  Options o;
  o.components = {N2, CO2, H2, CH4, H2O};
  o.y_feed = {{N2, 0.85}, {CO2, 0.15}};
  o.cells = cells;
  o.step_time = 10.0;
  o.velocity = 0.05;
  o.temperature = 550.0;
  o.capacity = {{CO2, 0.05}};
  o.reactions = {{"Uptake", {{CO2, -1}, {CO2s, 1}}, "", 1.5e-3, 0.0, "reversible_power_law",
                  {{"basis", "concentration"}, {"rate.equilibrium_pre_exp_factor", "0.15"}}},
                 {"Methanation", {{CO2s, -1}, {H2, -4}, {CH4, 1}, {H2O, 2}}, "", 9e-4, 0.0, "power_law",
                  {{"basis", "concentration"}, {"rate.order[Hydrogen]", "1"}}}};
  Build(b, o);
  UserData& d = b.sim.Data();
  const size_t meth = build::AddStep(d, "Methanation");
  build::SetFlowBoundary(d, meth, "bottom", "inlet");
  build::AddStream(d, meth, "bottom", "H2 inlet", "velocity", "constant");
  build::SetPressureBoundary(d, meth, "top", "outlet", "constant");
  b.sim.RefreshParameters();
  for (const auto& [path, text] : std::vector<std::pair<std::string, std::string>>{
           {"step[Methanation].time", "10"},
           {"step[Methanation].bottom[H2 inlet].velocity", "0.05"},
           {"step[Methanation].bottom[H2 inlet].temperature", "550"},
           {"step[Methanation].bottom[H2 inlet].y[Hydrogen]", "1"},
           {"step[Methanation].top.pressure", "1e5"}})
    b.sim.SetParameterText(path, text);
}

TEST(AdsorbedReactions, ComponentAndElementBalancesCloseOverCaptureAndMethanation) {
  Bed b;
  BuildDfmCycle(b);
  const RunResult run = RunBed(b);
  ASSERT_TRUE(run.Ok()) << run.message;
  const EquationLog& log = b.sim.Log();
  const auto& dom = log.GetDomain();
  auto holdup = [&](int step, const std::string& c, bool end) {
    const auto Ce = log.GetVariable(0, step, VariableType::MOLAR_CONCENTRATION);
    const auto ye = log.GetComponentVariable(0, step, ComponentVariableType::MOLE_FRACTION, c);
    const auto qe = log.GetComponentVariable(0, step, ComponentVariableType::ADSORBED_CONCENTRATION, c);
    const auto& C = end ? Ce.values.back() : Ce.values.front();
    const auto& y = end ? ye.values.back() : ye.values.front();
    const auto& q = end ? qe.values.back() : qe.values.front();
    double n = 0.0;
    for (size_t i = 1; i + 1 < C.size(); ++i)
      n += dom.volume[i] * (dom.et[i] * C[i] * y[i] + dom.bulk_density[i] * q[i]);
    return n;
  };
  for (int step = 0; step < 2; ++step) {
    SCOPED_TRACE(step);
    std::map<std::string, double> closure;
    double throughput = 0.0;
    for (const auto& c : b.sim.Data().fluid.components_) {
      const double in = GetTotalComponentMolesIn(log, 0, step, BoundaryLocation::BOTTOM, c) +
                        GetTotalComponentMolesIn(log, 0, step, BoundaryLocation::TOP, c);
      closure[c] = in + log.ReactionGeneration(0, step, c) - (holdup(step, c, true) - holdup(step, c, false));
      throughput += std::abs(GetTotalComponentMolesIn(log, 0, step, BoundaryLocation::BOTTOM, c));
    }
    // Each step does something: capture fills the surface, methanation makes CH4.
    if (step == 0) EXPECT_GT(holdup(0, CO2, true) - holdup(0, CO2, false), 1e-2 * throughput);
    else EXPECT_GT(log.ReactionGeneration(0, 1, CH4), 1e-3 * throughput);
    for (const auto& [c, e] : closure) EXPECT_NEAR(e, 0.0, 2e-3 * throughput) << c;
    for (const auto& element : {"C", "H", "O", "N"}) {
      double g = 0.0;
      for (const auto& c : b.sim.Data().fluid.components_) {
        const auto* f = Components::GetElementFormula(c);
        ASSERT_NE(f, nullptr);
        auto it = f->find(element);
        g += (it == f->end() ? 0.0 : it->second) * log.ReactionGeneration(0, step, c);
      }
      EXPECT_NEAR(g, 0.0, 1e-9 * throughput) << element;
    }
  }
}

TEST(AdsorbedReactions, MassBalanceCssMethodsConvergeOnADfmCycle) {
  for (CSSMethod method : {CSSMethod::MASS_BALANCE_TOTAL, CSSMethod::MASS_BALANCE_COMPONENT}) {
    SCOPED_TRACE(static_cast<int>(method));
    Bed b;
    BuildDfmCycle(b, 10);
    UserData& d = b.sim.Data();
    d.settings.css.method_ = method;
    d.settings.css.mass_balance_tolerance_ = 2e-3;
    const RunResult run = RunBed(b, 25);
    ASSERT_TRUE(run.Ok()) << run.message;
    EXPECT_TRUE(run.css_reached) << run.message;
    EXPECT_LT(run.cycles_run, 25);
  }
}

// ---- (e) -----------------------------------------------------------------------

TEST(AdsorbedReactions, MixedLayerReactionActsOnItsOwnSolid) {
  std::map<double, double> extent, loading;
  for (double w : {0.5, 0.25}) {
    Options o;
    o.y_initial = o.y_feed;
    o.velocity = 0.5;
    o.length = 0.02;
    o.cells = 10;
    o.step_time = 5.0;
    o.catalyst_fraction = w;
    o.capacity = {{CO2, 0.01}};
    o.reactions = {{"Uptake", {{CO2, -1}, {CO2s, 1}}, "1e-5 * c_CarbonDioxide * theta_free"}};
    Bed b;
    Build(b, o);
    // The other solid adsorbs CO2 too (a Henry isotherm with k = 0: an
    // unknown that stays at 0).
    build::SetIsotherm(b.sim.Data(), b.other, "henry", {CO2});
    b.sim.RefreshParameters();
    b.sim.SetParameterText("adsorbent[Other].isotherm[CarbonDioxide].k", "0");
    const RunResult run = RunBed(b);
    ASSERT_TRUE(run.Ok()) << run.message;
    const auto& st = b.sim.Data().state;
    const size_t cell = 5;
    loading[w] = st.ads_concentration.at(b.cat).at(CO2).var[cell];
    EXPECT_GT(loading[w], 0.0);
    EXPECT_NEAR(st.ads_concentration.at(b.other).at(CO2).var[cell], 0.0, 1e-15);
    extent[w] = st.reaction_fields.at(0)->extent_rate.var[cell];
  }
  // Per kg of A the loading is the same; per bed volume the extent scales with w_A.
  EXPECT_NEAR(loading[0.25] / loading[0.5], 1.0, 1e-3);
  EXPECT_NEAR(extent[0.5] / extent[0.25], 2.0, 2e-3);
}

// ---- (g) step scope --------------------------------------------------------------

namespace {
Options ScopeOptions() {
  Options o;
  o.y_initial = o.y_feed;
  o.velocity = 0.5;
  o.length = 0.02;
  o.cells = 10;
  o.step_time = 5.0;
  o.capacity = {{CO2, 0.01}};
  o.reactions = {{"Uptake", {{CO2, -1}, {CO2s, 1}}, "1e-5 * c_CarbonDioxide * theta_free"}};
  return o;
}

// A two-step bed (the second step a copy of the first) whose reaction runs in
// the steps `active` (indices) when `scoped`.
void BuildTwoSteps(Bed& b, bool scoped, const std::vector<int>& active) {
  Build(b, ScopeOptions());
  UserData& d = b.sim.Data();
  std::string err;
  size_t second = 0;
  ASSERT_TRUE(DuplicateStep(d, b.feed, second, err)) << err;
  b.sim.RefreshParameters();
  if (!scoped) return;
  const size_t ids[2] = {b.feed, second};
  for (int i = 0; i < 2; ++i) {
    const bool on = std::find(active.begin(), active.end(), i) != active.end();
    ASSERT_TRUE(SetReactionStepActive(d, b.cat, b.rxn[0], ids[i], on, err)) << err;
  }
}

double MaxAbs(const std::vector<std::vector<double>>& v) {
  double m = 0.0;
  for (const auto& row : v)
    for (double x : row) m = std::max(m, std::abs(x));
  return m;
}
}  // namespace

TEST(AdsorbedReactions, StepScopeSwitchesTheRateOffOutsideItsSteps) {
  // The reference: one step, the reaction unscoped.
  Bed one;
  Build(one, ScopeOptions());
  ASSERT_TRUE(RunBed(one).Ok());
  const auto q1 = one.sim.Log().GetComponentVariable(0, 0, ComponentVariableType::ADSORBED_CONCENTRATION, CO2);
  const auto r1 = one.sim.Log().GetReactionRate(0, 0, one.cat, one.rxn[0]);
  ASSERT_FALSE(q1.values.empty());
  ASSERT_GT(MaxAbs(r1.values), 0.0);

  for (const int only : {0, 1}) {
    Bed b;
    BuildTwoSteps(b, true, {only});
    const RunResult run = RunBed(b);
    ASSERT_TRUE(run.Ok()) << run.message;
    const auto& log = b.sim.Log();
    const int off = 1 - only;
    // Outside the scope: rate, loading source and loading are exactly 0.
    EXPECT_EQ(MaxAbs(log.GetReactionRate(0, off, b.cat, b.rxn[0]).values), 0.0);
    EXPECT_EQ(MaxAbs(log.GetReactionLoadingSource(0, off, b.cat, CO2).values), 0.0);
    if (only == 1)
      EXPECT_LT(MaxAbs(log.GetComponentVariable(0, off, ComponentVariableType::ADSORBED_CONCENTRATION, CO2).values),
                1e-15);  // integrator round-off only
    // Inside it: the run of the unscoped one-step deck.
    const auto q = log.GetComponentVariable(0, only, ComponentVariableType::ADSORBED_CONCENTRATION, CO2);
    const auto r = log.GetReactionRate(0, only, b.cat, b.rxn[0]);
    ASSERT_FALSE(q.values.empty());
    ASSERT_FALSE(r.values.empty());
    if (only == 0) {
      // Same initial state, so the same run (bit for bit: the gate adds nothing).
      EXPECT_EQ(q.values, q1.values);
      EXPECT_EQ(r.values, r1.values);
    } else {
      // The state entering step 2 is the bed at the feed composition after a
      // step of flow, so the uptake agrees with the one-step run to the
      // settling of the flow (the integrator's steps differ, so compare the
      // end of the step).
      for (size_t i = 0; i < q.values.back().size(); ++i)
        EXPECT_NEAR(q.values.back()[i], q1.values.back()[i], 1e-4 * (1e-6 + std::abs(q1.values.back()[i]))) << i;
    }
  }

  // Listed in every step: the same run as unscoped, bit for bit.
  Bed all, both;
  BuildTwoSteps(all, false, {});
  BuildTwoSteps(both, true, {0, 1});
  ASSERT_TRUE(RunBed(all).Ok());
  ASSERT_TRUE(RunBed(both).Ok());
  for (int step : {0, 1}) {
    EXPECT_EQ(all.sim.Log().GetComponentVariable(0, step, ComponentVariableType::ADSORBED_CONCENTRATION, CO2).values,
              both.sim.Log().GetComponentVariable(0, step, ComponentVariableType::ADSORBED_CONCENTRATION, CO2).values);
    EXPECT_EQ(all.sim.Log().GetReactionRate(0, step, all.cat, all.rxn[0]).values,
              both.sim.Log().GetReactionRate(0, step, both.cat, both.rxn[0]).values);
  }
}

}  // namespace
}  // namespace adsim
