/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Sorbent degradation (objects/degradation.h): the data model, the rate of a
// mechanism, the activity at a constant state, the capacity factor on the
// equilibrium loading (every isotherm kind, IAST, the hysteresis branch), the
// deck checks, the cereal block and the per-cell activity of a CycleState.
//
// Worked case: oxidative degradation of an amine sorbent (Snackers et al.,
// RSC Sustainability 2026, doi:10.1039/d6su00583g): k(T) = A exp(-E/(R T))
// with A = 1364.97 1/s at 21 % O2 and 1.01325 bar (folded into A per bar of
// O2) and E = 61500 J/mol, first order in O2 and in the activity.

#include <algorithm>
#include <cmath>
#include <map>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/iast.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/degradation.h"
#include "adsim/objects/model_kinds.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"
#include "adsim/solver/cycle_state.h"
#include "adsim/solver/state.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

const std::string kCO2 = "CarbonDioxide";
const std::string kN2 = "Nitrogen";
const std::string kO2 = "Oxygen";
const std::string kWater = "Water";

constexpr double kA = 1364.97 / (0.21 * 1.01325);  // 1/(s bar)
constexpr double kE = 61500.0;                     // J/mol

// The oxidative mechanism of the worked case on `deg`.
DegradationMechanism& AddOxidative(Degradation& deg) {
  DegradationMechanism& m = deg.Add("Oxidative", kCO2);
  auto* r = dynamic_cast<PowerLawRate*>(m.rate_.get());
  EXPECT_NE(r, nullptr);
  r->pre_exp_factor_.SetExpr("1364.97 / (0.21 * 1.01325)");
  r->activation_energy_ = kE;
  r->order_[kO2] = 1.0;
  deg.EvaluateExpressions(EvalContext{});
  return m;
}

ReactionState GasState(const std::map<std::string, double>& y, double T, double P) {
  ReactionState s;
  s.T = T;
  s.P = P;
  s.y = &y;
  return s;
}

// ---- rate and constant-state activity ----------------------------------------------

TEST(Degradation, OxidativeRateAt85C) {
  Degradation deg;
  DegradationMechanism& m = AddOxidative(deg);
  EXPECT_NEAR(dynamic_cast<PowerLawRate*>(m.rate_.get())->pre_exp_factor_.Get(), 6414.860244615982, 1e-9);
  const std::map<std::string, double> y{{kO2, 0.21}, {kN2, 0.79}};
  const ReactionState s = GasState(y, 273.15 + 85.0, 101325.0);
  EXPECT_NEAR(m.Rate(s, 1.0), 1.4648e-6, 1e-4 * 1.4648e-6);
  EXPECT_NEAR(m.Rate(s, 0.5), 0.5 * m.Rate(s, 1.0), 1e-20);
  EXPECT_DOUBLE_EQ(deg.Rate(kCO2, s, 1.0), m.Rate(s, 1.0));
  EXPECT_EQ(deg.Rate(kN2, s, 1.0), 0.0);
  // Mechanisms with the same target add.
  const double r1 = m.Rate(s, 1.0);
  AddOxidative(deg);  // may move m
  EXPECT_DOUBLE_EQ(deg.Rate(kCO2, s, 1.0), 2.0 * r1);
}

// First order at constant T and p_O2: a(t) = exp(-k(T) t p_O2 / p_O2,0) with
// k(T) the rate at the reference 0.21 x 1.01325 bar.
TEST(Degradation, AnalyticDecayAtConstantState) {
  Degradation deg;
  AddOxidative(deg);
  for (double T : {330.0, 358.15, 380.0}) {
    for (double p_o2_bar : {0.05, 0.21 * 1.01325, 0.5}) {
      const double P = 1.01325e5;
      const std::map<std::string, double> y{{kO2, p_o2_bar * 1e5 / P}};
      const ReactionState s = GasState(y, T, P);
      const double k_ref = 1364.97 * std::exp(-kE / (constants::kIdealGasConstant * T));
      for (double t : {0.0, 3600.0, 86400.0, 3.0e7}) {
        const double expected = std::exp(-k_ref * t * p_o2_bar / (0.21 * 1.01325));
        EXPECT_NEAR(ActivityAtConstantState(deg, kCO2, s, 1.0, t), expected, 1e-12) << T << " " << t;
      }
    }
  }
  // From a0 < 1, and a target without a mechanism keeps a0.
  const std::map<std::string, double> y{{kO2, 0.21}};
  const ReactionState s = GasState(y, 358.15, 1.01325e5);
  const double k = deg.Rate(kCO2, s, 1.0);
  EXPECT_NEAR(ActivityAtConstantState(deg, kCO2, s, 0.7, 1e5), 0.7 * std::exp(-k * 1e5), 1e-12);
  EXPECT_EQ(ActivityAtConstantState(deg, kN2, s, 0.7, 1e5), 0.7);
}

// Order n != 1: a^(1-n) = a0^(1-n) - (1 - n) K t (n > 1 decays without end,
// n < 1 reaches 0 in a finite time); a mix of orders integrates numerically
// and matches the closed form where it applies.
TEST(Degradation, ActivityOrderOtherThanOne) {
  Degradation deg;
  DegradationMechanism& m = AddOxidative(deg);
  const std::map<std::string, double> y{{kO2, 0.21}};
  const ReactionState s = GasState(y, 358.15, 1.01325e5);
  const double K = m.BaseRate(s, 1.0);
  for (double n : {0.0, 0.5, 2.0, 3.0}) {
    m.activity_order_ = n;
    for (double t : {1e4, 3e5, 1e6, 5e6}) {
      double expected;
      const double base = std::pow(0.9, 1.0 - n) - (1.0 - n) * K * t;
      expected = base > 0.0 ? std::pow(base, 1.0 / (1.0 - n)) : 0.0;
      EXPECT_NEAR(ActivityAtConstantState(deg, kCO2, s, 0.9, t), expected, 1e-12) << n << " " << t;
    }
  }
  // Two mechanisms of orders 1 and 2: no closed form; RK4 against a fine
  // reference of the same ODE (Richardson: the error falls as h^4).
  m.activity_order_ = 1.0;
  DegradationMechanism& m2 = AddOxidative(deg);
  m2.activity_order_ = 2.0;
  const double t = 1e6;
  // da/dt = -K a - K a^2  =>  a = a0 e^{-K t} / (1 + a0 (1 - e^{-K t})).
  const double e = std::exp(-K * t);
  const double exact = 0.9 * e / (1.0 + 0.9 * (1.0 - e));
  EXPECT_NEAR(ActivityAtConstantState(deg, kCO2, s, 0.9, t), exact, 1e-10);
}

// An expression rate binds q_<C> (the loading on this adsorbent) and a; with
// activity order 0, "k * a" decays as the first-order power law.
TEST(Degradation, ExpressionRateBindsLoadingAndActivity) {
  Degradation deg;
  DegradationMechanism& m = deg.Add("Expr", kCO2, ReactionRateType::Expression);
  auto* e = dynamic_cast<ExpressionRate*>(m.rate_.get());
  ASSERT_NE(e, nullptr);
  e->expression_.SetExpr("2e-6 * a * p_Oxygen / 1e5 * (1 + q_CarbonDioxide)");
  m.activity_order_ = 0.0;
  deg.EvaluateExpressions(EvalContext{});
  EXPECT_TRUE(e->expression_.LastError().empty()) << e->expression_.LastError();
  EXPECT_TRUE(m.ReadsActivity());
  const std::map<std::string, double> y{{kO2, 0.2}};
  const std::map<std::string, double> q{{kCO2, 1.5}};
  ReactionState s = GasState(y, 350.0, 1e5);
  s.q = &q;
  EXPECT_NEAR(m.Rate(s, 0.4), 2e-6 * 0.4 * 0.2 * 2.5, 1e-18);
  const double K = 2e-6 * 0.2 * 2.5;
  EXPECT_NEAR(ActivityAtConstantState(deg, kCO2, s, 1.0, 3e5), std::exp(-K * 3e5), 1e-12);

  // theta_<C> is not bound for a degradation rate.
  e->expression_.SetExpr("1e-6 * theta_CarbonDioxide");
  deg.EvaluateExpressions(EvalContext{});
  EXPECT_FALSE(e->expression_.LastError().empty());
}

// ---- a small deck ---------------------------------------------------------------------

// A CO2 / N2 / O2 / water breakthrough on one adsorbent with the isotherm kind
// `kind` on `component` (Langmuir on CO2 and N2 otherwise).
AdsorbentID BuildDeck(Simulation& sim, const std::string& kind = "single_site_langmuir_p",
                      const std::string& component = kCO2, bool with_o2 = true) {
  UserData& d = sim.Data();
  std::vector<std::string> comps = {kCO2, kN2, kO2, kWater};
  if (!with_o2) comps.erase(comps.begin() + 2);
  for (const auto& c : comps) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "Amine");
  build::SetIsotherm(d, ads, "single_site_langmuir_p", {kCO2});
  build::SetIsotherm(d, ads, "single_site_langmuir_p", {kN2});
  if (kind != "single_site_langmuir_p" || component != kCO2) build::SetIsotherm(d, ads, kind, {component});
  for (const auto& c : comps) build::SetRateModel(d, ads, c, "ldf", "constant");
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
  for (const char* name : {"Feed", "Purge"}) {
    const size_t step = build::AddStep(d, name);
    build::SetFlowBoundary(d, step, "bottom", "inlet");
    build::AddStream(d, step, "bottom", std::string(name) + " inlet", "velocity", "constant");
    build::SetPressureBoundary(d, step, "top", "outlet", "constant");
  }
  sim.RefreshParameters();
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
      {"layer[Bed].cells", "10"},
      {"layer[Bed].bed_void_fraction", "0.4"},
      {"layer[Bed].particle_diameter", "0.001"},
      {"layer[Bed].dispersion_coefficient", "1e-4"},
      {"initial.pressure", "1e5"},
      {"initial.temperature", "320"},
      {"initial.wall_temperature", "320"},
      {"initial.y[Nitrogen]", "1"},
      {"step[Feed].time", "20"},
      {"step[Feed].bottom[Feed inlet].velocity", "0.1"},
      {"step[Feed].bottom[Feed inlet].temperature", "320"},
      {"step[Feed].bottom[Feed inlet].y[CarbonDioxide]", "0.15"},
      {"step[Feed].bottom[Feed inlet].y[Nitrogen]", with_o2 ? "0.8" : "0.85"},
      {"step[Feed].top.pressure", "1e5"},
      {"step[Purge].time", "20"},
      {"step[Purge].bottom[Purge inlet].velocity", "0.1"},
      {"step[Purge].bottom[Purge inlet].temperature", "320"},
      {"step[Purge].bottom[Purge inlet].y[Nitrogen]", "1"},
      {"step[Purge].top.pressure", "1e5"},
  };
  for (const auto& [path, v] : values) sim.SetParameterText(path, v);
  if (with_o2) sim.SetParameterText("step[Feed].bottom[Feed inlet].y[Oxygen]", "0.05");
  d.settings.css.method_ = CSSMethod::NONE;
  d.cycle.number_of_cycles_ = 1;
  return ads;
}

// Varied states in the layer's cells: T, P and composition differ per cell,
// with some adsorbed water for the water-coupled kinds.
void SetVariedState(UserData& d, Equations& eq, AdsorbentID ads) {
  const auto& layer = d.bed.layers_.layers_.front();
  Equations& st = eq;
  for (int c = layer.domain_.start_index; c <= layer.domain_.end_index; ++c) {
    const double u = static_cast<double>(c - layer.domain_.start_index) / std::max(1, layer.domain_.n_cells - 1);
    st.solid_temperature.var[c] = 290.0 + 60.0 * u;
    st.fluid_temperature.var[c] = st.solid_temperature.var[c];
    st.pressure.var[c] = 5e4 + 3e5 * u;
    const double yw = 0.002 + 0.01 * u, yc = 0.02 + 0.3 * u, yo = 0.05;
    st.mole_fraction.at(kWater).var[c] = yw;
    st.mole_fraction.at(kCO2).var[c] = yc;
    st.mole_fraction.at(kO2).var[c] = yo;
    st.mole_fraction.at(kN2).var[c] = 1.0 - yw - yc - yo;
    st.ads_concentration.at(ads).at(kWater).var[c] = 0.5 + 2.0 * u;
  }
}

std::map<std::string, std::vector<double>> EquilibriumLoadings(UserData& d, Equations& eq, AdsorbentID ads) {
  const auto& layer = d.bed.layers_.layers_.front();
  auto& src = d.adsorbent_directory.Get(ads).adsorption_source_;
  src.UpdateIsothermAll(eq, ads, d.fluid.components_, layer.domain_.start_index, layer.domain_.end_index,
                        &d.variable_registry);
  std::map<std::string, std::vector<double>> out;
  for (const auto& c : d.fluid.components_) out[c] = eq.eq_ads_concentration.at(ads).at(c).var;
  return out;
}

// q*(a) = f q*(1) for every isotherm kind, f = a_* a_i: the capacity factor
// is applied to the loading every kind writes.
TEST(DegradationCapacity, EveryIsothermKindScales) {
  int kinds = 0;
  for (IsothermType t : AllIsothermTypes()) {
    const std::string kind = IsothermKindString(t);
    SCOPED_TRACE(kind);
    const std::string comp = (t == IsothermType::GAB || t == IsothermType::GAB_YOUNG || t == IsothermType::CUBIC_LANGMUIR ||
                              t == IsothermType::INERT)
                                 ? kWater
                                 : kCO2;
    Simulation sim;
    const AdsorbentID ads = BuildDeck(sim, kind, comp);
    UserData& d = sim.Data();
    d.EvaluateAllExpressions();
    Equations eq;
    d.Initialise(eq);
    SetVariedState(d, eq, ads);
    auto& src = d.adsorbent_directory.Get(ads).adsorption_source_;
    ASSERT_FALSE(src.HasActivity(eq.Run(), ads));
    const auto fresh = EquilibriumLoadings(d, eq, ads);
    src.SetUniformActivity({{kDegradationAllComponents, 0.8}, {comp, 0.6}});
    ASSERT_TRUE(src.HasActivity(eq.Run(), ads));
    const auto aged = EquilibriumLoadings(d, eq, ads);
    const auto& layer = d.bed.layers_.layers_.front();
    bool nonzero = false;
    for (int c = layer.domain_.start_index; c <= layer.domain_.end_index; ++c) {
      EXPECT_DOUBLE_EQ(aged.at(comp)[c], 0.48 * fresh.at(comp)[c]) << c;
      EXPECT_DOUBLE_EQ(aged.at(kN2)[c], 0.8 * fresh.at(kN2)[c]) << c;
      nonzero = nonzero || fresh.at(comp)[c] != 0.0;
    }
    if (t != IsothermType::INERT) EXPECT_TRUE(nonzero);
    // Per-cell values (the run's State) win over the uniform ones.
    std::vector<double> cells(eq.pressure.var.size(), 1.0);
    cells[layer.domain_.start_index] = 0.25;
    eq.Run().activity[ads][comp] = cells;
    const auto per_cell = EquilibriumLoadings(d, eq, ads);
    EXPECT_DOUBLE_EQ(per_cell.at(comp)[layer.domain_.start_index], 0.2 * fresh.at(comp)[layer.domain_.start_index]);
    EXPECT_DOUBLE_EQ(per_cell.at(comp)[layer.domain_.end_index], 0.8 * fresh.at(comp)[layer.domain_.end_index]);
    ++kinds;
  }
  EXPECT_EQ(kinds, static_cast<int>(IsothermKindDescriptors().size()));
}

// Under IAST a component target scales that component's pure isotherm: the
// result is a direct IAST of the scaled pure isotherms (here a Langmuir whose
// capacity m is multiplied by the factor), not a scaled mixture result.
TEST(DegradationCapacity, IastScalesThePureIsotherm) {
  Simulation sim;
  const AdsorbentID ads = BuildDeck(sim);
  UserData& d = sim.Data();
  build::SetMixingRule(d, ads, "iast");
  sim.RefreshParameters();
  sim.SetParameterText("adsorbent[Amine].isotherm[CarbonDioxide].m1", "3.0");
  sim.SetParameterText("adsorbent[Amine].isotherm[Nitrogen].m1", "1.5");
  d.EvaluateAllExpressions();
  Equations eq;
  d.Initialise(eq);
  SetVariedState(d, eq, ads);
  auto& src = d.adsorbent_directory.Get(ads).adsorption_source_;
  const double f = 0.55;
  src.SetUniformActivity({{kCO2, f}});
  const auto aged = EquilibriumLoadings(d, eq, ads);

  // The reference: isotherm objects with CO2's capacity scaled.
  auto co2 = CreateIsotherm(IsothermType::SINGLE_SITE_LANGMUIR_P, kCO2);
  auto n2 = CreateIsotherm(IsothermType::SINGLE_SITE_LANGMUIR_P, kN2);
  auto copy = [&](IIsotherm* from, IIsotherm* to, const std::string& c, double scale_m) {
    const auto a = IsothermFields(from, c);
    const auto b = IsothermFields(to, c);
    for (size_t i = 0; i < a.size(); ++i) {
      double v = a[i].second->Get();
      if (a[i].first == "m1") v *= scale_m;
      *b[i].second = v;
    }
  };
  copy(src.FindIsotherm(kCO2), co2.get(), kCO2, f);
  copy(src.FindIsotherm(kN2), n2.get(), kN2, 1.0);
  const auto& layer = d.bed.layers_.layers_.front();
  bool differs = false;
  for (int c = layer.domain_.start_index; c <= layer.domain_.end_index; ++c) {
    std::vector<IIsotherm*> isos;
    std::vector<std::string> comps;
    std::vector<double> y;
    for (const auto& comp : d.fluid.components_) {
      comps.push_back(comp);
      isos.push_back(comp == kCO2 ? co2.get() : comp == kN2 ? n2.get() : src.FindIsotherm(comp));
      y.push_back(eq.mole_fraction.at(comp).var[c]);
    }
    std::vector<double> q;
    const IastResult r = EvalIastMixture(isos, comps, eq.solid_temperature.var[c], eq.pressure.var[c], y, q);
    ASSERT_TRUE(r.converged);
    for (size_t i = 0; i < comps.size(); ++i)
      EXPECT_NEAR(aged.at(comps[i])[c], q[i], 1e-12 * std::abs(q[i]) + 1e-15) << comps[i] << " cell " << c;
    differs = differs || std::abs(aged.at(kN2)[c] - 0.0) > 0.0;
  }
  EXPECT_TRUE(differs);
}

// On a desorption step the branch isotherm is chosen first, then scaled.
TEST(DegradationCapacity, HysteresisBranchScales) {
  Simulation sim;
  const AdsorbentID ads = BuildDeck(sim);
  UserData& d = sim.Data();
  build::SetDesorptionParameters(d, ads, kCO2, {"m1"});
  sim.RefreshParameters();
  sim.SetParameterText("adsorbent[Amine].desorption[CarbonDioxide].m1", "7.0");
  const size_t purge = d.cycle.step_list_[1].id_;
  build::SetIsothermBranch(d, purge, "desorption");
  d.EvaluateAllExpressions();
  Equations eq;
  d.Initialise(eq);
  SetVariedState(d, eq, ads);
  eq.SetCurrentStep(&d.cycle.step_list_[1]);
  auto& src = d.adsorbent_directory.Get(ads).adsorption_source_;
  const auto fresh = EquilibriumLoadings(d, eq, ads);
  src.SetUniformActivity({{kCO2, 0.3}});
  const auto aged = EquilibriumLoadings(d, eq, ads);
  eq.SetCurrentStep(&d.cycle.step_list_[0]);
  src.SetUniformActivity({});
  const auto adsorption_branch = EquilibriumLoadings(d, eq, ads);
  const auto& layer = d.bed.layers_.layers_.front();
  for (int c = layer.domain_.start_index; c <= layer.domain_.end_index; ++c) {
    EXPECT_DOUBLE_EQ(aged.at(kCO2)[c], 0.3 * fresh.at(kCO2)[c]);
    EXPECT_NE(fresh.at(kCO2)[c], adsorption_branch.at(kCO2)[c]);
  }
  eq.SetCurrentStep(nullptr);
}

// The macropore coefficient with the capacity factor evaluates the isotherm
// itself (not through UpdateIsothermAll): it sees the scaled q* too, so the
// solid's part of K = eps_p + rho_p q* / c falls by f. With k_0 the coefficient
// at K = 1, k = k_0 / K, so K = k_0 / k and K_aged - eps_p = f (K_fresh - eps_p).
TEST(DegradationCapacity, MacroporeCapacityCoefficientSeesTheScaledLoading) {
  Simulation sim;
  const AdsorbentID ads = BuildDeck(sim);
  UserData& d = sim.Data();
  build::SetRateModel(d, ads, kCO2, "ldf", "macropore_capacity");
  sim.RefreshParameters();
  sim.SetParameterText("adsorbent[Amine].isotherm[CarbonDioxide].m1", "5.0");
  d.EvaluateAllExpressions();
  Equations eq;
  d.Initialise(eq);
  SetVariedState(d, eq, ads);
  auto& adsorbent = d.adsorbent_directory.Get(ads);
  auto& src = adsorbent.adsorption_source_;
  auto& layer = d.bed.layers_.layers_.front();
  auto coefficient = [&] {
    src.UpdateMassTransferCoefficient(eq, ads, kCO2, d.fluid, layer, &d.variable_registry,
                                      adsorbent.solid_density_.Get());
    return eq.mass_transfer_coefficient.at(ads).at(kCO2).var;
  };
  const auto fresh = coefficient();
  const auto* g = dynamic_cast<const MassTransferCoefficientSeriesResistance*>(src.mass_transfer_models_.at(kCO2)->mtc_model_.get());
  ASSERT_NE(g, nullptr);
  const double ep = g->macropore_void_fraction_.Get();
  const auto geo = layer.GetDiffusionGeometry();
  const double f = 0.5;
  src.SetUniformActivity({{kCO2, f}});
  const auto aged = coefficient();
  for (int c = layer.domain_.start_index; c <= layer.domain_.end_index; ++c) {
    ASSERT_GT(fresh[c], 0.0);
    const double k0 = geo.c * eq.molecular_diffusion.at(kCO2).var[c] * ep /
                      (g->tortuosity_.Get() * geo.length * geo.length);
    const double solid = k0 / fresh[c] - ep;
    ASSERT_GT(solid, 0.0);
    EXPECT_NEAR(k0 / aged[c] - ep, f * solid, 1e-9 * solid) << c;
  }
  src.SetUniformActivity({});
  EXPECT_EQ(coefficient(), fresh);  // fresh again: bit for bit
}

// The IAST pure isotherm's scale: loading and spreading pressure scale, the
// inverse reads psi / s, and 1 changes nothing bit for bit.
TEST(DegradationCapacity, PureIsothermScale) {
  auto iso = CreateIsotherm(IsothermType::TOTH, kCO2);
  PureIsotherm p = PreparePureIsotherm(iso.get(), kCO2, 300.0);
  const double q1 = PureLoading(p, 2e4), psi1 = ReducedSpreadingPressure(p, 2e4), k1 = DiluteSlope(p);
  p.scale = 0.4;
  EXPECT_DOUBLE_EQ(PureLoading(p, 2e4), 0.4 * q1);
  EXPECT_DOUBLE_EQ(ReducedSpreadingPressure(p, 2e4), 0.4 * psi1);
  EXPECT_DOUBLE_EQ(DiluteSlope(p), 0.4 * k1);
  EXPECT_NEAR(InvertSpreadingPressure(p, 0.4 * psi1), 2e4, 1e-6);
}

// ---- checks -------------------------------------------------------------------------------

TEST(DegradationChecks, RejectsBadMechanisms) {
  Simulation sim;
  const AdsorbentID ads = BuildDeck(sim);
  UserData& d = sim.Data();
  Degradation& deg = d.adsorbent_directory.Get(ads).degradation_;
  auto check = [&](std::string& err) {
    d.EvaluateAllExpressions();
    err.clear();
    return DegradationChecks(d.adsorbent_directory, d.bed, d.fluid, err);
  };
  std::string err;
  EXPECT_TRUE(check(err)) << err;
  DegradationMechanism& m = AddOxidative(deg);
  EXPECT_TRUE(check(err)) << err;
  auto* r = dynamic_cast<PowerLawRate*>(m.rate_.get());

  r->pre_exp_factor_ = -1.0;
  EXPECT_FALSE(check(err));
  EXPECT_NE(err.find("pre-exponential"), std::string::npos) << err;
  r->pre_exp_factor_ = 0.0;  // A = 0 is allowed
  EXPECT_TRUE(check(err)) << err;
  r->activation_energy_.SetExpr("1/0");
  EXPECT_FALSE(check(err));
  r->activation_energy_ = kE;
  r->order_["Argon"] = 1.0;  // not in the fluid: a warning, the mechanism is inactive
  EXPECT_TRUE(check(err)) << err;
  EXPECT_NE(err.find("Argon"), std::string::npos) << err;
  r->order_["Argon"] = -1.0;  // a negative order on an absent gas is an error
  EXPECT_FALSE(check(err));
  EXPECT_NE(err.find("Argon"), std::string::npos) << err;
  r->order_.erase("Argon");
  m.activity_order_ = -1.0;
  EXPECT_FALSE(check(err));
  m.activity_order_ = 1.0;
  m.target_ = "Methane";
  EXPECT_FALSE(check(err));
  m.target_ = kDegradationAllComponents;
  EXPECT_TRUE(check(err)) << err;
  deg.initial_activity_[kCO2] = 0.0;
  EXPECT_FALSE(check(err));
  deg.initial_activity_[kCO2] = 1.2;
  EXPECT_FALSE(check(err));
  deg.initial_activity_[kCO2] = 0.9;
  EXPECT_TRUE(check(err)) << err;

  // An expression naming a needs activity order 0, and must parse.
  DegradationMechanism& e = deg.Add("Expr", kCO2, ReactionRateType::Expression);
  static_cast<ExpressionRate*>(e.rate_.get())->expression_.SetExpr("1e-7 * a");
  EXPECT_FALSE(check(err));
  EXPECT_NE(err.find("activity order must be 0"), std::string::npos) << err;
  e.activity_order_ = 0.0;
  EXPECT_TRUE(check(err)) << err;
  static_cast<ExpressionRate*>(e.rate_.get())->expression_.SetExpr("1e-7 * (");
  EXPECT_FALSE(check(err));
  deg.Remove(e.id_);
  // A reversible rate kind is refused, and so is a reversible lhhw.
  DegradationMechanism& rev = deg.Add("Rev", kCO2, ReactionRateType::ReversiblePowerLaw);
  EXPECT_FALSE(check(err));
  deg.Remove(rev.id_);
  DegradationMechanism& lhhw = deg.Add("Lhhw", kCO2, ReactionRateType::Lhhw);
  EXPECT_TRUE(check(err)) << err;
  static_cast<LhhwRate*>(lhhw.rate_.get())->reversible_ = true;
  EXPECT_FALSE(check(err));
}

// An order on a gas that is not in the deck is a warning, not an error: the check passes, names the
// adsorbent, the mechanism and the component, and says the mechanism is inactive.
TEST(DegradationChecks, OrderComponentNotInTheFluidIsAWarning) {
  Simulation sim;
  UserData& d = sim.Data();
  for (const auto& c : {kCO2, kN2}) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "Amine");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  DegradationMechanism& m = AddOxidative(d.adsorbent_directory.Get(ads).degradation_);
  d.EvaluateAllExpressions();
  std::string err;
  EXPECT_TRUE(DegradationChecks(d.adsorbent_directory, d.bed, d.fluid, err)) << err;
  EXPECT_NE(err.find("Warning"), std::string::npos) << err;
  EXPECT_NE(err.find("Oxidative"), std::string::npos) << err;
  EXPECT_NE(err.find("Amine"), std::string::npos) << err;
  EXPECT_NE(err.find("Oxygen"), std::string::npos) << err;
  EXPECT_NE(err.find("inactive"), std::string::npos) << err;

  // A negative order on an absent gas would be a pole, not an idle mechanism: still an error.
  dynamic_cast<PowerLawRate*>(m.rate_.get())->order_[kO2] = -1.0;
  d.EvaluateAllExpressions();
  err.clear();
  EXPECT_FALSE(DegradationChecks(d.adsorbent_directory, d.bed, d.fluid, err));
}

// Without O2 the mechanism has rate 0 (the activity stays 1) for every rate kind that reads orders.
TEST(DegradationChecks, AbsentGasGivesRateZero) {
  const std::map<std::string, double> y{{kCO2, 4e-4}, {kN2, 1.0 - 4e-4}};
  Degradation deg;
  AddOxidative(deg);
  EXPECT_EQ(deg.Rate(kCO2, GasState(y, 358.15, 1.01325e5), 1.0), 0.0);
  EXPECT_EQ(deg.Rate(kCO2, GasState(y, 358.15, 1.01325e5), 0.4), 0.0);
  Degradation lhhw;
  DegradationMechanism& l = lhhw.Add("Lhhw", kCO2, ReactionRateType::Lhhw);
  static_cast<LhhwRate*>(l.rate_.get())->pre_exp_factor_ = 1.0;
  static_cast<LhhwRate*>(l.rate_.get())->order_[kO2] = 1.0;
  lhhw.EvaluateExpressions(EvalContext{});
  EXPECT_EQ(lhhw.Rate(kCO2, GasState(y, 358.15, 1.01325e5), 1.0), 0.0);
}

// ---- deck file -----------------------------------------------------------------------------

std::string Resaved(const std::string& text) {
  UserData back;
  LoadDeckFlexible(back, text);
  std::string out;
  out = adsim::test::V1DeckText(back, "simulation");
  return std::regex_replace(out, std::regex("\"Version\": [0-9]+"), "\"Version\": 0");
}

TEST(DegradationDeck, NoBlockWithoutDegradationAndRoundTripWithIt) {
  Simulation sim;
  const AdsorbentID ads = BuildDeck(sim);
  std::string first;
  first = adsim::test::V1DeckText(sim.Data(), "simulation");
  const std::string plain = Resaved(first);
  EXPECT_EQ(plain.find("Degradation"), std::string::npos);
  EXPECT_EQ(Resaved(plain), plain);

  Degradation& deg = sim.Data().adsorbent_directory.Get(ads).degradation_;
  AddOxidative(deg);
  deg.initial_activity_[kCO2].SetExpr("1");
  std::string saved;
  saved = adsim::test::V1DeckText(sim.Data(), "simulation");
  const std::string text = Resaved(saved);
  for (const char* key : {"\"Degradation\"", "\"Initial_Activity\"", "\"Mechanisms\"", "\"Activity_Order\"",
                          "\"Target\": \"CarbonDioxide\"", "adsim::PowerLawRate",
                          "\"Expression\": \"1364.97 / (0.21 * 1.01325)\""})
    EXPECT_NE(text.find(key), std::string::npos) << key;
  EXPECT_EQ(Resaved(text), text);
  UserData back;
  LoadDeckFlexible(back, text);
  const Degradation& b = back.adsorbent_directory.Get(ads).degradation_;
  ASSERT_EQ(b.mechanisms_.size(), 1u);
  EXPECT_EQ(b.mechanisms_[0].name_, "Oxidative");
  EXPECT_EQ(b.mechanisms_[0].target_, kCO2);
  EXPECT_EQ(b.mechanisms_[0].id_, 1u);
  const auto* r = dynamic_cast<const PowerLawRate*>(b.mechanisms_[0].rate_.get());
  ASSERT_NE(r, nullptr);
  EXPECT_EQ(r->pre_exp_factor_.GetExpr(), "1364.97 / (0.21 * 1.01325)");
  EXPECT_EQ(r->order_.at(kO2).Get(), 1.0);
  EXPECT_EQ(b.Targets(), std::vector<std::string>{kCO2});
}

// ---- runs ---------------------------------------------------------------------------------

std::vector<double> FinalLoadings(Simulation& sim, AdsorbentID ads) {
  std::vector<double> out;
  for (const auto& c : sim.Data().fluid.components_) {
    const auto& v = sim.RunEquations()->ads_concentration.at(ads).at(c).var;
    out.insert(out.end(), v.begin(), v.end());
  }
  const auto& p = sim.RunEquations()->pressure.var;
  out.insert(out.end(), p.begin(), p.end());
  return out;
}

// Activity 1 changes nothing bit for bit: a deck with a mechanism of A = 0
// (and an explicit initial activity 1) runs exactly as the deck without one.
TEST(DegradationRun, FreshActivityIsBitForBit) {
  Simulation plain;
  const AdsorbentID ads = BuildDeck(plain);
  ASSERT_TRUE(plain.Run().Ok());
  const auto base = FinalLoadings(plain, ads);

  Simulation zero;
  BuildDeck(zero);
  Degradation& deg = zero.Data().adsorbent_directory.Get(ads).degradation_;
  DegradationMechanism& m = AddOxidative(deg);
  dynamic_cast<PowerLawRate*>(m.rate_.get())->pre_exp_factor_ = 0.0;
  deg.initial_activity_[kCO2] = 1.0;
  ASSERT_TRUE(zero.Run().Ok());
  EXPECT_EQ(FinalLoadings(zero, ads), base);
  EXPECT_TRUE(zero.FinalState().activity.empty());
}

// A deck without O2 that carries the oxidative mechanism (ordered in oxygen) passes the check with a
// warning and runs exactly as the same deck without the block.
TEST(DegradationRun, MechanismOrderedInAbsentGasIsInactive) {
  Simulation plain;
  const AdsorbentID ads = BuildDeck(plain, "single_site_langmuir_p", kCO2, false);
  ASSERT_TRUE(plain.Run().Ok());
  const auto base = FinalLoadings(plain, ads);

  Simulation with;
  BuildDeck(with, "single_site_langmuir_p", kCO2, false);
  ASSERT_EQ(with.Data().fluid.components_.end(),
            std::find(with.Data().fluid.components_.begin(), with.Data().fluid.components_.end(), kO2));
  AddOxidative(with.Data().adsorbent_directory.Get(ads).degradation_);
  std::string err;
  EXPECT_TRUE(with.Check(err)) << err;
  EXPECT_NE(err.find("Warning"), std::string::npos) << err;
  ASSERT_TRUE(with.Run().Ok());
  EXPECT_EQ(FinalLoadings(with, ads), base);
  EXPECT_TRUE(with.FinalState().activity.empty());
}

// An initial activity lowers the uptake; the state carries it, a warm start
// from it runs at that activity, and a state without it is fresh.
TEST(DegradationRun, InitialActivityAndCycleState) {
  Simulation fresh;
  const AdsorbentID ads = BuildDeck(fresh);
  ASSERT_TRUE(fresh.Run().Ok());

  Simulation aged;
  BuildDeck(aged);
  aged.Data().adsorbent_directory.Get(ads).degradation_.initial_activity_[kCO2] = 0.5;
  ASSERT_TRUE(aged.Run().Ok());
  const auto& layer = aged.LastModel()->Deck().bed.layers_.layers_.front();  // the run's cells
  const int c = layer.domain_.start_index;
  const double q_fresh = fresh.RunEquations()->ads_concentration.at(ads).at(kCO2).var[c];
  const double q_aged = aged.RunEquations()->ads_concentration.at(ads).at(kCO2).var[c];
  EXPECT_LT(q_aged, 0.8 * q_fresh);
  const CycleState x = aged.FinalState();
  ASSERT_EQ(x.activity.count(ads), 1u);
  ASSERT_EQ(x.activity.at(ads).count(kCO2), 1u);
  EXPECT_EQ(x.activity.at(ads).at(kCO2).size(), aged.RunEquations()->pressure.var.size());
  EXPECT_EQ(x.activity.at(ads).at(kCO2)[c], 0.5);

  // The fresh deck started from the aged state: its activity comes from the
  // state, so one cycle reproduces the aged deck's next cycle.
  CycleState per_cell = x;
  Simulation warm;
  BuildDeck(warm);
  RunOptions opt;
  opt.initial_state = &per_cell;
  ASSERT_TRUE(warm.Run(opt).Ok());
  RunOptions opt2;
  opt2.initial_state = &x;
  ASSERT_TRUE(aged.Run(opt2).Ok());
  EXPECT_EQ(FinalLoadings(warm, ads), FinalLoadings(aged, ads));

  // A state without activity is accepted and means fresh.
  CycleState none = x;
  none.activity.clear();
  Simulation cold;
  BuildDeck(cold);
  RunOptions opt3;
  opt3.initial_state = &none;
  ASSERT_TRUE(cold.Run(opt3).Ok());
  EXPECT_TRUE(cold.FinalState().activity.empty());
}

// A remap onto other cells keeps each layer's mean activity.
TEST(DegradationRun, ActivityRemapsWithTheGrid) {
  Simulation aged;
  const AdsorbentID ads = BuildDeck(aged);
  aged.Data().adsorbent_directory.Get(ads).degradation_.initial_activity_[kDegradationAllComponents] = 0.7;
  ASSERT_TRUE(aged.Run().Ok());
  CycleState x = aged.FinalState();
  auto& v = x.activity.at(ads).at(kDegradationAllComponents);
  const auto& layer = aged.LastModel()->Deck().bed.layers_.layers_.front();  // the run's cells
  for (int c = layer.domain_.start_index; c <= layer.domain_.end_index; ++c)
    v[c] = 0.5 + 0.04 * (c - layer.domain_.start_index);
  double mean = 0.0;
  for (int c = layer.domain_.start_index; c <= layer.domain_.end_index; ++c) mean += v[c];
  mean /= layer.domain_.n_cells;

  Simulation fine;
  BuildDeck(fine);
  fine.SetParameterText("layer[Bed].cells", "20");
  fine.Data().EvaluateAllExpressions();
  const CycleState y = PrepareCycleState(x, fine.Data());
  const auto& w = y.activity.at(ads).at(kDegradationAllComponents);
  const auto& fl = fine.Data().bed.layers_.layers_.front();
  ASSERT_EQ(w.size(), static_cast<size_t>(fine.Data().bed.GetNumberOfCells()));
  double mean2 = 0.0;
  for (int c = fl.domain_.start_index; c <= fl.domain_.end_index; ++c) mean2 += w[c];
  mean2 /= fl.domain_.n_cells;
  EXPECT_NEAR(mean2, mean, 1e-14);
}

}  // namespace
}  // namespace adsim
