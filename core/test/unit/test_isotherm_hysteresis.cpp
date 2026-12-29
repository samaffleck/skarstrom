/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Isotherm hysteresis: a step evaluates the adsorption branch (the stored
// isotherm parameters, the default) or the desorption branch (the parameters
// an adsorbent lists in desorption_params_ for a component, the rest shared).
// Source of the example: the two CALF-20 water branches of Nguyen et al.,
// ChemRxiv preprint doi:10.26434/chemrxiv-2023-f3rzv (Ind. Eng. Chem. Res. 63
// (2024) 3265), Table 2, on the cubic_langmuir kind.

#include <cmath>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/boundary_conditions/step.h"
#include "adsim/equations/isotherm.h"
#include "adsim/equations/isotherm_kinds.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/porous_media.h"
#include "adsim/simulation.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

const std::string kWater = "Water";
const std::string kN2 = "Nitrogen";

// The desorption branch of the preprint's Table 2 (the energies are shared).
const std::vector<std::pair<std::string, double>> kDesorption = {
    {"q_sb", 0.731}, {"b0_1", -5.405e-17}, {"b0_2", 1.825e-16},
    {"b0_3", 7.311e-16}, {"q_sd", 8.940}, {"d0", 7.879e-12}};

std::vector<std::string> Names() {
  std::vector<std::string> n;
  for (const auto& [name, v] : kDesorption) n.push_back(name);
  return n;
}

void SetDesorption(Simulation& sim, AdsorbentID a) {
  build::SetDesorptionParameters(sim.Data(), a, kWater, Names());
  sim.RefreshParameters();
  for (const auto& [name, v] : kDesorption)
    sim.SetParameter("adsorbent[" + std::to_string(a) + "].desorption[Water]." + name, v);
}

// A small water breakthrough on CALF-20 then a purge with dry nitrogen.
AdsorbentID BuildDeck(Simulation& sim) {
  UserData& d = sim.Data();
  for (const auto& c : {kWater, kN2}) build::AddComponent(d, c);
  const AdsorbentID ads = build::AddAdsorbent(d, "CALF-20");
  build::SetIsotherm(d, ads, "cubic_langmuir", {kWater});
  for (const auto& c : {kWater, kN2}) build::SetRateModel(d, ads, c, "ldf", "constant");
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
  const double T0 = 295.15;
  const double y_w = 0.5 * SaturationPressure(kWater, T0) / 1e5;
  auto num = [](double v) { std::ostringstream ss; ss.precision(17); ss << v; return ss.str(); };
  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.021"},
      {"wall.thickness", "0.002"},
      {"adsorbent[CALF-20].solid_density", "570"},
      {"adsorbent[CALF-20].heat_capacity", "1350"},
      {"adsorbent[CALF-20].thermal_conductivity", "0.63"},
      {"adsorbent[CALF-20].particle_void_fraction", "0.35"},
      {"adsorbent[CALF-20].kinetics[Water].k", "0.005"},
      {"adsorbent[CALF-20].kinetics[Nitrogen].k", "0.5"},
      {"adsorbent[CALF-20].heat_of_adsorption[Water]", "50000"},
      {"adsorbent[CALF-20].heat_of_adsorption[Nitrogen]", "15000"},
      {"layer[Bed].length", "0.05"},
      {"layer[Bed].cells", "10"},
      {"layer[Bed].bed_void_fraction", "0.4"},
      {"layer[Bed].particle_diameter", "0.001"},
      {"layer[Bed].dispersion_coefficient", "1e-4"},
      {"initial.pressure", "1e5"},
      {"initial.temperature", num(T0)},
      {"initial.wall_temperature", num(T0)},
      {"initial.y[Nitrogen]", "1"},
      {"step[Feed].time", "30"},
      {"step[Feed].bottom[Feed inlet].velocity", "0.1"},
      {"step[Feed].bottom[Feed inlet].temperature", num(T0)},
      {"step[Feed].bottom[Feed inlet].y[Water]", num(y_w)},
      {"step[Feed].bottom[Feed inlet].y[Nitrogen]", num(1.0 - y_w)},
      {"step[Feed].top.pressure", "1e5"},
      {"step[Purge].time", "30"},
      {"step[Purge].bottom[Purge inlet].velocity", "0.1"},
      {"step[Purge].bottom[Purge inlet].temperature", num(T0)},
      {"step[Purge].bottom[Purge inlet].y[Nitrogen]", "1"},
      {"step[Purge].top.pressure", "1e5"},
  };
  for (const auto& [path, v] : values) sim.SetParameterText(path, v);
  d.settings.css.method_ = CSSMethod::NONE;
  d.cycle.number_of_cycles_ = 1;
  return ads;
}

}  // namespace

// The branch a step selects: on a Desorption step the isotherm is evaluated
// with the listed parameters (hand values of the preprint's two branches at
// 22 C); on an Adsorption step, or without a current step, with the stored ones.
TEST(IsothermHysteresis, BranchIsothermUsesTheDesorptionParameters) {
  Simulation sim;
  const AdsorbentID a = BuildDeck(sim);
  SetDesorption(sim, a);
  UserData& d = sim.Data();
  const AdsorptionSource& source = d.adsorbent_directory.Get(a).adsorption_source_;
  IIsotherm* iso = source.FindIsotherm(kWater);
  ASSERT_NE(iso, nullptr);

  const double T = 295.15;
  struct Case { double p, q_ads, q_des; };
  const Case cases[] = {{500.0, 4.0123852030798055, 5.072980331977004},
                        {1000.0, 6.712399808385673, 6.459788649176545},
                        {2000.0, 7.901624714311057, 7.897074471041929}};
  Equations state;  // only its current step is read
  Step& purge = d.cycle.step_list_[1];
  ASSERT_EQ(source.BranchIsotherm(state, iso), iso);  // no current step
  state.SetCurrentStep(&purge);
  EXPECT_EQ(source.BranchIsotherm(state, iso), iso);  // adsorption branch (default)
  build::SetIsothermBranch(d, purge.id_, "desorption");
  IIsotherm* des = source.BranchIsotherm(state, iso);
  ASSERT_NE(des, iso);
  for (const auto& c : cases) {
    EXPECT_NEAR(EvalIsotherm(iso, kWater, T, c.p, 1.0), c.q_ads, 1e-12 * c.q_ads) << c.p;
    EXPECT_NEAR(EvalIsotherm(des, kWater, T, c.p, 1.0), c.q_des, 1e-12 * c.q_des) << c.p;
  }
  // The shared energies follow the stored isotherm.
  sim.SetParameter("adsorbent[" + std::to_string(a) + "].isotherm[Water].dU2", -60000.0);
  des = source.BranchIsotherm(state, iso);
  const auto fields = IsothermFields(des, kWater);
  for (const auto& [name, p] : fields) {
    if (name == "dU2") EXPECT_EQ(p->Get(), -60000.0);
    if (name == "q_sb") EXPECT_EQ(p->Get(), 0.731);
  }
  state.SetCurrentStep(nullptr);
}

// A deck saved, loaded and saved again (decks are kept in the form a load
// gives, as the example decks are). System_Information.Version counts the
// saves, so it is masked.
std::string Resaved(const std::string& text) {
  UserData back;
  LoadDeckFlexible(back, text);
  std::string out;
  out = adsim::test::V1DeckText(back, "simulation");
  return std::regex_replace(out, std::regex("\"Version\": [0-9]+"), "\"Version\": 0");
}

// Decks without hysteresis write neither field; with it, both round-trip.
TEST(IsothermHysteresis, DeckRoundTripAndBitForBitWithout) {
  Simulation sim;
  const AdsorbentID a = BuildDeck(sim);
  std::string first;
  first = adsim::test::V1DeckText(sim.Data(), "simulation");
  const std::string plain = Resaved(first);
  EXPECT_EQ(plain.find("Isotherm_Branch"), std::string::npos);
  EXPECT_EQ(plain.find("Desorption_Parameters"), std::string::npos);
  EXPECT_EQ(Resaved(plain), plain);

  SetDesorption(sim, a);
  const size_t purge = sim.Data().cycle.step_list_[1].id_;
  sim.SetParameterText("step[Purge].isotherm_branch", "desorption");
  EXPECT_EQ(sim.Data().cycle.step_list_[1].isotherm_branch_, IsothermBranch::Desorption);
  std::string saved;
  saved = adsim::test::V1DeckText(sim.Data(), "simulation");
  const std::string text = Resaved(saved);
  EXPECT_NE(text.find("Isotherm_Branch"), std::string::npos);
  EXPECT_NE(text.find("Desorption_Parameters"), std::string::npos);
  UserData back;
  LoadDeckFlexible(back, text);
  EXPECT_EQ(back.cycle.step_list_[0].isotherm_branch_, IsothermBranch::Adsorption);
  EXPECT_EQ(back.cycle.step_list_[1].isotherm_branch_, IsothermBranch::Desorption);
  EXPECT_EQ(back.cycle.step_list_[1].id_, purge);
  const auto& params = back.adsorbent_directory.Get(a).adsorption_source_.desorption_params_;
  ASSERT_EQ(params.count(kWater), 1u);
  ASSERT_EQ(params.at(kWater).size(), kDesorption.size());
  for (const auto& [name, v] : kDesorption) EXPECT_EQ(params.at(kWater).at(name).Get(), v) << name;
  EXPECT_EQ(Resaved(text), text);
}

// The registry lists the branch of every step and the desorption values with
// the isotherm parameter's unit; the builder rejects an unknown name, keeps
// the values of names already listed, and an empty list removes the branch.
TEST(IsothermHysteresis, RegistryAndBuilder) {
  Simulation sim;
  const AdsorbentID a = BuildDeck(sim);
  const std::string head = "adsorbent[" + std::to_string(a) + "].desorption[Water].";
  EXPECT_EQ(sim.Parameters().Find(head + "q_sb"), nullptr);
  const Parameter* branch = sim.Parameters().Find("step[" + std::to_string(sim.Data().cycle.step_list_[0].id_) +
                                                  "].isotherm_branch");
  ASSERT_NE(branch, nullptr);
  EXPECT_EQ(branch->Info().choices, (std::vector<std::string>{"adsorption", "desorption"}));

  SetDesorption(sim, a);
  const Parameter* q_sb = sim.Parameters().Find(head + "q_sb");
  ASSERT_NE(q_sb, nullptr);
  EXPECT_EQ(q_sb->Info().unit, "mol/kg");
  EXPECT_DOUBLE_EQ(sim.GetParameter(head + "b0_3"), 7.311e-16);
  EXPECT_EQ(sim.Parameters().Find(head + "dU1"), nullptr);  // shared, not listed

  UserData& d = sim.Data();
  EXPECT_THROW(build::SetDesorptionParameters(d, a, kWater, {"nope"}), std::invalid_argument);
  build::SetDesorptionParameters(d, a, kWater, {"q_sb", "dU1"});
  sim.RefreshParameters();
  EXPECT_DOUBLE_EQ(sim.GetParameter(head + "q_sb"), 0.731);   // kept
  EXPECT_DOUBLE_EQ(sim.GetParameter(head + "dU1"), -97990.0);  // seeded from the adsorption branch
  EXPECT_EQ(sim.Parameters().Find(head + "q_sd"), nullptr);
  EXPECT_THROW(build::SetIsothermBranch(d, d.cycle.step_list_[0].id_, "up"), std::invalid_argument);

  // A kind switch drops the names the new kind does not have.
  build::SetIsotherm(d, a, "gab", {kWater});
  EXPECT_EQ(d.adsorbent_directory.Get(a).adsorption_source_.desorption_params_.count(kWater), 0u);
  build::SetIsotherm(d, a, "cubic_langmuir", {kWater});
  build::SetDesorptionParameters(d, a, kWater, {"q_sb"});
  build::SetDesorptionParameters(d, a, kWater, {});
  EXPECT_FALSE(d.adsorbent_directory.Get(a).adsorption_source_.HasDesorptionParameters());
}

// Deck checks: IAST has no branch switch, and a stale name is an error.
TEST(IsothermHysteresis, DeckChecks) {
  Simulation sim;
  const AdsorbentID a = BuildDeck(sim);
  SetDesorption(sim, a);
  UserData& d = sim.Data();
  const MixedAdsorbentLayer& layer = d.bed.layers_.layers_.front();
  auto errors = [&] {
    std::string all;
    for (const auto& i : CheckLayerComposition(layer, d.adsorbent_directory))
      if (i.severity == LayerCompositionIssue::Severity::Error) all += i.message + "\n";
    return all;
  };
  EXPECT_EQ(errors(), "");
  build::SetMixingRule(d, a, "iast");
  EXPECT_NE(errors().find("desorption-branch"), std::string::npos) << errors();
  build::SetMixingRule(d, a, "none");
  d.adsorbent_directory.Get(a).adsorption_source_.desorption_params_[kWater]["nope"].Get() = 1.0;
  EXPECT_NE(errors().find("'nope'"), std::string::npos) << errors();
}

// In a run: with the desorption branch on the purge step the run differs from
// the same deck without it; a desorption branch equal to the adsorption one
// reproduces the plain run bit for bit.
TEST(IsothermHysteresis, RunUsesTheBranchOfEachStep) {
  auto run = [](int mode) {
    Simulation sim;
    const AdsorbentID a = BuildDeck(sim);
    if (mode >= 1) {
      sim.SetParameterText("step[Purge].isotherm_branch", "desorption");
      build::SetDesorptionParameters(sim.Data(), a, kWater, Names());  // seeded = adsorption values
      sim.RefreshParameters();
    }
    if (mode == 2) SetDesorption(sim, a);
    std::string error;
    EXPECT_TRUE(sim.Check(error)) << error;
    const RunResult r = sim.Run(RunOptions{});
    EXPECT_TRUE(r.Ok()) << r.message;
    return sim.Series("adsorbed_concentration", kWater, SeriesLocation::Bottom).values;
  };
  const auto plain = run(0);
  const auto same = run(1);
  const auto hysteresis = run(2);
  ASSERT_FALSE(plain.empty());
  ASSERT_EQ(same.size(), plain.size());
  for (size_t i = 0; i < plain.size(); ++i) EXPECT_EQ(same[i], plain[i]) << i;
  bool differs = false;
  for (size_t i = 0; i < std::min(plain.size(), hysteresis.size()); ++i)
    differs = differs || hysteresis[i] != plain[i];
  EXPECT_TRUE(differs || hysteresis.size() != plain.size());
  for (double v : hysteresis) EXPECT_TRUE(std::isfinite(v));
}

}  // namespace adsim
