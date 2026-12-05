/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Editing the sorbent degradation block (objects/degradation.h): the registry
// leaves adsorbent[A].degradation[M].* and
// adsorbent[A].degradation.initial_activity[T], the deck-edit cascades, the
// component-removal cascade, the builder kind names and the deck view. Decks
// without a block list no degradation entry and show no degradation node.
//
// Worked case: oxidative degradation of an amine sorbent (Snackers et al.,
// RSC Sustainability 2026, doi:10.1039/d6su00583g): A = 1364.97 / (0.21 *
// 1.01325) 1/(s bar) = 6414.86 1/(s bar), E = 61500 J/mol, first order in O2.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <cereal/external/rapidjson/document.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/deck_view.h"
#include "adsim/objects/degradation.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

namespace rj = CEREAL_RAPIDJSON_NAMESPACE;

const std::string kCO2 = "CarbonDioxide";
const std::string kN2 = "Nitrogen";
const std::string kO2 = "Oxygen";

const std::filesystem::path kDecks = std::filesystem::current_path() / ".." / "examples" / "decks";

// Perez 2019 A (one adsorbent, 13X, with CO2 and N2) with oxygen added.
struct Deck {
  Simulation sim;
  AdsorbentID ads = 0;
  Deck() {
    sim.Load((kDecks / "Perez2019_A.json").string());
    std::string err;
    EXPECT_TRUE(AddComponentToDeck(sim.Data(), kO2, err)) << err;
    for (const auto& [id, a] : sim.Data().adsorbent_directory.GetAll()) ads = id;
    sim.RefreshParameters();
  }
  UserData& d() { return sim.Data(); }
  Degradation& deg() { return d().adsorbent_directory.Get(ads).degradation_; }
  std::string head(std::size_t m) const {
    return "adsorbent[" + std::to_string(ads) + "].degradation[" + std::to_string(m) + "].";
  }
};

// The worked case through the cascades and the registry.
std::size_t AddOxidative(Deck& k) {
  std::string err;
  std::size_t m = 0;
  EXPECT_TRUE(AddDegradationMechanism(k.d(), k.ads, "Oxidative", kCO2, ReactionRateType::PowerLaw, m, err)) << err;
  EXPECT_TRUE(SetDegradationOrder(k.d(), k.ads, m, kO2, 1.0, err)) << err;
  k.sim.RefreshParameters();
  k.sim.SetParameterText(k.head(m) + "rate.pre_exp_factor", "1364.97 / (0.21 * 1.01325)");
  k.sim.SetParameterText(k.head(m) + "rate.activation_energy", "61500");
  return m;
}

std::string View(UserData& d) {
  std::string err;
  d.EvaluateAllExpressions(err);
  return DeckView(d);
}

std::string Saved(UserData& d) {
  d.info.sim_version = 0;
  std::string out;
  SaveToString(d, out);
  return out;
}

// ---- registry --------------------------------------------------------------------

TEST(DegradationEditing, RegistryLeavesPathsAliasesAndTunable) {
  Deck k;
  const std::size_t m = AddOxidative(k);
  std::string err;
  ASSERT_TRUE(SetDegradationInitialActivity(k.d(), k.ads, kCO2, 0.9, err)) << err;
  ASSERT_TRUE(SetDegradationInitialActivity(k.d(), k.ads, "*", 0.95, err)) << err;
  k.sim.RefreshParameters();
  auto& reg = k.sim.Parameters();
  const std::string head = k.head(m);
  for (const char* leaf : {"basis", "activity_order", "rate.pre_exp_factor", "rate.activation_energy",
                           "rate.order[Oxygen]"})
    EXPECT_NE(reg.Find(head + leaf), nullptr) << head + leaf;

  const Parameter* a = reg.Find("adsorbent[13X].degradation[Oxidative].rate.pre_exp_factor");
  ASSERT_NE(a, nullptr);
  EXPECT_EQ(a->Path(), head + "rate.pre_exp_factor");
  EXPECT_EQ(a->Info().category, "degradation");
  EXPECT_EQ(a->Info().unit, "1/(s-bar^1)");
  EXPECT_FALSE(a->Info().unit_checked);
  EXPECT_NEAR(a->GetValue(), 6414.860244615982, 1e-9);
  // An expression is not tunable (the optimiser would overwrite the text).
  EXPECT_FALSE(a->Info().tunable);
  reg.Get(head + "rate.pre_exp_factor").SetValue(6414.86);
  k.sim.RefreshParameters();
  EXPECT_TRUE(reg.Get(head + "rate.pre_exp_factor").Info().tunable);
  EXPECT_TRUE(reg.Get(head + "rate.activation_energy").Info().tunable);
  EXPECT_FALSE(reg.Get(head + "rate.order[Oxygen]").Info().tunable);
  EXPECT_FALSE(reg.Get(head + "activity_order").Info().tunable);
  {
    std::vector<std::string> tunable;
    for (const Parameter* t : reg.Tunable())
      if (t->Info().category == "degradation") tunable.push_back(t->Path());
    EXPECT_EQ(tunable, (std::vector<std::string>{head + "rate.pre_exp_factor", head + "rate.activation_energy"}));
  }
  EXPECT_EQ(reg.Get(head + "basis").Info().choices, (std::vector<std::string>{"partial_pressure", "concentration"}));

  const std::string ia = "adsorbent[" + std::to_string(k.ads) + "].degradation.initial_activity[";
  EXPECT_DOUBLE_EQ(reg.Get(ia + "CarbonDioxide]").GetValue(), 0.9);
  EXPECT_DOUBLE_EQ(reg.Get("adsorbent[13X].degradation.initial_activity[*]").GetValue(), 0.95);
  EXPECT_EQ(reg.Get(ia + "*]").Info().name, "adsorbent initial activity");

  // Values set through the registry reach the model.
  reg.Get(head + "activity_order").SetValue(2.0);
  reg.Get(head + "rate.order[Oxygen]").SetValue(0.5);
  reg.Get(head + "rate.activation_energy").SetValue(60000.0);
  reg.Get(ia + "CarbonDioxide]").SetValue(0.8);
  reg.Get(head + "basis").SetValue(1.0);
  const DegradationMechanism& mech = *k.deg().Find(m);
  const auto& rate = dynamic_cast<const PowerLawRate&>(*mech.rate_);
  EXPECT_DOUBLE_EQ(mech.activity_order_.Get(), 2.0);
  EXPECT_DOUBLE_EQ(rate.order_.at(kO2).Get(), 0.5);
  EXPECT_DOUBLE_EQ(rate.activation_energy_.Get(), 60000.0);
  EXPECT_DOUBLE_EQ(k.deg().InitialActivity(kCO2), 0.8);
  EXPECT_EQ(mech.basis_, RateBasis::Concentration);
  k.sim.RefreshParameters();
  EXPECT_EQ(reg.Get(head + "rate.pre_exp_factor").Info().unit, "1/(s-(mol/m3)^0.5)");
}

TEST(DegradationEditing, RegistryRoundTripsThroughASave) {
  Deck k;
  const std::size_t m = AddOxidative(k);
  std::string err;
  ASSERT_TRUE(SetDegradationInitialActivity(k.d(), k.ads, kCO2, 0.9, err)) << err;
  k.sim.RefreshParameters();
  std::map<std::string, std::string> before;
  for (const auto& p : k.sim.Parameters().All())
    if (p.Info().category == "degradation") before[p.Path()] = p.GetText();
  EXPECT_EQ(before.size(), 6u);  // basis, activity order, A, E, order[O2], initial activity
  EXPECT_EQ(before.at(k.head(m) + "rate.pre_exp_factor"), "1364.97 / (0.21 * 1.01325)");

  const std::string saved = Saved(k.d());
  Simulation again;
  again.LoadJson(saved);
  std::map<std::string, std::string> after;
  for (const auto& p : again.Parameters().All())
    if (p.Info().category == "degradation") after[p.Path()] = p.GetText();
  EXPECT_EQ(after, before);
  // The block is written as it was read.
  EXPECT_EQ(again.Data().adsorbent_directory.Get(k.ads).degradation_.mechanisms_.size(), 1u);
}

TEST(DegradationEditing, RegistryLeavesOfTheOtherKinds) {
  Deck k;
  std::string err;
  std::size_t lhhw = 0, expr = 0;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "Site", "*", ReactionRateType::Lhhw, lhhw, err)) << err;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "Formula", kCO2, ReactionRateType::Expression, expr, err)) << err;
  size_t j = 0;
  ASSERT_TRUE(AddDegradationAdsorptionTerm(k.d(), k.ads, lhhw, 1, j, err)) << err;
  EXPECT_EQ(j, 1u);
  k.sim.RefreshParameters();
  auto& reg = k.sim.Parameters();
  const std::string h = k.head(lhhw);
  for (const char* leaf : {"rate.pre_exp_factor", "rate.activation_energy", "rate.denominator[1].exponent",
                           "rate.denominator[1].adsorption[1].pre_exp_factor",
                           "rate.denominator[1].adsorption[1].energy",
                           "rate.denominator[1].adsorption[1].exponent[Oxygen]"})
    EXPECT_NE(reg.Find(h + leaf), nullptr) << leaf;
  // Irreversible: no equilibrium constant and no switch.
  for (const char* leaf : {"rate.equilibrium_pre_exp_factor", "rate.equilibrium_energy", "rate.reversible"})
    EXPECT_EQ(reg.Find(h + leaf), nullptr) << leaf;
  const Parameter& e = reg.Get(k.head(expr) + "rate.expression");
  EXPECT_EQ(e.Info().unit, "1/s");
  k.sim.SetParameterText(k.head(expr) + "rate.expression", "1e-6 * y_Oxygen * a");
  k.sim.SetParameterText(k.head(expr) + "activity_order", "0");
  EXPECT_EQ(dynamic_cast<const ExpressionRate&>(*k.deg().Find(expr)->rate_).expression_.GetExpr(),
            "1e-6 * y_Oxygen * a");
  EXPECT_EQ(reg.Find(k.head(expr) + "rate.pre_exp_factor"), nullptr);
}

// An example deck lists degradation entries (registry category, paths, the
// deck-view node) if and only if one of its adsorbents has a block.
TEST(DegradationEditing, ExampleDecksListDegradationEntriesOnlyWithABlock) {
  for (const auto& entry : std::filesystem::directory_iterator(kDecks)) {
    if (entry.path().extension() != ".json") continue;
    Simulation sim;
    sim.Load(entry.path().string());
    bool block = false;
    for (const auto& [id, ads] : sim.Data().adsorbent_directory.GetAll()) block = block || !ads.degradation_.Empty();
    bool category = false, paths = false;
    for (const auto& p : sim.Parameters().All()) {
      category = category || p.Info().category == "degradation";
      paths = paths || p.Path().find(".degradation") != std::string::npos;
    }
    const bool node = DeckView(sim.Data()).find("\"degradation\"") != std::string::npos;
    EXPECT_EQ(category, block) << entry.path();
    EXPECT_EQ(paths, block) << entry.path();
    EXPECT_EQ(node, block) << entry.path();
  }
}

// ---- edit cascades ------------------------------------------------------------------

TEST(DegradationEditing, AddRemoveRenameAndIds) {
  Deck k;
  std::string err;
  std::size_t a = 0, b = 0, c = 0;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "", "*", ReactionRateType::PowerLaw, a, err)) << err;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "Mechanism 1", kCO2, ReactionRateType::PowerLaw, b, err));
  EXPECT_EQ(a, 1u);
  EXPECT_EQ(b, 2u);
  EXPECT_EQ(k.deg().Find(a)->name_, "Mechanism 1");
  EXPECT_NE(k.deg().Find(b)->name_, "Mechanism 1");  // made unique
  EXPECT_EQ(k.deg().Find(b)->target_, kCO2);
  EXPECT_DOUBLE_EQ(k.deg().Find(a)->activity_order_.Get(), 1.0);

  EXPECT_FALSE(RenameDegradationMechanism(k.d(), k.ads, b, "Mechanism 1", err));
  EXPECT_NE(err.find("already has a degradation mechanism named 'Mechanism 1'"), std::string::npos) << err;
  EXPECT_FALSE(RenameDegradationMechanism(k.d(), k.ads, b, "", err));
  ASSERT_TRUE(RenameDegradationMechanism(k.d(), k.ads, b, "Thermal", err)) << err;
  EXPECT_EQ(k.deg().Find(b)->name_, "Thermal");
  ASSERT_TRUE(RenameDegradationMechanism(k.d(), k.ads, b, "Thermal", err));

  ASSERT_TRUE(RemoveDegradationMechanism(k.d(), k.ads, a, err)) << err;
  EXPECT_EQ(k.deg().mechanisms_.size(), 1u);
  EXPECT_FALSE(RemoveDegradationMechanism(k.d(), k.ads, a, err));
  EXPECT_NE(err.find("no degradation mechanism with ID 1"), std::string::npos) << err;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "Again", "*", ReactionRateType::PowerLaw, c, err));
  EXPECT_EQ(c, 3u);  // the highest ID + 1

  // Unknown adsorbent, bad target, refused kind.
  EXPECT_FALSE(AddDegradationMechanism(k.d(), 99, "X", "*", ReactionRateType::PowerLaw, c, err));
  EXPECT_NE(err.find("no adsorbent with ID 99"), std::string::npos) << err;
  EXPECT_FALSE(AddDegradationMechanism(k.d(), k.ads, "X", "Methane", ReactionRateType::PowerLaw, c, err));
  EXPECT_NE(err.find("'Methane' is not a component of this deck"), std::string::npos) << err;
  EXPECT_FALSE(AddDegradationMechanism(k.d(), k.ads, "X", "*", ReactionRateType::ReversiblePowerLaw, c, err));
  EXPECT_NE(err.find("reversible_power_law cannot describe degradation"), std::string::npos) << err;
  EXPECT_EQ(k.deg().mechanisms_.size(), 2u);
}

TEST(DegradationEditing, TargetsAndInitialActivities) {
  Deck k;
  std::string err;
  std::size_t m = 0;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "M", "*", ReactionRateType::PowerLaw, m, err));
  ASSERT_TRUE(SetDegradationTarget(k.d(), k.ads, m, kN2, err)) << err;
  EXPECT_EQ(k.deg().Find(m)->target_, kN2);
  ASSERT_TRUE(SetDegradationTarget(k.d(), k.ads, m, "*", err)) << err;
  EXPECT_EQ(k.deg().Find(m)->target_, "*");
  EXPECT_FALSE(SetDegradationTarget(k.d(), k.ads, m, "Water", err));
  EXPECT_EQ(k.deg().Find(m)->target_, "*");
  EXPECT_FALSE(SetDegradationInitialActivity(k.d(), k.ads, "Water", 0.5, err));
  EXPECT_FALSE(SetDegradationInitialActivity(k.d(), k.ads, kCO2, 0.0, err));
  EXPECT_NE(err.find("(0, 1]"), std::string::npos) << err;
  EXPECT_FALSE(SetDegradationInitialActivity(k.d(), k.ads, kCO2, 1.5, err));
  ASSERT_TRUE(SetDegradationInitialActivity(k.d(), k.ads, kCO2, 1.0, err)) << err;
  ASSERT_TRUE(SetDegradationInitialActivity(k.d(), k.ads, kCO2, 0.7, err)) << err;
  EXPECT_DOUBLE_EQ(k.deg().InitialActivity(kCO2), 0.7);
  ASSERT_TRUE(RemoveDegradationInitialActivity(k.d(), k.ads, kCO2, err));
  EXPECT_TRUE(k.deg().initial_activity_.empty());
  ASSERT_TRUE(RemoveDegradationInitialActivity(k.d(), k.ads, kCO2, err));  // absent: no change
}

TEST(DegradationEditing, KindSwitchKeepsTheSharedValues) {
  Deck k;
  const std::size_t m = AddOxidative(k);
  std::string err;
  ASSERT_TRUE(SetDegradationRateKind(k.d(), k.ads, m, ReactionRateType::Lhhw, err)) << err;
  auto* l = dynamic_cast<LhhwRate*>(k.deg().Find(m)->rate_.get());
  ASSERT_NE(l, nullptr);
  EXPECT_FALSE(l->reversible_);
  EXPECT_EQ(l->pre_exp_factor_.GetExpr(), "1364.97 / (0.21 * 1.01325)");
  EXPECT_DOUBLE_EQ(l->activation_energy_.Get(), 61500.0);
  EXPECT_DOUBLE_EQ(l->order_.at(kO2).Get(), 1.0);

  // LHHW structure, then back to lhhw from another kind keeps nothing of it.
  size_t kk = 0, j = 0;
  ASSERT_TRUE(AddDegradationDenominator(k.d(), k.ads, m, kk, err)) << err;
  EXPECT_EQ(kk, 2u);
  ASSERT_TRUE(AddDegradationAdsorptionTerm(k.d(), k.ads, m, 2, j, err)) << err;
  EXPECT_EQ(l->denominators_[1].adsorption_[0].exponent_.size(), k.d().fluid.components_.size());
  EXPECT_FALSE(AddDegradationAdsorptionTerm(k.d(), k.ads, m, 3, j, err));
  EXPECT_NE(err.find("has no denominator 3 (it has 2)"), std::string::npos) << err;
  EXPECT_FALSE(RemoveDegradationAdsorptionTerm(k.d(), k.ads, m, 2, 2, err));
  ASSERT_TRUE(RemoveDegradationAdsorptionTerm(k.d(), k.ads, m, 2, 1, err)) << err;
  ASSERT_TRUE(RemoveDegradationDenominator(k.d(), k.ads, m, 2, err)) << err;
  EXPECT_FALSE(RemoveDegradationDenominator(k.d(), k.ads, m, 1, err));
  EXPECT_NE(err.find("keeps at least one denominator"), std::string::npos) << err;

  ASSERT_TRUE(SetDegradationRateKind(k.d(), k.ads, m, ReactionRateType::PowerLaw, err)) << err;
  auto* p = dynamic_cast<PowerLawRate*>(k.deg().Find(m)->rate_.get());
  ASSERT_NE(p, nullptr);
  EXPECT_DOUBLE_EQ(p->order_.at(kO2).Get(), 1.0);
  EXPECT_FALSE(AddDegradationDenominator(k.d(), k.ads, m, kk, err));
  EXPECT_NE(err.find("does not use the lhhw rate kind"), std::string::npos) << err;

  EXPECT_FALSE(SetDegradationRateKind(k.d(), k.ads, m, ReactionRateType::ReversiblePowerLaw, err));
  ASSERT_TRUE(SetDegradationRateKind(k.d(), k.ads, m, ReactionRateType::Expression, err)) << err;
  EXPECT_FALSE(SetDegradationOrder(k.d(), k.ads, m, kO2, 1.0, err));
  EXPECT_NE(err.find("has no orders"), std::string::npos) << err;
}

TEST(DegradationEditing, Orders) {
  Deck k;
  std::string err;
  std::size_t m = 0;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "M", kCO2, ReactionRateType::PowerLaw, m, err));
  auto& orders = dynamic_cast<PowerLawRate&>(*k.deg().Find(m)->rate_).order_;
  EXPECT_TRUE(orders.empty());
  ASSERT_TRUE(SetDegradationOrder(k.d(), k.ads, m, kO2, 1.0, err)) << err;
  ASSERT_TRUE(SetDegradationOrder(k.d(), k.ads, m, kO2, 2.0, err)) << err;
  EXPECT_DOUBLE_EQ(orders.at(kO2).Get(), 2.0);
  // A gas the deck does not have is accepted (the checks report it); an
  // adsorbed species is not.
  ASSERT_TRUE(SetDegradationOrder(k.d(), k.ads, m, "Methane", 1.0, err)) << err;
  EXPECT_DOUBLE_EQ(orders.at("Methane").Get(), 1.0);
  ASSERT_TRUE(RemoveDegradationOrder(k.d(), k.ads, m, "Methane", err));
  EXPECT_FALSE(SetDegradationOrder(k.d(), k.ads, m, "CarbonDioxide*", 1.0, err));
  EXPECT_FALSE(SetDegradationOrder(k.d(), k.ads, m, kO2, std::nan(""), err));
  ASSERT_TRUE(RemoveDegradationOrder(k.d(), k.ads, m, kO2, err));
  EXPECT_TRUE(orders.empty());
}

TEST(DegradationEditing, RemoveComponentCascade) {
  Deck k;
  const std::size_t ox = AddOxidative(k);
  std::string err;
  std::size_t on_o2 = 0, site = 0, all = 0;
  // Oxygen has an (inert) isotherm entry, so it can be a target.
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "On O2", kO2, ReactionRateType::PowerLaw, on_o2, err)) << err;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "Site", "*", ReactionRateType::Lhhw, site, err)) << err;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "All", "*", ReactionRateType::PowerLaw, all, err)) << err;
  size_t j = 0;
  ASSERT_TRUE(AddDegradationAdsorptionTerm(k.d(), k.ads, site, 1, j, err));
  ASSERT_TRUE(SetDegradationOrder(k.d(), k.ads, site, kO2, 1.0, err));
  ASSERT_TRUE(SetDegradationInitialActivity(k.d(), k.ads, kO2, 0.5, err));
  ASSERT_TRUE(SetDegradationInitialActivity(k.d(), k.ads, kCO2, 0.9, err));

  ASSERT_TRUE(RemoveComponentFromDeck(k.d(), kO2, err)) << err;
  Degradation& deg = k.deg();
  EXPECT_EQ(deg.Find(on_o2), nullptr);
  ASSERT_NE(deg.Find(ox), nullptr);
  ASSERT_NE(deg.Find(all), nullptr);
  EXPECT_TRUE(dynamic_cast<PowerLawRate&>(*deg.Find(ox)->rate_).order_.empty());
  auto& l = dynamic_cast<LhhwRate&>(*deg.Find(site)->rate_);
  EXPECT_TRUE(l.order_.empty());
  EXPECT_EQ(l.denominators_[0].adsorption_[0].exponent_.count(kO2), 0u);
  EXPECT_EQ(deg.initial_activity_.count(kO2), 0u);
  EXPECT_DOUBLE_EQ(deg.InitialActivity(kCO2), 0.9);
  k.sim.RefreshParameters();
  for (const auto& p : k.sim.Parameters().All()) EXPECT_EQ(p.Path().find("Oxygen"), std::string::npos) << p.Path();

  // A mechanism that targets the removed component goes with it.
  ASSERT_TRUE(RemoveComponentFromDeck(k.d(), kCO2, err)) << err;
  EXPECT_EQ(deg.Find(ox), nullptr);
  EXPECT_TRUE(deg.initial_activity_.empty());
  EXPECT_EQ(deg.mechanisms_.size(), 2u);
}

TEST(DegradationEditing, AdsorbentRemovalTakesItsBlock) {
  Deck k;
  AddOxidative(k);
  std::string err;
  const AdsorbentID other = AddAdsorbentToDeck(k.d(), "Spare");
  // Renaming the adsorbent keeps its block; the alias follows the name.
  k.d().adsorbent_directory.Get(k.ads).name_ = "Renamed";
  k.sim.RefreshParameters();
  EXPECT_NE(k.sim.Parameters().Find("adsorbent[Renamed].degradation[Oxidative].rate.activation_energy"), nullptr);
  ASSERT_TRUE(RemoveAdsorbentFromDeck(k.d(), k.ads, err)) << err;
  k.sim.RefreshParameters();
  for (const auto& p : k.sim.Parameters().All()) EXPECT_NE(p.Info().category, "degradation") << p.Path();
  EXPECT_TRUE(k.d().adsorbent_directory.Get(other).degradation_.Empty());
}

// ---- builder ---------------------------------------------------------------------------

TEST(DegradationEditing, BuilderKindNames) {
  Deck k;
  EXPECT_EQ(build::DegradationRateKinds(), (std::vector<std::string>{"power_law", "lhhw", "expression"}));
  // The same names as the reaction rate kinds.
  for (const auto& kind : build::DegradationRateKinds()) {
    const auto all = build::ReactionRateKinds();
    EXPECT_NE(std::find(all.begin(), all.end(), kind), all.end()) << kind;
  }
  const std::size_t m = build::AddDegradationMechanism(k.d(), k.ads, "Oxidative", kCO2, "power_law");
  build::SetDegradationOrders(k.d(), k.ads, m, {{kO2, 1.0}});
  build::SetInitialActivity(k.d(), k.ads, kCO2, 0.9);
  EXPECT_DOUBLE_EQ(dynamic_cast<PowerLawRate&>(*k.deg().Find(m)->rate_).order_.at(kO2).Get(), 1.0);
  build::SetDegradationOrders(k.d(), k.ads, m, {{kN2, 0.5}});
  EXPECT_EQ(dynamic_cast<PowerLawRate&>(*k.deg().Find(m)->rate_).order_.size(), 1u);
  build::SetDegradationKind(k.d(), k.ads, m, "lhhw");
  EXPECT_EQ(k.deg().Find(m)->rate_->GetType(), ReactionRateType::Lhhw);
  build::SetDegradationTarget(k.d(), k.ads, m, "*");
  EXPECT_EQ(k.deg().Find(m)->target_, "*");

  auto message = [](auto fn) {
    try {
      fn();
    } catch (const std::invalid_argument& e) {
      return std::string(e.what());
    }
    return std::string();
  };
  const std::string bad = message([&] { build::AddDegradationMechanism(k.d(), k.ads, "X", "*", "reversible_power_law"); });
  EXPECT_NE(bad.find("power_law"), std::string::npos) << bad;
  EXPECT_NE(bad.find("expression"), std::string::npos) << bad;
  EXPECT_NE(message([&] { build::SetInitialActivity(k.d(), k.ads, kCO2, 2.0); }).find("(0, 1]"), std::string::npos);
  EXPECT_NE(message([&] { build::SetDegradationOrders(k.d(), k.ads, m, {{"CarbonDioxide*", 1.0}}); }), "");
  build::RemoveDegradationMechanism(k.d(), k.ads, m);
  EXPECT_TRUE(k.deg().mechanisms_.empty());
  EXPECT_NE(message([&] { build::RemoveDegradationMechanism(k.d(), k.ads, m); }), "");
}

// ---- deck view -------------------------------------------------------------------------

TEST(DegradationEditing, DeckViewShowsTheBlock) {
  Deck k;
  const std::string plain_view = View(k.d());
  const std::string plain_save = Saved(k.d());
  const std::size_t m = AddOxidative(k);
  std::string err;
  std::size_t lhhw = 0;
  ASSERT_TRUE(AddDegradationMechanism(k.d(), k.ads, "Site", "*", ReactionRateType::Lhhw, lhhw, err));
  size_t j = 0;
  ASSERT_TRUE(AddDegradationAdsorptionTerm(k.d(), k.ads, lhhw, 1, j, err));
  ASSERT_TRUE(SetDegradationInitialActivity(k.d(), k.ads, kCO2, 0.9, err));

  rj::Document v;
  v.Parse(View(k.d()).c_str());
  ASSERT_FALSE(v.HasParseError());
  ASSERT_FALSE(v.HasMember("other") && v["other"].IsArray() && v["other"].Size() > 0);
  const auto& ads = v["adsorbents"][0];
  ASSERT_TRUE(ads.HasMember("degradation"));
  const auto& block = ads["degradation"];
  ASSERT_EQ(block["mechanisms"].Size(), 2u);
  const auto& ox = block["mechanisms"][0];
  EXPECT_EQ(ox["id"].GetInt(), static_cast<int>(m));
  EXPECT_STREQ(ox["name"].GetString(), "Oxidative");
  EXPECT_STREQ(ox["target"].GetString(), "CarbonDioxide");
  EXPECT_STREQ(ox["kind"].GetString(), "power_law");
  EXPECT_STREQ(ox["basis"].GetString(), "partial_pressure");
  EXPECT_EQ(ox["denominators"].Size(), 0u);
  std::vector<std::string> paths;
  for (const auto& p : ox["values"].GetArray()) paths.emplace_back(p["path"].GetString());
  EXPECT_EQ(paths.size(), 5u);
  EXPECT_NE(std::find(paths.begin(), paths.end(), k.head(m) + "rate.pre_exp_factor"), paths.end());
  const auto& site = block["mechanisms"][1];
  EXPECT_STREQ(site["target"].GetString(), "*");
  EXPECT_STREQ(site["kind"].GetString(), "lhhw");
  ASSERT_EQ(site["denominators"].Size(), 1u);
  EXPECT_EQ(site["denominators"][0]["values"].Size(), 1u);
  ASSERT_EQ(site["denominators"][0]["terms"].Size(), 1u);
  EXPECT_GT(site["denominators"][0]["terms"][0]["values"].Size(), 2u);
  ASSERT_EQ(block["initial_activity"].Size(), 1u);
  EXPECT_STREQ(block["initial_activity"][0]["path"].GetString(),
               ("adsorbent[" + std::to_string(k.ads) + "].degradation.initial_activity[CarbonDioxide]").c_str());
  // No degradation entry is left in the adsorbent's own values.
  for (const auto& p : ads["values"].GetArray())
    EXPECT_EQ(std::string(p["path"].GetString()).find("degradation"), std::string::npos);

  // The schema names the node and the kinds.
  rj::Document schema;
  schema.Parse(DeckViewSchema().c_str());
  ASSERT_FALSE(schema.HasParseError());
  const auto& kinds = schema["definitions"]["DegradationMechanism"]["properties"]["kind"]["enum"];
  ASSERT_EQ(kinds.Size(), 3u);
  EXPECT_STREQ(kinds[1].GetString(), "lhhw");
  EXPECT_TRUE(schema["definitions"]["Adsorbent"]["properties"].HasMember("degradation"));

  // Removing everything gives the deck (and its view) back, byte for byte.
  ASSERT_TRUE(RemoveDegradationMechanism(k.d(), k.ads, m, err));
  ASSERT_TRUE(RemoveDegradationMechanism(k.d(), k.ads, lhhw, err));
  ASSERT_TRUE(RemoveDegradationInitialActivity(k.d(), k.ads, kCO2, err));
  EXPECT_EQ(View(k.d()), plain_view);
  EXPECT_EQ(Saved(k.d()), plain_save);
}

// A library-style mechanism on a deck without its gas: an Oxygen order on a
// deck with no Oxygen (target CarbonDioxide, an initial activity). It is
// accepted, listed, shown and saved; the deck checks report it.
TEST(DegradationEditing, OrderOnAGasTheDeckDoesNotHave) {
  Simulation sim;
  sim.Load((kDecks / "Perez2019_A.json").string());
  UserData& d = sim.Data();
  AdsorbentID ads = 0;
  for (const auto& [id, a] : d.adsorbent_directory.GetAll()) ads = id;
  std::string err;
  std::size_t m = 0;
  ASSERT_TRUE(AddDegradationMechanism(d, ads, "Oxidative", kCO2, ReactionRateType::PowerLaw, m, err)) << err;
  ASSERT_TRUE(SetDegradationOrder(d, ads, m, kO2, 1.0, err)) << err;
  ASSERT_TRUE(SetDegradationInitialActivity(d, ads, kCO2, 0.9, err)) << err;
  sim.RefreshParameters();
  const std::string head = "adsorbent[" + std::to_string(ads) + "].degradation[" + std::to_string(m) + "].";
  sim.SetParameterText(head + "rate.pre_exp_factor", "1364.97 / (0.21 * 1.01325)");
  ASSERT_NE(sim.Parameters().Find(head + "rate.order[Oxygen]"), nullptr);

  std::map<std::string, std::string> before;
  for (const auto& p : sim.Parameters().All())
    if (p.Info().category == "degradation") before[p.Path()] = p.GetText();
  Simulation again;
  again.LoadJson(Saved(d));
  std::map<std::string, std::string> after;
  for (const auto& p : again.Parameters().All())
    if (p.Info().category == "degradation") after[p.Path()] = p.GetText();
  EXPECT_EQ(after, before);

  rj::Document v;
  v.Parse(View(d).c_str());
  ASSERT_FALSE(v.HasParseError());
  const auto& mech = v["adsorbents"][0]["degradation"]["mechanisms"][0];
  EXPECT_STREQ(mech["target"].GetString(), "CarbonDioxide");
  bool order = false;
  for (const auto& p : mech["values"].GetArray()) order = order || std::string(p["path"].GetString()) == head + "rate.order[Oxygen]";
  EXPECT_TRUE(order);
}

}  // namespace
}  // namespace adsim
