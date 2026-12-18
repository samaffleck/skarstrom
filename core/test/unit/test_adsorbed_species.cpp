/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Adsorbed species in reactions (adsim/objects/reaction.h): species keys
// "<C>*", the coverage theta = q / q_ref as the activity of the rate kinds
// (hand values, the clip and the floor, MinExponent), the expression names
// q_<C>, theta_<C> and theta_free, the deck format (round trip; older
// reaction sources load without capacities), the registry entries, the
// checks and warnings, and the edit cascades (capacities seeded and pruned,
// Thiele refused, component removal refused).

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <cereal/archives/json.hpp>
#include <cereal/external/rapidjson/document.h>

#include "adsim/equations/reaction_kinds.h"
#include "adsim/math/constants.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_view.h"
#include "adsim/objects/reaction.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/simulation.h"
#include "adsim/solver/deck_warnings.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

constexpr double R = constants::kIdealGasConstant;
const std::string CO2 = "CarbonDioxide", H2O = "Water", H2 = "Hydrogen", CH4 = "Methane", N2 = "Nitrogen";
const std::string CO2s = "CarbonDioxide*", H2Os = "Water*";

std::string ThrowMessage(const std::function<void()>& f) {
  try {
    f();
  } catch (const std::exception& e) {
    return e.what();
  }
  return "";
}

// ---- species keys ---------------------------------------------------------------

TEST(AdsorbedSpecies, KeysSplitAndJoin) {
  EXPECT_EQ(AdsorbedKey(CO2), CO2s);
  EXPECT_TRUE(IsAdsorbedKey(CO2s));
  EXPECT_FALSE(IsAdsorbedKey(CO2));
  EXPECT_EQ(SplitSpeciesKey(CO2s), std::make_pair(CO2, Phase::Adsorbed));
  EXPECT_EQ(SplitSpeciesKey(CO2), std::make_pair(CO2, Phase::Gas));
  EXPECT_EQ(SpeciesKey(CO2, Phase::Adsorbed), CO2s);
  EXPECT_EQ(SpeciesKey(CO2, Phase::Gas), CO2);
}

TEST(AdsorbedSpecies, FluidRefusesAStarredComponent) {
  Fluid f;
  EXPECT_NE(ThrowMessage([&] { f.AddComponent(CO2s); }).find("adsorbed species"), std::string::npos);
  UserData d;
  std::string err;
  EXPECT_FALSE(AddComponentToDeck(d, CO2s, err));
  EXPECT_NE(err.find("adsorbed species"), std::string::npos) << err;
}

// ---- rate kinds -----------------------------------------------------------------

struct Surface {
  std::map<std::string, double> y{{CO2, 0.2}, {H2, 0.5}};
  std::map<std::string, double> q{{CO2, 0.6}, {H2O, 0.2}};
  std::map<std::string, double> theta{{CO2, 0.3}, {H2O, 0.1}};
  ReactionState State(double T = 500.0, double P = 2e5) {
    ReactionState s;
    s.T = T;
    s.P = P;
    s.y = &y;
    s.q = &q;
    s.theta = &theta;
    s.theta_free = 0.6;
    return s;
  }
};

TEST(AdsorbedSpecies, PowerLawReadsTheCoverageOnEitherBasis) {
  // CO2* + 4 H2 -> CH4 + 2 H2O (a surface Sabatier step), r = k theta_CO2 p_H2^0.5.
  Reaction r("Sabatier*", 1);
  r.SetStoichiometry({{CO2s, -1}, {H2, -4}, {CH4, 1}, {H2O, 2}});
  r.SetRateType(ReactionRateType::PowerLaw);
  auto& p = dynamic_cast<PowerLawRate&>(*r.rate_);
  EXPECT_DOUBLE_EQ(p.order_.at(CO2s).Get(), 1.0);  // the default order -nu
  p.order_.at(H2) = 0.5;
  p.pre_exp_factor_ = 2.0;
  p.activation_energy_ = 1e4;
  Surface s;
  const double k = 2.0 * std::exp(-1e4 / (R * 500.0));
  const double pH2 = 0.5 * 2e5 * 1e-5;  // [bar]
  EXPECT_NEAR(r.IntrinsicRate(s.State()), k * 0.3 * std::sqrt(pH2), 1e-15);
  // The concentration basis changes the gas activity only.
  r.basis_ = RateBasis::Concentration;
  const double cH2 = 0.5 * 2e5 / (R * 500.0);
  EXPECT_NEAR(r.IntrinsicRate(s.State()), k * 0.3 * std::sqrt(cH2), 1e-12);
  // A clipped (negative) coverage gives 0; a negative order floors it.
  s.theta[CO2] = -1e-3;
  EXPECT_EQ(r.IntrinsicRate(s.State()), 0.0);
  p.order_.at(CO2s) = -1.0;
  EXPECT_NEAR(r.IntrinsicRate(s.State()), k * std::sqrt(cH2) / kMinCoverage, 1e-12 * k * std::sqrt(cH2) / kMinCoverage);
  // An absent coverage counts as 0.
  p.order_.at(CO2s) = 1.0;
  s.theta.erase(CO2);
  EXPECT_EQ(r.IntrinsicRate(s.State()), 0.0);

  // MinExponent of the adsorbed species, and the gas one is separate.
  p.order_.at(CO2s) = 0.5;
  EXPECT_DOUBLE_EQ(p.MinExponent(CO2s, r.nu_), 0.5);
  EXPECT_TRUE(std::isinf(p.MinExponent(CO2, r.nu_)));
  EXPECT_TRUE(r.UsesSpecies(CO2s));
  EXPECT_FALSE(r.UsesSpecies(CO2));
  EXPECT_TRUE(r.UsesComponent(CO2));
  EXPECT_TRUE(r.HasAdsorbedSpecies());
  EXPECT_EQ(r.AdsorbedComponents(), std::vector<std::string>{CO2});
}

TEST(AdsorbedSpecies, ReversibleAndLhhwReadTheCoverage) {
  // H2O <-> H2O*: r = k (p_H2O - theta_H2O / K).
  Reaction r("Water uptake", 1);
  r.SetStoichiometry({{H2O, -1}, {H2Os, 1}});
  r.SetRateType(ReactionRateType::ReversiblePowerLaw);
  auto& rv = dynamic_cast<ReversiblePowerLawRate&>(*r.rate_);
  rv.pre_exp_factor_ = 3.0;
  rv.equilibrium_pre_exp_factor_ = 4.0;
  std::map<std::string, double> y{{H2O, 0.1}}, q{{H2O, 0.4}}, theta{{H2O, 0.2}};
  ReactionState s;
  s.T = 400.0;
  s.P = 1e5;
  s.y = &y;
  s.q = &q;
  s.theta = &theta;
  const double pH2O = 0.1;  // bar
  EXPECT_NEAR(r.IntrinsicRate(s), 3.0 * (pH2O - 0.2 / 4.0), 1e-14);
  EXPECT_DOUBLE_EQ(rv.MinExponent(H2Os, r.nu_), 1.0);  // the reverse monomial's n + nu = 0 + 1

  // LHHW with a coverage in the denominator: r = k p_H2O / (1 + K theta_H2O)^2.
  r.SetRateType(ReactionRateType::Lhhw);
  auto& l = dynamic_cast<LhhwRate&>(*r.rate_);
  l.reversible_ = false;
  l.pre_exp_factor_ = 3.0;
  LhhwAdsorptionTerm term;
  term.pre_exp_factor_ = 5.0;
  term.exponent_[H2Os] = 1.0;
  l.denominators_[0].adsorption_.push_back(std::move(term));
  l.denominators_[0].exponent_ = 2.0;
  EXPECT_NEAR(r.IntrinsicRate(s), 3.0 * pH2O / std::pow(1.0 + 5.0 * 0.2, 2.0), 1e-14);
  EXPECT_DOUBLE_EQ(l.MinExponent(H2Os, r.nu_), 1.0);
}

TEST(AdsorbedSpecies, ExpressionBindsLoadingCoverageAndFreeCoverage) {
  // CO2 -> CO2*: r = k c_CO2 theta_free, the literature uptake.
  Reaction r("Uptake", 1);
  r.SetStoichiometry({{CO2, -1}, {CO2s, 1}});
  r.SetRateType(ReactionRateType::Expression);
  auto& e = dynamic_cast<ExpressionRate&>(*r.rate_);
  e.expression_.SetExpr("2 * c_CarbonDioxide * theta_free + q_CarbonDioxide + 10 * theta_Water");
  Surface s;
  const ReactionState st = s.State();
  const double c = 0.2 * 2e5 / (R * 500.0);
  EXPECT_NEAR(r.IntrinsicRate(st), 2.0 * c * 0.6 + 0.6 + 10.0 * 0.1, 1e-12);
  EXPECT_TRUE(e.UsesFreeCoverage());
  EXPECT_EQ(e.AdsorbedNames(), (std::vector<std::string>{CO2, H2O}));
  EXPECT_TRUE(r.UsesSpecies(CO2s));
  EXPECT_TRUE(r.UsesSpecies(H2Os));  // theta_Water
  EXPECT_DOUBLE_EQ(e.MinExponent(CO2s, r.nu_), 1.0);
  // The expression's names do not seed a capacity: only the stoichiometry does.
  EXPECT_EQ(r.AdsorbedComponents(), std::vector<std::string>{CO2});
  EXPECT_TRUE(e.expression_.UsesStateVariables());

  // A user variable named like a binding wins.
  UserVariableRegistry vars;
  UserVariable qv;
  qv.name = "q_CarbonDioxide";
  qv.value = 7.0;
  vars.Add(qv);
  ReactionState with_vars = st;
  with_vars.registry = &vars;
  EXPECT_NEAR(r.IntrinsicRate(with_vars), 2.0 * c * 0.6 + 7.0 + 10.0 * 0.1, 1e-12);

  // q_ and theta_ are bound only for the solid's adsorbed species: without a
  // surface the formula does not parse.
  ReactionState gas_only = st;
  gas_only.q = nullptr;
  gas_only.theta = nullptr;
  r.IntrinsicRate(gas_only);
  EXPECT_FALSE(e.expression_.LastError().empty());

  // Outside a run the placeholder binds the solid's species so it parses.
  EvalContext ctx;
  r.EvaluateExpressions(ctx, {CO2, H2O});
  EXPECT_TRUE(e.expression_.LastError().empty()) << e.expression_.LastError();
}

TEST(AdsorbedSpecies, HeatOfReactionTakesTheAdsorbedPhaseHeatCapacity) {
  Reaction r("Uptake", 1);
  r.SetStoichiometry({{CO2, -1}, {CO2s, 1}});
  r.heat_of_reaction_ = -4e4;
  r.heat_reference_temperature_ = 300.0;
  const std::map<std::string, double> cp{{CO2, 37.0}}, cpa{{CO2, 50.0}};
  EXPECT_DOUBLE_EQ(r.DeltaHeatCapacity(cp, cpa), -37.0 + 50.0);
  EXPECT_DOUBLE_EQ(r.HeatOfReaction(400.0, cp, cpa), -4e4 + 13.0 * 100.0);
  r.heat_mode_ = HeatOfReactionMode::Constant;
  EXPECT_DOUBLE_EQ(r.HeatOfReaction(400.0, cp, cpa), -4e4);
  // The element balance counts C* as C.
  EXPECT_TRUE(r.CheckElements().Balanced());
  EXPECT_TRUE(r.HasReactant());
  EXPECT_TRUE(r.HasProduct());
  // CO2* -> CO2 is a valid reaction.
  r.SetStoichiometry({{CO2s, -1}, {CO2, 1}});
  EXPECT_TRUE(r.HasReactant());
  EXPECT_TRUE(r.HasProduct());
}

// ---- deck ----------------------------------------------------------------------

// A dual-function material: CO2 uptake and H2-assisted release, water uptake,
// on a solid with inert isotherms; a physisorbent beside it.
struct Dfm {
  Simulation sim;
  AdsorbentID dfm = 0, sorbent = 0;
  ReactionID uptake = 0, water = 0;
  size_t layer = 0;
};

void Build(Dfm& b) {
  UserData& d = b.sim.Data();
  for (const auto& c : {N2, CO2, H2O, H2, CH4}) build::AddComponent(d, c);
  b.dfm = build::AddAdsorbent(d, "DFM");
  b.sorbent = build::AddAdsorbent(d, "Sorbent");
  b.layer = build::AddLayer(d, "Layer 1");
  build::SetLayerComposition(d, b.layer, {{b.dfm, 0.5}, {b.sorbent, 0.5}});
  b.uptake = build::AddReaction(d, b.dfm, "Uptake", {{CO2, -1}, {CO2s, 1}}, "power_law");
  b.water = build::AddReaction(d, b.dfm, "Water", {{H2O, -1}, {H2Os, 1}}, "reversible_power_law");
  b.sim.RefreshParameters();
}

TEST(AdsorbedSpeciesDeck, CapacitiesAreSeededAndInTheRegistry) {
  Dfm b;
  Build(b);
  auto& src = b.sim.Data().adsorbent_directory.Get(b.dfm).reaction_source_;
  ASSERT_EQ(src.reference_capacity_.size(), 2u);
  EXPECT_DOUBLE_EQ(src.ReferenceCapacity(CO2), kDefaultReferenceCapacity);
  EXPECT_TRUE(std::isnan(src.ReferenceCapacity(N2)));
  EXPECT_EQ(src.AdsorbedComponents(), (std::vector<std::string>{CO2, H2O}));
  EXPECT_TRUE(b.sim.Data().adsorbent_directory.Get(b.sorbent).reaction_source_.reference_capacity_.empty());

  auto& reg = b.sim.Parameters();
  auto& cap = reg.Get("adsorbent[DFM].reference_capacity[CarbonDioxide]");
  EXPECT_EQ(cap.Info().path, "adsorbent[1].reference_capacity[CarbonDioxide]");
  EXPECT_EQ(cap.Info().unit, "mol/kg");
  EXPECT_EQ(cap.Info().category, "reaction");
  EXPECT_TRUE(cap.Info().tunable);
  cap.SetValue(2.5);
  EXPECT_DOUBLE_EQ(src.ReferenceCapacity(CO2), 2.5);

  // The adsorbed species' leaves are ordinary registry paths.
  const std::string head = "adsorbent[1].reaction[1].";
  auto& nu = reg.Get(head + "nu[CarbonDioxide*]");
  EXPECT_DOUBLE_EQ(nu.GetValue(), 1.0);
  EXPECT_FALSE(nu.Info().tunable);
  auto& order = reg.Get(head + "rate.order[CarbonDioxide*]");
  EXPECT_TRUE(order.Info().tunable);
  EXPECT_DOUBLE_EQ(order.GetValue(), 0.0);  // a product
  // The rate constant's unit sums the gas orders only.
  reg.Get(head + "rate.order[CarbonDioxide*]").SetValue(-1.0);
  b.sim.RefreshParameters();
  EXPECT_EQ(b.sim.Parameters().Get(head + "rate.pre_exp_factor").Info().unit, "mol/(kg-s-bar^1)");
}

TEST(AdsorbedSpeciesDeck, FormatRoundTripAndOlderSourcesLoad) {
  Dfm b;
  Build(b);
  b.sim.Parameters().Get("adsorbent[1].reference_capacity[Water]").SetText("1.5 * 2");
  std::string err;
  ASSERT_TRUE(b.sim.Data().EvaluateAllExpressions(err)) << err;
  const std::string json = adsim::test::V1DeckText(b.sim.Data(), "simulation");
  EXPECT_NE(json.find("\"Reference_Capacities\""), std::string::npos);
  EXPECT_NE(json.find("\"Phase\": 1"), std::string::npos);
  UserData back;
  ASSERT_NO_THROW(LoadFromJsonText(back, json));
  const auto& src = back.adsorbent_directory.Get(b.dfm).reaction_source_;
  EXPECT_EQ(src.Get(b.uptake).nu_, (std::map<std::string, double>{{CO2, -1}, {CO2s, 1}}));
  ASSERT_EQ(src.reference_capacity_.size(), 2u);
  EXPECT_EQ(src.reference_capacity_.at(H2O).GetExpr(), "1.5 * 2");

  // A version 1 reaction source (an older engine's reformer deck) loads
  // with no capacities.
  std::ifstream in(std::filesystem::current_path() / "test" / "fixtures" / "legacy" / "lhhw_v1_reformer.json");
  std::stringstream text;
  text << in.rdbuf();
  ASSERT_NE(text.str().find("\"Reaction_Source\""), std::string::npos);
  UserData old;
  ASSERT_NO_THROW(LoadFromJsonText(old, text.str()));
  for (const auto& [id, ads] : old.adsorbent_directory.GetAll())
    EXPECT_TRUE(ads.reaction_source_.reference_capacity_.empty());
}

TEST(AdsorbedSpeciesDeck, UnsupportedPhaseIsRefused) {
  Dfm b;
  Build(b);
  std::string json = adsim::test::V1DeckText(b.sim.Data(), "simulation");
  const size_t p = json.find("\"Phase\": 1");
  ASSERT_NE(p, std::string::npos);
  json.replace(p, 10, "\"Phase\": 7");
  UserData back;
  EXPECT_NE(ThrowMessage([&] { LoadFromJsonText(back, json); }).find("unsupported phase"), std::string::npos);
}

TEST(AdsorbedSpeciesDeck, ChecksAndWarnings) {
  Dfm b;
  Build(b);
  UserData& d = b.sim.Data();
  std::string err;
  ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;
  EXPECT_TRUE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err)) << err;
  auto& src = d.adsorbent_directory.Get(b.dfm).reaction_source_;

  // A non-positive capacity of a species whose coverage a rate uses.
  src.reference_capacity_.at(H2O) = 0.0;
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("reference capacity of Water*"), std::string::npos) << err;
  src.reference_capacity_.at(H2O) = 1.0;

  // An expression naming theta_ of a component with no adsorbed entry.
  build::SetReactionKind(d, b.dfm, b.uptake, "expression");
  dynamic_cast<ExpressionRate&>(*src.Get(b.uptake).rate_).expression_.SetExpr("c_CarbonDioxide * theta_Methane");
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("names q_Methane or theta_Methane"), std::string::npos) << err;
  // theta_free reads every capacity of the solid.
  dynamic_cast<ExpressionRate&>(*src.Get(b.uptake).rate_).expression_.SetExpr("c_CarbonDioxide * theta_free");
  src.reference_capacity_.at(H2O) = -1.0;
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("reference capacity of Water*"), std::string::npos) << err;
  src.reference_capacity_.at(H2O) = 1.0;

  // An adsorbed species on a Thiele effectiveness (set behind the cascades' back).
  src.Get(b.water).effectiveness_.mode_ = EffectivenessMode::Thiele;
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("effectiveness must be constant"), std::string::npos) << err;
  src.Get(b.water).effectiveness_.mode_ = EffectivenessMode::Constant;

  // Parallel adsorption: CO2 -> CO2* on a solid whose CO2 isotherm is not inert.
  EXPECT_TRUE(ReactionWarnings(d.adsorbent_directory, d.bed).empty());
  build::SetIsotherm(d, b.dfm, "henry", {CO2});
  const auto w = ReactionWarnings(d.adsorbent_directory, d.bed);
  ASSERT_EQ(w.size(), 1u);
  EXPECT_NE(w[0].find("two parallel adsorption paths"), std::string::npos) << w[0];
}

TEST(AdsorbedSpeciesDeck, ExpressionReadsAGasComponentOutsideItsStoichiometry) {
  // CO2* -> CO2 at a rate proportional to c_H2 (H2-assisted carbonate
  // decomposition on a DFM): H2 changes the rate but takes no part in the
  // reaction. The registry accepts the formula and the run-time rate reads
  // the live H2 concentration.
  Dfm b;
  Build(b);
  UserData& d = b.sim.Data();
  const ReactionID rx = build::AddReaction(d, b.dfm, "Release", {{CO2s, -1}, {CO2, 1}}, "expression");
  b.sim.RefreshParameters();
  const std::string path = "adsorbent[DFM].reaction[Release].rate.expression";
  ASSERT_NO_THROW(b.sim.SetParameterText(path, "3 * theta_CarbonDioxide * c_Hydrogen + y_Methane"));
  auto& src = d.adsorbent_directory.Get(b.dfm).reaction_source_;
  Reaction& r = src.Get(rx);
  auto& e = dynamic_cast<ExpressionRate&>(*r.rate_);
  EXPECT_EQ(e.GasNames(), (std::vector<std::string>{H2, CH4}));
  EXPECT_TRUE(r.UsesComponent(H2));
  EXPECT_EQ(r.nu_.count(H2), 0u);  // still not in the stoichiometry
  std::string err;
  ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;
  EXPECT_TRUE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err)) << err;

  Surface s;
  s.y[CH4] = 0.1;
  const double c_h2 = 0.5 * 2e5 / (R * 500.0);
  EXPECT_NEAR(r.IntrinsicRate(s.State()), 3.0 * 0.3 * c_h2 + 0.1, 1e-9);

  // The deck round-trips: the formula parses again on load.
  UserData back;
  ASSERT_NO_THROW(LoadFromJsonText(back, adsim::test::V1DeckText(b.sim.Data(), "simulation")));
  ASSERT_TRUE(back.EvaluateAllExpressions(err)) << err;

  // H2 cannot be removed while the formula reads it.
  EXPECT_FALSE(r.RemoveComponent(H2));

  // A gas name that is not a component of the deck is a deck error.
  e.expression_.SetExpr("theta_CarbonDioxide * c_Helium");
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("uses Helium, which is not a component of the deck"), std::string::npos) << err;
}

TEST(AdsorbedSpeciesDeck, RegistryLeavesOutTheRateModelOfAReactionOnlyLoading) {
  // A reaction-only loading (Inert isotherm, a reaction names the adsorbed
  // species) ignores its rate model: the registry lists no kinetics[C] entry
  // for it, as the deck view shows none. A pair that is not reaction-only
  // keeps its entries.
  Dfm b;
  Build(b);
  UserData& d = b.sim.Data();
  build::SetIsotherm(d, b.dfm, "inert", {N2, CO2, H2O, H2, CH4});
  build::SetIsotherm(d, b.sorbent, "inert", {N2, CO2, H2O, H2, CH4});
  b.sim.RefreshParameters();
  auto& reg = b.sim.Parameters();
  for (const auto& c : {CO2, H2O}) {
    EXPECT_EQ(reg.Find("adsorbent[DFM].kinetics[" + c + "].k"), nullptr) << c;
    for (const auto& p : reg.All()) EXPECT_EQ(p.Path().find("adsorbent[1].kinetics[" + c + "]"), std::string::npos) << p.Path();
  }
  EXPECT_NE(reg.Find("adsorbent[DFM].kinetics[Methane].k"), nullptr);   // not named by a reaction
  EXPECT_NE(reg.Find("adsorbent[Sorbent].kinetics[CarbonDioxide].k"), nullptr);  // another solid

  // Every registry path is in the deck view exactly once.
  rapidjson::Document view;
  view.Parse(DeckView(d).c_str());
  ASSERT_FALSE(view.HasParseError());
  std::map<std::string, int> seen;
  std::function<void(const rapidjson::Value&)> walk = [&](const rapidjson::Value& v) {
    if (v.IsObject()) {
      if (v.HasMember("path") && v["path"].IsString() && v.HasMember("value")) ++seen[v["path"].GetString()];
      for (auto it = v.MemberBegin(); it != v.MemberEnd(); ++it) walk(it->value);
    } else if (v.IsArray()) {
      for (const auto& e : v.GetArray()) walk(e);
    }
  };
  walk(view);
  for (const auto& p : reg.All()) EXPECT_EQ(seen[p.Path()], 1) << p.Path();

  // An isotherm that is not inert makes the pair an ordinary one again.
  build::SetIsotherm(d, b.dfm, "henry", {CO2});
  b.sim.RefreshParameters();
  EXPECT_NE(b.sim.Parameters().Find("adsorbent[DFM].kinetics[CarbonDioxide].k"), nullptr);
}

TEST(AdsorbedSpeciesDeck, EditCascades) {
  Dfm b;
  Build(b);
  UserData& d = b.sim.Data();
  auto& src = d.adsorbent_directory.Get(b.dfm).reaction_source_;
  std::string err;

  // A component used as an adsorbed species is not removed.
  EXPECT_FALSE(RemoveComponentFromDeck(d, H2O, err));
  EXPECT_EQ(err, "Water is used by reaction Water (on DFM); remove it first");

  // A third reaction: H2-assisted release CO2* + H2 ... seeds nothing new.
  ReactionID release = 0;
  ASSERT_TRUE(AddReaction(d, b.dfm, "Release", ReactionRateType::PowerLaw, release, err)) << err;
  ASSERT_TRUE(SetStoichiometricCoefficient(d, b.dfm, release, CO2, -1.0, err, Phase::Adsorbed)) << err;
  ASSERT_TRUE(SetStoichiometricCoefficient(d, b.dfm, release, CO2, 1.0, err)) << err;
  const Reaction& rel = src.Get(release);
  EXPECT_EQ(rel.nu_, (std::map<std::string, double>{{CO2, 1.0}, {CO2s, -1.0}}));
  EXPECT_DOUBLE_EQ(dynamic_cast<const PowerLawRate&>(*rel.rate_).order_.at(CO2s).Get(), 1.0);
  EXPECT_EQ(src.reference_capacity_.size(), 2u);

  // Thiele is refused for a reaction with an adsorbed species, and an
  // adsorbed entry for a Thiele reaction.
  EXPECT_FALSE(SetReactionEffectiveness(d, b.dfm, release, EffectivenessMode::Thiele, "", err));
  EXPECT_NE(err.find("constant effectiveness only"), std::string::npos) << err;
  EXPECT_NE(ThrowMessage([&] { build::SetEffectiveness(d, b.dfm, release, "thiele", CO2); }).find("constant"),
            std::string::npos);
  ReactionID gas = 0;
  ASSERT_TRUE(AddReaction(d, b.dfm, "Gas", ReactionRateType::PowerLaw, gas, err)) << err;
  ASSERT_TRUE(SetStoichiometricCoefficient(d, b.dfm, gas, CO2, -1.0, err)) << err;
  ASSERT_TRUE(SetStoichiometricCoefficient(d, b.dfm, gas, CH4, 1.0, err)) << err;
  ASSERT_TRUE(SetReactionEffectiveness(d, b.dfm, gas, EffectivenessMode::Thiele, CO2, err)) << err;
  EXPECT_FALSE(SetStoichiometricCoefficient(d, b.dfm, gas, H2O, 1.0, err, Phase::Adsorbed));
  EXPECT_NE(err.find("Thiele"), std::string::npos) << err;

  // Pruning: the capacity of Water goes with the last reaction that names Water*.
  ASSERT_TRUE(SetStoichiometricCoefficient(d, b.dfm, b.water, H2O, 0.0, err, Phase::Adsorbed)) << err;
  EXPECT_EQ(src.reference_capacity_.count(H2O), 0u);
  EXPECT_EQ(src.Get(b.water).nu_.count(H2Os), 0u);
  ASSERT_TRUE(RemoveReaction(d, b.dfm, b.uptake, err)) << err;
  EXPECT_EQ(src.reference_capacity_.count(CO2), 1u);  // Release still names CO2*
  ASSERT_TRUE(RemoveReaction(d, b.dfm, release, err)) << err;
  EXPECT_TRUE(src.reference_capacity_.empty());

  // Switching the isotherm of a named pair is not refused.
  ASSERT_TRUE(SetStoichiometricCoefficient(d, b.dfm, b.water, H2O, 1.0, err, Phase::Adsorbed)) << err;
  build::SetIsotherm(d, b.dfm, "henry", {H2O});
  build::SetIsotherm(d, b.dfm, "inert", {H2O});
  EXPECT_EQ(src.reference_capacity_.count(H2O), 1u);

  // Removing the solid takes the reactions and the capacities with it.
  build::SetLayerComposition(d, b.layer, {{b.sorbent, 1.0}});
  ASSERT_TRUE(RemoveAdsorbentFromDeck(d, b.dfm, err)) << err;
  EXPECT_FALSE(d.adsorbent_directory.Contains(b.dfm));
}

TEST(AdsorbedSpeciesDeck, DeckViewCarriesThePhase) {
  Dfm b;
  Build(b);
  const std::string view = DeckView(b.sim.Data());
  EXPECT_NE(view.find("\"adsorbed\""), std::string::npos);
  EXPECT_NE(view.find("\"phase\""), std::string::npos);
  EXPECT_NE(view.find("reference_capacity[CarbonDioxide]"), std::string::npos);
}

}  // namespace
}  // namespace adsim
