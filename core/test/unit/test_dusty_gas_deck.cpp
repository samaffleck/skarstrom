/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The dusty-gas effectiveness mode in a deck: the builder and edit cascades
// (the 10 nm pore-radius seed, the key rule, the refusals for adsorbed
// species and loading-reading rates), the registry leaves, the deck checks
// and warnings, and the format (PoreStructure and EffectivenessModel version
// 1 decks load with the defaults).

#include <functional>
#include <limits>
#include <vector>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include <cereal/external/rapidjson/document.h>
#include <cereal/external/rapidjson/stringbuffer.h>
#include <cereal/external/rapidjson/writer.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_edit.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/reaction.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/simulation.h"
#include "adsim/solver/deck_warnings.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

const std::string CH4 = "Methane", H2O = "Water", CO = "CarbonMonoxide", H2 = "Hydrogen", CO2 = "CarbonDioxide";

std::string ThrowMessage(const std::function<void()>& f) {
  try {
    f();
  } catch (const std::invalid_argument& e) {
    return e.what();
  }
  return "";
}

struct Reformer {
  Simulation sim;
  AdsorbentID ni = 0;
  ReactionID smr = 0, wgs = 0;
  size_t layer = 0;
};

void Build(Reformer& b) {
  UserData& d = b.sim.Data();
  for (const auto& c : {CH4, H2O, CO, H2, CO2}) build::AddComponent(d, c);
  b.ni = build::AddAdsorbent(d, "Ni catalyst");
  b.layer = build::AddLayer(d, "Layer 1");
  build::SetLayerComposition(d, b.layer, {{b.ni, 1.0}});
  b.smr = build::AddReaction(d, b.ni, "SMR", {{CH4, -1}, {H2O, -1}, {CO, 1}, {H2, 3}}, "power_law");
  b.wgs = build::AddReaction(d, b.ni, "WGS", {{CO, -1}, {H2O, -1}, {CO2, 1}, {H2, 1}}, "reversible_power_law");
  b.sim.RefreshParameters();
}

bool HasPath(Simulation& sim, const std::string& path) {
  sim.RefreshParameters();
  return sim.Parameters().Find(path) != nullptr;
}

TEST(DustyGasDeck, KindsAndModeNames) {
  const auto& kinds = build::EffectivenessKinds();
  ASSERT_EQ(kinds.size(), 3u);
  EXPECT_EQ(kinds[2], "dusty_gas");
  EXPECT_EQ(static_cast<int>(EffectivenessMode::DustyGas), 2);
  EXPECT_STREQ(EffectivenessModeString(EffectivenessMode::DustyGas), "dusty_gas");
}

TEST(DustyGasDeck, SwitchSeedsThePoreRadiusAndKeepsTheKeyRule) {
  Reformer b;
  Build(b);
  UserData& d = b.sim.Data();
  auto& pores = d.adsorbent_directory.Get(b.ni).pore_structure_;
  ASSERT_EQ(pores.pore_radius_.Get(), 0.0);
  std::string err;
  // A key that is not a reactant is refused (nothing changes).
  EXPECT_FALSE(SetReactionEffectiveness(d, b.ni, b.smr, EffectivenessMode::DustyGas, H2, err));
  EXPECT_NE(err.find("key reactant"), std::string::npos) << err;
  EXPECT_EQ(pores.pore_radius_.Get(), 0.0);
  // The first switch seeds 10 nm.
  ASSERT_TRUE(SetReactionEffectiveness(d, b.ni, b.smr, EffectivenessMode::DustyGas, CH4, err)) << err;
  EXPECT_EQ(pores.pore_radius_.Get(), 1e-8);
  const Reaction& smr = d.adsorbent_directory.Get(b.ni).reaction_source_.Get(b.smr);
  EXPECT_EQ(smr.effectiveness_.mode_, EffectivenessMode::DustyGas);
  EXPECT_EQ(smr.effectiveness_.key_component_, CH4);
  // A radius the user set is kept.
  pores.pore_radius_ = 4e-9;
  ASSERT_TRUE(SetReactionEffectiveness(d, b.ni, b.wgs, EffectivenessMode::DustyGas, CO, err)) << err;
  EXPECT_EQ(pores.pore_radius_.Get(), 4e-9);
  // The builder: a key is required, "dusty_gas" is a kind.
  EXPECT_NE(ThrowMessage([&] { build::SetEffectiveness(d, b.ni, b.smr, "dusty_gas", H2); }).find("key reactant"),
            std::string::npos);
  EXPECT_NO_THROW(build::SetEffectiveness(d, b.ni, b.smr, "dusty_gas", H2O));
  EXPECT_EQ(smr.effectiveness_.key_component_, H2O);
  // Back to constant clears the key.
  build::SetEffectiveness(d, b.ni, b.smr, "constant", "");
  EXPECT_TRUE(smr.effectiveness_.key_component_.empty());
}

TEST(DustyGasDeck, AdsorbedSpeciesAndLoadingRatesKeepTheConstantMode) {
  Reformer b;
  Build(b);
  UserData& d = b.sim.Data();
  std::string err;
  for (auto mode : {EffectivenessMode::Thiele, EffectivenessMode::DustyGas}) {
    SCOPED_TRACE(static_cast<int>(mode));
    // A rate that reads the loading (theta_<C>, q_<C> or theta_free).
    const ReactionID r = build::AddReaction(d, b.ni, "Expr", {{CH4, -1}, {H2O, -1}, {CO, 1}, {H2, 3}}, "expression");
    b.sim.RefreshParameters();
    const std::string path = "adsorbent[1].reaction[" + std::to_string(r) + "].rate.expression";
    auto& expression = dynamic_cast<ExpressionRate&>(*d.adsorbent_directory.Get(b.ni).reaction_source_.Get(r).rate_)
                           .expression_;
    // The text as a front end would hold it (q_<C> and theta_<C> name
    // species the solid does not have yet, which the registry refuses).
    for (const std::string text : {"1e-3 * theta_free * p_Methane", "1e-3 * q_Methane", "theta_Water * 2"}) {
      expression.SetExpr(text);
      err.clear();
      EXPECT_FALSE(SetReactionEffectiveness(d, b.ni, r, mode, CH4, err)) << text;
      EXPECT_NE(err.find("loading"), std::string::npos) << err;
      EXPECT_NE(ThrowMessage([&] {
                  build::SetEffectiveness(d, b.ni, r, mode == EffectivenessMode::Thiele ? "thiele" : "dusty_gas", CH4);
                }).find("loading"),
                std::string::npos);
    }
    b.sim.SetParameterText(path, "1e-3 * p_Methane");
    ASSERT_TRUE(SetReactionEffectiveness(d, b.ni, r, mode, CH4, err)) << err;
    // A loading-reading rate set afterwards is a deck error.
    b.sim.SetParameterText(path, "1e-3 * theta_free * p_Methane");
    ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;
    err.clear();
    EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
    EXPECT_NE(err.find("reads the loading"), std::string::npos) << err;
    // An adsorbed stoichiometry entry is refused while the mode is on.
    err.clear();
    EXPECT_FALSE(SetStoichiometricCoefficient(d, b.ni, r, CO2, 1.0, err, Phase::Adsorbed));
    EXPECT_NE(err.find("set its effectiveness to constant first"), std::string::npos) << err;
    EXPECT_NE(ThrowMessage([&] {
                build::SetReactionStoichiometry(d, b.ni, r, {{CH4, -1}, {H2O, -1}, {CO, 1}, {H2, 3}, {CO2 + "*", 1}});
              }).find("constant first"),
              std::string::npos);
    // A reaction with an adsorbed species is refused.
    build::SetEffectiveness(d, b.ni, r, "constant", "");
    ASSERT_TRUE(SetStoichiometricCoefficient(d, b.ni, r, CO2, 1.0, err, Phase::Adsorbed)) << err;
    err.clear();
    EXPECT_FALSE(SetReactionEffectiveness(d, b.ni, r, mode, CH4, err));
    EXPECT_NE(err.find("adsorbed species"), std::string::npos) << err;
    // ... and a deck error when forced.
    d.adsorbent_directory.Get(b.ni).reaction_source_.Get(r).effectiveness_.mode_ = mode;
    err.clear();
    EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
    EXPECT_NE(err.find("adsorbed species"), std::string::npos) << err;
    d.adsorbent_directory.Get(b.ni).reaction_source_.Remove(r);
    d.adsorbent_directory.Get(b.ni).reaction_source_.SyncReferenceCapacities();
  }
}

TEST(DustyGasDeck, RegistryLeaves) {
  Reformer b;
  Build(b);
  UserData& d = b.sim.Data();
  const std::string ads = "adsorbent[1]", smr = "adsorbent[1].reaction[1].", wgs = "adsorbent[1].reaction[2].";
  // Constant: the effectiveness factor; the pore radius is always there.
  EXPECT_TRUE(HasPath(b.sim, smr + "effectiveness"));
  EXPECT_TRUE(HasPath(b.sim, ads + ".pore_structure.pore_radius"));
  EXPECT_FALSE(HasPath(b.sim, ads + ".pore_structure.tortuosity"));
  EXPECT_FALSE(HasPath(b.sim, ads + ".pore_structure.permeability"));
  // Thiele: the reaction's tortuosity, no solid tortuosity.
  build::SetEffectiveness(d, b.ni, b.smr, "thiele", CH4);
  EXPECT_TRUE(HasPath(b.sim, smr + "tortuosity"));
  EXPECT_FALSE(HasPath(b.sim, smr + "viscous_flow"));
  EXPECT_FALSE(HasPath(b.sim, ads + ".pore_structure.tortuosity"));
  // Dusty-gas: viscous_flow on the reaction, tortuosity and permeability on the solid.
  build::SetEffectiveness(d, b.ni, b.smr, "dusty_gas", CH4);
  EXPECT_FALSE(HasPath(b.sim, smr + "effectiveness"));
  EXPECT_FALSE(HasPath(b.sim, smr + "tortuosity"));
  ASSERT_TRUE(HasPath(b.sim, smr + "viscous_flow"));
  EXPECT_TRUE(HasPath(b.sim, wgs + "effectiveness"));
  ASSERT_TRUE(HasPath(b.sim, ads + ".pore_structure.tortuosity"));
  ASSERT_TRUE(HasPath(b.sim, ads + ".pore_structure.permeability"));
  auto& p = b.sim.Parameters();
  const auto& tau = p.Get(ads + ".pore_structure.tortuosity");
  EXPECT_TRUE(tau.Info().tunable);
  EXPECT_EQ(tau.Info().lower, 1.0);
  EXPECT_EQ(tau.Info().upper, 10.0);
  EXPECT_EQ(tau.GetValue(), 3.0);
  const auto& b0 = p.Get(ads + ".pore_structure.permeability");
  EXPECT_TRUE(b0.Info().tunable);
  EXPECT_EQ(b0.Info().unit, "m2");
  EXPECT_EQ(b0.Info().upper, 1e-10);
  const auto& vf = p.Get(smr + "viscous_flow");
  EXPECT_EQ(vf.Info().kind, ParameterKind::Boolean);
  EXPECT_FALSE(vf.Info().tunable);
  p.Get(smr + "viscous_flow").SetValue(0.0);
  EXPECT_FALSE(d.adsorbent_directory.Get(b.ni).reaction_source_.Get(b.smr).effectiveness_.viscous_flow_);
  b.sim.SetParameterText(ads + ".pore_structure.tortuosity", "4.5");
  b.sim.SetParameterText(ads + ".pore_structure.permeability", "2e-17");
  std::string err;
  ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;
  EXPECT_EQ(d.adsorbent_directory.Get(b.ni).pore_structure_.tortuosity_.Get(), 4.5);
  EXPECT_EQ(d.adsorbent_directory.Get(b.ni).pore_structure_.permeability_.Get(), 2e-17);
}

TEST(DustyGasDeck, ChecksAndWarnings) {
  Reformer b;
  Build(b);
  UserData& d = b.sim.Data();
  auto& src = d.adsorbent_directory.Get(b.ni).reaction_source_;
  auto& pores = d.adsorbent_directory.Get(b.ni).pore_structure_;
  std::string err;
  build::SetEffectiveness(d, b.ni, b.smr, "dusty_gas", CH4);
  ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;
  EXPECT_TRUE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err)) << err;

  // No key reactant.
  src.Get(b.smr).effectiveness_.key_component_ = H2;
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("dusty-gas effectiveness model needs a key reactant"), std::string::npos) << err;
  src.Get(b.smr).effectiveness_.key_component_ = CH4;
  // No pore radius.
  pores.pore_radius_ = 0.0;
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("needs the pore radius"), std::string::npos) << err;
  pores.pore_radius_ = 1e-8;
  // A negative or non-finite permeability.
  for (double bad : {-1e-17, std::numeric_limits<double>::infinity()}) {
    pores.permeability_ = bad;
    err.clear();
    EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
    EXPECT_NE(err.find("permeability"), std::string::npos) << err;
  }
  pores.permeability_ = 0.0;
  // A component with no molar mass and no Lennard-Jones pair data.
  d.fluid.components_.push_back("Unobtainium");
  err.clear();
  EXPECT_FALSE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err));
  EXPECT_NE(err.find("molar mass of Unobtainium"), std::string::npos) << err;
  EXPECT_NE(err.find("Lennard-Jones parameters of Unobtainium"), std::string::npos) << err;
  d.fluid.components_.pop_back();
  err.clear();
  EXPECT_TRUE(ReactionChecks(d.adsorbent_directory, d.bed, d.fluid, err)) << err;

  // Warnings: the two reactions share components; then mixed viscous flow.
  auto w = ReactionWarnings(d.adsorbent_directory, d.bed);
  ASSERT_EQ(w.size(), 1u);
  EXPECT_NE(w[0].find("reactions 'SMR' and 'WGS' on solid 'Ni catalyst' share components; the dusty-gas"
                      " effectiveness treats each one alone"),
            std::string::npos)
      << w[0];
  build::SetEffectiveness(d, b.ni, b.wgs, "dusty_gas", CO);
  src.Get(b.wgs).effectiveness_.viscous_flow_ = false;
  w = ReactionWarnings(d.adsorbent_directory, d.bed);
  ASSERT_EQ(w.size(), 2u);
  EXPECT_NE(w[1].find("mix viscous_flow on and off"), std::string::npos) << w[1];
  // Without dusty-gas, no such warnings.
  build::SetEffectiveness(d, b.ni, b.smr, "thiele", CH4);
  build::SetEffectiveness(d, b.ni, b.wgs, "constant", "");
  EXPECT_TRUE(ReactionWarnings(d.adsorbent_directory, d.bed).empty());

  // Isobaric dusty-gas where the viscous flux is not small: B0 P / (mu D_K) > 1.
  build::SetEffectiveness(d, b.ni, b.wgs, "dusty_gas", CO);
  src.Get(b.wgs).effectiveness_.viscous_flow_ = false;
  d.ic.pressure = 30e5;
  d.ic.temperature = 800.0;
  d.ic.mole_fraction[H2O] = 1.0;
  ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;
  auto viscous_warnings = [&] {
    std::vector<std::string> out;
    for (const auto& s : ViscousMacroporeWarnings(d.adsorbent_directory, d.bed, d.fluid, d.ic, d.cycle))
      if (s.find("isobaric dusty-gas") != std::string::npos) out.push_back(s);
    return out;
  };
  EXPECT_TRUE(viscous_warnings().empty());  // 10 nm pores: Knudsen dominates
  pores.pore_radius_ = 2e-6;                // 2 um pores at 30 bar: viscous flux dominates
  ASSERT_TRUE(d.EvaluateAllExpressions(err)) << err;
  const auto vw = viscous_warnings();
  ASSERT_EQ(vw.size(), 1u);
  EXPECT_NE(vw[0].find("reaction 'WGS'"), std::string::npos) << vw[0];
  src.Get(b.wgs).effectiveness_.viscous_flow_ = true;
  EXPECT_TRUE(viscous_warnings().empty());
}

// Strip the members of a class from every object that has them and set the
// class version that cereal wrote with its first object.
std::string Downgrade(const std::string& json, const char* key, const std::vector<const char*>& members,
                      unsigned version, int& changed) {
  rapidjson::Document doc;
  doc.Parse<rapidjson::kParseFullPrecisionFlag | rapidjson::kParseNanAndInfFlag>(json.c_str());
  EXPECT_FALSE(doc.HasParseError());
  changed = 0;
  std::function<void(rapidjson::Value&)> walk = [&](rapidjson::Value& v) {
    if (v.IsObject()) {
      for (auto it = v.MemberBegin(); it != v.MemberEnd(); ++it) {
        if (std::string(it->name.GetString()) == key && it->value.IsObject()) {
          auto& obj = it->value;
          bool any = false;
          for (const char* m : members)
            if (obj.HasMember(m)) {
              obj.RemoveMember(m);
              any = true;
            }
          if (any) ++changed;
          if (obj.HasMember("cereal_class_version")) obj["cereal_class_version"].SetUint(version);
        }
        walk(it->value);
      }
    } else if (v.IsArray()) {
      for (auto& e : v.GetArray()) walk(e);
    }
  };
  walk(doc);
  rapidjson::StringBuffer buf;
  rapidjson::Writer<rapidjson::StringBuffer, rapidjson::UTF8<>, rapidjson::UTF8<>, rapidjson::CrtAllocator,
                    rapidjson::kWriteNanAndInfFlag>
      writer(buf);
  doc.Accept(writer);
  return buf.GetString();
}

TEST(DustyGasDeck, FormatRoundTripAndVersionOneDecks) {
  Reformer b;
  Build(b);
  UserData& d = b.sim.Data();
  build::SetEffectiveness(d, b.ni, b.smr, "dusty_gas", CH4);
  auto& pores = d.adsorbent_directory.Get(b.ni).pore_structure_;
  pores.tortuosity_ = 4.0;
  pores.permeability_ = 3e-17;
  d.adsorbent_directory.Get(b.ni).reaction_source_.Get(b.smr).effectiveness_.viscous_flow_ = false;

  const std::string json = adsim::test::V1DeckText(b.sim.Data(), "simulation");
  for (const char* key : {"\"Tortuosity\"", "\"Permeability\"", "\"Viscous_Flow\""})
    EXPECT_NE(json.find(key), std::string::npos) << key;
  {
    UserData back;
    ASSERT_NO_THROW(LoadFromJsonText(back, json));
    const auto& a = back.adsorbent_directory.Get(b.ni);
    EXPECT_EQ(a.pore_structure_.tortuosity_.Get(), 4.0);
    EXPECT_EQ(a.pore_structure_.permeability_.Get(), 3e-17);
    EXPECT_EQ(a.pore_structure_.pore_radius_.Get(), 1e-8);
    const auto& e = a.reaction_source_.Get(b.smr).effectiveness_;
    EXPECT_EQ(e.mode_, EffectivenessMode::DustyGas);
    EXPECT_FALSE(e.viscous_flow_);
  }
  // PoreStructure version 1 (only the radius): the defaults.
  int changed = 0;
  const std::string v1_pores = Downgrade(json, "Pore_Structure", {"Tortuosity", "Permeability"}, 1, changed);
  EXPECT_GT(changed, 0);
  {
    UserData old;
    ASSERT_NO_THROW(LoadFromJsonText(old, v1_pores));
    const auto& a = old.adsorbent_directory.Get(b.ni);
    EXPECT_EQ(a.pore_structure_.tortuosity_.Get(), 3.0);
    EXPECT_EQ(a.pore_structure_.permeability_.Get(), 0.0);
    EXPECT_EQ(a.pore_structure_.pore_radius_.Get(), 1e-8);
  }
  // EffectivenessModel version 1 (no viscous-flow switch): on.
  const std::string v1_eff = Downgrade(json, "Effectiveness", {"Viscous_Flow"}, 1, changed);
  EXPECT_GT(changed, 0);
  {
    UserData old;
    ASSERT_NO_THROW(LoadFromJsonText(old, v1_eff));
    const auto& e = old.adsorbent_directory.Get(b.ni).reaction_source_.Get(b.smr).effectiveness_;
    EXPECT_EQ(e.mode_, EffectivenessMode::DustyGas);
    EXPECT_TRUE(e.viscous_flow_);
  }
}

}  // namespace
}  // namespace adsim
