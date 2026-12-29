/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The liquid hold-up on the solid (Fluid::holdup_, UpdateLiquidHoldup): the
// switch it shares with the wall film, the deck checks, the registry leaves,
// the cereal round trip and the equation layout.

#include <cmath>
#include <map>
#include <string>

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"
#include "adsim/equations/wall_film.h"
#include "adsim/objects/deck_view.h"
#include "adsim/objects/user_data.h"
#include "adsim/parameters/parameter_registry.h"
#include "../fixtures/atomic_write.h"
#include <cereal/external/rapidjson/document.h>

namespace adsim {
namespace {

  // ---- the switch (shared with the wall film) ---------------------------------

  // With L_eps in mol/m3 the switch is the same function: condensation always,
  // evaporation only from a hold-up, and never below zero on a dry bed.
  TEST(LiquidHoldupSwitch, SharesTheWallFilmSwitch) {
    const double L_eps = LiquidHoldupCondensation::kDefaultEvaporationHoldup;
    const double c_sat = 1.4;  // [mol/m3], water at 300 K
    const double eps = wall_film::kSwitchWidth * c_sat;
    EXPECT_NEAR(wall_film::Switch(0.1, 0.0, L_eps, eps), 1.0, 1e-12);
    for (double L : {0.0, 1e-4, 1e-3, 50.0})
      EXPECT_NEAR(wall_film::Switch(-0.1, L, L_eps, eps), L / (L + L_eps), 1e-12) << "L = " << L;
    for (double d : {-1.0, -1e-3, 0.0, 1e-3}) EXPECT_GE(wall_film::DrivingForce(d, 0.0, L_eps, eps), 0.0);
  }

  // ---- deck checks -------------------------------------------------------------

  class LiquidHoldupDeckTest : public UserDataTest {};

  TEST_F(LiquidHoldupDeckTest, ChecksTheCondensingComponent) {
    AddComponents({"Nitrogen", "Water", "Methanol"});
    std::string err;
    EXPECT_TRUE(data.fluid.HoldupChecks(err)) << err;  // off

    data.fluid.holdup_.SetEnabled("Water", true);
    err.clear();
    EXPECT_TRUE(data.fluid.HoldupChecks(err)) << err;

    // A second condensing component.
    data.fluid.holdup_.SetEnabled("Methanol", true);
    err.clear();
    EXPECT_FALSE(data.fluid.HoldupChecks(err));
    EXPECT_NE(err.find("Only one component"), std::string::npos) << err;
    data.fluid.holdup_.SetEnabled("Methanol", false);

    // No liquid data.
    data.fluid.holdup_.SetEnabled("Water", false);
    data.fluid.holdup_.SetEnabled("Nitrogen", true);
    err.clear();
    EXPECT_FALSE(data.fluid.HoldupChecks(err));
    EXPECT_NE(err.find("Nitrogen"), std::string::npos) << err;
    data.fluid.holdup_.SetEnabled("Nitrogen", false);
    data.fluid.holdup_.SetEnabled("Water", true);

    // The wall film and the hold-up must condense the same component.
    data.fluid.wall_film_.SetEnabled("Methanol", true);
    err.clear();
    EXPECT_FALSE(data.fluid.HoldupChecks(err));
    EXPECT_NE(err.find("same component"), std::string::npos) << err;
    data.fluid.wall_film_.SetEnabled("Methanol", false);
    data.fluid.wall_film_.SetEnabled("Water", true);
    err.clear();
    EXPECT_TRUE(data.fluid.HoldupChecks(err)) << err;
    data.fluid.wall_film_.SetEnabled("Water", false);

    // f_c > 0, L_eps > 0, L_max >= 0 (0 = auto).
    data.fluid.holdup_.rate_multiplier = 0.0;
    err.clear();
    EXPECT_FALSE(data.fluid.HoldupChecks(err));
    EXPECT_NE(err.find("rate multiplier"), std::string::npos) << err;
    data.fluid.holdup_.rate_multiplier = 1.0;
    data.fluid.holdup_.evaporation_holdup = 0.0;
    err.clear();
    EXPECT_FALSE(data.fluid.HoldupChecks(err));
    EXPECT_NE(err.find("evaporation hold-up"), std::string::npos) << err;
    data.fluid.holdup_.evaporation_holdup = 1e-3;
    data.fluid.holdup_.max_holdup = -1.0;
    err.clear();
    EXPECT_FALSE(data.fluid.HoldupChecks(err));
    EXPECT_NE(err.find("maximum liquid hold-up"), std::string::npos) << err;
    data.fluid.holdup_.max_holdup = 0.0;
    err.clear();
    EXPECT_TRUE(data.fluid.HoldupChecks(err)) << err;

    // A negative initial hold-up (with a valid composition).
    AddInitialConditions(1.0e5, 300.0, 300.0, {{"Nitrogen", 1.0}, {"Water", 0.0}, {"Methanol", 0.0}});
    data.ic.liquid_holdup = -1.0;
    err.clear();
    EXPECT_FALSE(data.ic.PerformChecks(data.fluid, err));
    EXPECT_NE(err.find("initial.liquid_holdup"), std::string::npos) << err;
    data.ic.liquid_holdup = 0.0;

    // Removing the component switches its hold-up off.
    data.fluid.RemoveComponent("Water");
    EXPECT_FALSE(data.fluid.holdup_.Any());
  }

  TEST(LiquidHoldupChecks, RefusesAComponentWithoutASaturationCurve) {
    Fluid fluid;
    fluid.components_ = {"NotAComponent"};
    fluid.holdup_.SetEnabled("NotAComponent", true);
    std::string err;
    EXPECT_FALSE(fluid.HoldupChecks(err));
    EXPECT_NE(err.find("no saturation curve"), std::string::npos) << err;
  }

  // ---- equation layout ------------------------------------------------------------

  // The hold-up is registered last (after the wall film) and only when on, as
  // a packed-cell unknown named "L" by the Jacobian check.
  TEST_F(LiquidHoldupDeckTest, RegisteredAfterEveryOtherFieldOnlyWhenOn) {
    AddComponents({"Nitrogen", "Water"});
    AddLayer("Inert");
    AddInitialConditions(1.0e5, 300.0, 300.0, {{"Nitrogen", 1.0}, {"Water", 0.0}});
    Equations eq;
    data.Initialise(eq);
    EXPECT_FALSE(eq.HasLiquidHoldup());
    const size_t n_off = eq.GetEquations().size();

    data.fluid.holdup_.SetEnabled("Water", true);
    data.fluid.wall_film_.SetEnabled("Water", true);
    data.ic.liquid_holdup = 2.0;
    data.Initialise(eq);
    const Equations& on = eq;
    ASSERT_TRUE(on.HasLiquidHoldup());
    EXPECT_EQ(on.LiquidHoldupComponent(), "Water");
    const auto& eqs = on.GetEquations();
    ASSERT_EQ(eqs.size(), n_off + 2);
    EXPECT_EQ(eqs[n_off], &on.wall_liquid_film);
    EXPECT_EQ(eqs[n_off + 1], &on.liquid_holdup);
    EXPECT_EQ(on.liquid_holdup.GetEquationType(), EquationType::Differential);
    for (double L : on.liquid_holdup.var) EXPECT_DOUBLE_EQ(L, 2.0);
  }

  // ---- round trips ---------------------------------------------------------------

  void MakeDeck(UserData& data) {
    data.fluid.AddComponent("Nitrogen");
    data.fluid.AddComponent("Water");
    data.fluid.holdup_.SetEnabled("Water", true);
    data.fluid.holdup_.rate_multiplier = 20.0;
    data.fluid.holdup_.evaporation_holdup = 5e-3;
    data.fluid.holdup_.max_holdup = 300.0;
    data.ic.liquid_holdup = 12.5;
    data.settings.warnings_.liquid_holdup = false;
  }

  TEST(LiquidHoldupRoundTrip, CerealKeepsTheHoldupSettings) {
    UserData a;
    MakeDeck(a);
    std::string json;
    json = adsim::test::V1DeckText(a, "simulation");
    UserData b;
    LoadFromString(b, json);
    EXPECT_TRUE(b.fluid.holdup_.Enabled("Water"));
    EXPECT_FALSE(b.fluid.holdup_.Enabled("Nitrogen"));
    EXPECT_DOUBLE_EQ(b.fluid.holdup_.rate_multiplier.Get(), 20.0);
    EXPECT_DOUBLE_EQ(b.fluid.holdup_.evaporation_holdup.Get(), 5e-3);
    EXPECT_DOUBLE_EQ(b.fluid.holdup_.max_holdup.Get(), 300.0);
    EXPECT_DOUBLE_EQ(b.ic.liquid_holdup.Get(), 12.5);
    EXPECT_FALSE(b.settings.warnings_.liquid_holdup);
    std::string once, twice;
    once = adsim::test::V1DeckText(b, "simulation");
    UserData c;
    LoadFromString(c, once);
    twice = adsim::test::V1DeckText(c, "simulation");
    EXPECT_EQ(once, twice);
  }

  // A deck from before the hold-up (Fluid 5, InitialConditions 4,
  // WarningSettings 6) loads with it off and the warning on.
  TEST(LiquidHoldupRoundTrip, OldVersionsLoadWithTheHoldupOff) {
    UserData a;
    MakeDeck(a);
    std::string json;
    json = adsim::test::V1DeckText(a, "simulation");
    auto drop = [&](const std::string& key) {
      const size_t at = json.find("\"" + key + "\"");
      ASSERT_NE(at, std::string::npos) << key;
      size_t start = json.rfind(',', at);
      size_t end = at;
      int depth = 0;
      for (; end < json.size(); ++end) {
        const char ch = json[end];
        if (ch == '[' || ch == '{') ++depth;
        else if (ch == ']' || ch == '}') {
          if (depth == 0) break;
          --depth;
        } else if (ch == ',' && depth == 0) break;
      }
      json.erase(start, end - start);
    };
    for (const char* key : {"Holdup_Components", "Holdup_Rate_Multiplier", "Holdup_Evaporation_Holdup",
                            "Holdup_Max_Holdup", "Initial_Liquid_Holdup", "Liquid_Holdup", "Energy_Balance",
                            "Phase", "Liquid_Reference_Temperature",
                            "Liquid_Reference_Pressure", "Liquid_Molar_Volume", "Liquid_Expansivity",
                            "Liquid_Compressibility", "Liquid_Association_Factor", "Solute_Molar_Volume", "User_Components",
                            "Solute_Diffusivity", "Component_Abstol"})
      drop(key);
    auto set_version = [&](const std::string& section, int from, int to) {
      const size_t s = json.find("\"" + section + "\"");
      ASSERT_NE(s, std::string::npos) << section;
      const std::string key = "\"cereal_class_version\": " + std::to_string(from);
      const size_t v = json.find(key, s);
      ASSERT_NE(v, std::string::npos) << section;
      json.replace(v, key.size(), "\"cereal_class_version\": " + std::to_string(to));
    };
    set_version("Fluid", 8, 5);
    set_version("Initial_Conditions", 5, 4);
    set_version("Warnings", 8, 6);
    UserData b;
    LoadFromString(b, json);
    EXPECT_FALSE(b.fluid.holdup_.Any());
    EXPECT_DOUBLE_EQ(b.fluid.holdup_.rate_multiplier.Get(), LiquidHoldupCondensation::kDefaultRateMultiplier);
    EXPECT_DOUBLE_EQ(b.fluid.holdup_.evaporation_holdup.Get(), LiquidHoldupCondensation::kDefaultEvaporationHoldup);
    EXPECT_DOUBLE_EQ(b.fluid.holdup_.max_holdup.Get(), LiquidHoldupCondensation::kDefaultMaxHoldup);
    EXPECT_DOUBLE_EQ(b.ic.liquid_holdup.Get(), 0.0);
    EXPECT_TRUE(b.settings.warnings_.liquid_holdup);
  }

  TEST(LiquidHoldupRoundTrip, RegistryLeaves) {
    UserData data;
    data.fluid.AddComponent("Nitrogen");
    data.fluid.AddComponent("Water");
    ParameterRegistry reg(data);
    for (const char* path : {"condensation.holdup.enabled[Water]", "condensation.holdup.enabled[Nitrogen]",
                             "condensation.holdup.rate_multiplier", "condensation.holdup.evaporation_holdup",
                             "condensation.holdup.max_holdup", "initial.liquid_holdup", "settings.warn_liquid_holdup"})
      EXPECT_NE(reg.Find(path), nullptr) << path;
    EXPECT_EQ(reg.Find("condensation.holdup.enabled[Water]")->GetValue(), 0.0);
    reg.Find("condensation.holdup.enabled[Water]")->SetValue(1.0);
    EXPECT_TRUE(data.fluid.holdup_.Enabled("Water"));
    reg.Find("condensation.holdup.rate_multiplier")->SetValue(10.0);
    reg.Find("condensation.holdup.evaporation_holdup")->SetValue(2e-3);
    reg.Find("condensation.holdup.max_holdup")->SetValue(250.0);
    reg.Find("initial.liquid_holdup")->SetValue(3.0);
    EXPECT_DOUBLE_EQ(data.fluid.holdup_.rate_multiplier.Get(), 10.0);
    EXPECT_DOUBLE_EQ(data.fluid.holdup_.evaporation_holdup.Get(), 2e-3);
    EXPECT_DOUBLE_EQ(data.fluid.holdup_.max_holdup.Get(), 250.0);
    EXPECT_DOUBLE_EQ(data.ic.liquid_holdup.Get(), 3.0);
    EXPECT_EQ(reg.Find("condensation.holdup.evaporation_holdup")->Info().unit, "mol/m3");
    EXPECT_EQ(reg.Find("condensation.holdup.max_holdup")->Info().unit, "mol/m3");
    EXPECT_EQ(reg.Find("initial.liquid_holdup")->Info().unit, "mol/m3");
    reg.Find("condensation.holdup.enabled[Water]")->SetValue(0.0);
    EXPECT_FALSE(data.fluid.holdup_.Any());
  }

  TEST(LiquidHoldupRoundTrip, DeckViewShowsTheLeaves) {
    UserData data;
    MakeDeck(data);
    namespace rj = CEREAL_RAPIDJSON_NAMESPACE;
    rj::Document view;
    view.Parse(DeckView(data).c_str());
    ASSERT_FALSE(view.HasParseError());
    EXPECT_EQ(view["other"]["values"].Size(), 0u);
    std::map<std::string, const rj::Value*> by_path;
    for (const auto& v : view["condensation"]["values"].GetArray()) by_path[v["path"].GetString()] = &v;
    for (const char* path : {"condensation.holdup.enabled[Water]", "condensation.holdup.rate_multiplier",
                             "condensation.holdup.evaporation_holdup", "condensation.holdup.max_holdup"})
      EXPECT_TRUE(by_path.count(path)) << path;
    EXPECT_DOUBLE_EQ((*by_path["condensation.holdup.max_holdup"])["value"].GetDouble(), 300.0);
    bool found_ic = false;
    for (const auto& v : view["initial_conditions"]["values"].GetArray())
      if (std::string(v["path"].GetString()) == "initial.liquid_holdup") {
        found_ic = true;
        EXPECT_DOUBLE_EQ(v["value"].GetDouble(), 12.5);
      }
    EXPECT_TRUE(found_ic);
  }

}  // namespace
}  // namespace adsim
