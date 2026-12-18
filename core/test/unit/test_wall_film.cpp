/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The wall liquid film (equations/wall_film.h, Fluid::wall_film_): the
// smooth condensation / evaporation switch, the Chilton-Colburn coefficient,
// the deck checks, and the round trips through the cereal archive and the
// parameter registry.

#include <cmath>
#include <map>
#include <string>

#include <gtest/gtest.h>

#include "../fixtures/user_data_test.h"
#include "adsim/equations/wall_film.h"
#include "adsim/objects/user_data.h"
#include "adsim/objects/deck_view.h"
#include <cereal/external/rapidjson/document.h>
#include "adsim/objects/liquid_properties.h"
#include "adsim/parameters/parameter_registry.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

  // ---- the switch ------------------------------------------------------------

  // F = d phi and dF/dd are continuous across d = 0 (c_w = c_sat), for a dry,
  // a thin and a thick film.
  TEST(WallFilmSwitch, DrivingForceAndItsSlopeAreContinuousAtSaturation) {
    const double L_eps = 1e-3, eps = 1e-3;
    for (double L : {0.0, 1e-4, 1e-3, 1.0}) {
      auto F = [&](double d) { return wall_film::DrivingForce(d, L, L_eps, eps); };
      // Value: the limits from both sides meet.
      const double h = 1e-9;
      EXPECT_NEAR(F(-h), F(h), 1e-8) << "L = " << L;
      // Slope: one-sided difference quotients agree, and lie in [g, 1].
      const double s = 1e-6;
      const double left = (F(0.0) - F(-s)) / s;
      const double right = (F(s) - F(0.0)) / s;
      EXPECT_NEAR(left, right, 1e-2) << "L = " << L;
      const double g = wall_film::EvaporationFraction(L, L_eps);
      EXPECT_GE(left, g - 1e-9);
      EXPECT_LE(right, 1.0 + 1e-9);
      // The second difference is bounded (no kink): curvature of order 1 / eps.
      const double curvature = (F(s) - 2 * F(0.0) + F(-s)) / (s * s);
      EXPECT_LT(std::abs(curvature), 1.0 / eps) << "L = " << L;
    }
  }

  TEST(WallFilmSwitch, CondensesAlwaysEvaporatesOnlyFromAFilm) {
    const double L_eps = 1e-3, eps = 1e-3;
    // Far above saturation: phi = 1, whatever the film.
    for (double L : {0.0, 1e-3, 10.0}) EXPECT_NEAR(wall_film::Switch(0.1, L, L_eps, eps), 1.0, 1e-12);
    // Far below saturation: phi = L / (L + L_eps).
    for (double L : {0.0, 1e-4, 1e-3, 10.0})
      EXPECT_NEAR(wall_film::Switch(-0.1, L, L_eps, eps), L / (L + L_eps), 1e-12) << "L = " << L;
    // A dry wall never evaporates: F >= 0 for every driving force.
    for (double d : {-1.0, -1e-2, -1e-3, -1e-4, 0.0, 1e-4})
      EXPECT_GE(wall_film::DrivingForce(d, 0.0, L_eps, eps), 0.0) << "d = " << d;
    // A small undershoot of the hold-up turns evaporation into condensation
    // (the film is pushed back to zero).
    EXPECT_GT(wall_film::DrivingForce(-0.1, -1e-6, L_eps, eps), 0.0);
    EXPECT_TRUE(std::isfinite(wall_film::DrivingForce(-0.1, -1.0, L_eps, eps)));
  }

  // ---- the Chilton-Colburn coefficient ----------------------------------------

  // h / h_m = rho c_p Le^(2/3) (Chilton and Colburn 1934; Incropera et al.,
  // Fundamentals of Heat and Mass Transfer, Sec. 6.7). Reference: air with
  // water vapour at 300 K, from Incropera's tables: air rho = 1.1614 kg/m3,
  // c_p = 1007 J/(kg K), alpha = 22.5e-6 m2/s (Table A.4); water vapour in
  // air D_AB = 0.26e-4 m2/s (Table A.8). Le = alpha / D = 0.865 and
  // rho c_p Le^(2/3) = 1062 J/(m3 K): h = 20 W/(m2 K) gives h_m = 0.01883 m/s.
  TEST(WallFilmCoefficient, ChiltonColburnMatchesTheAirWaterReference) {
    const double rho_cp = 1.1614 * 1007.0;
    const double Le = 22.5e-6 / 0.26e-4;
    EXPECT_NEAR(Le, 0.865, 1e-3);
    EXPECT_NEAR(rho_cp * std::cbrt(Le * Le), 1062.0, 1.0);
    EXPECT_NEAR(wall_film::MassTransferCoefficient(20.0, rho_cp, Le, 1.0), 0.01883, 2e-5);
    // Linear in h and in the multiplier; zero without heat transfer.
    EXPECT_NEAR(wall_film::MassTransferCoefficient(40.0, rho_cp, Le, 0.5), 0.01883, 2e-5);
    EXPECT_EQ(wall_film::MassTransferCoefficient(0.0, rho_cp, Le, 1.0), 0.0);
    // Le = 1 (Lewis relation): h_m = h / (rho c_p).
    EXPECT_DOUBLE_EQ(wall_film::MassTransferCoefficient(10.0, 1000.0, 1.0, 1.0), 0.01);
  }

  // ---- deck checks -------------------------------------------------------------

  class WallFilmDeckTest : public UserDataTest {};

  TEST_F(WallFilmDeckTest, ChecksTheCondensingComponents) {
    AddComponents({"Nitrogen", "Water", "Methanol"});
    std::string err;
    EXPECT_TRUE(data.fluid.WallFilmChecks(err)) << err;  // off

    data.fluid.wall_film_.SetEnabled("Water", true);
    err.clear();
    EXPECT_TRUE(data.fluid.WallFilmChecks(err)) << err;

    // A second condensing component.
    data.fluid.wall_film_.SetEnabled("Methanol", true);
    err.clear();
    EXPECT_FALSE(data.fluid.WallFilmChecks(err));
    EXPECT_NE(err.find("Only one component"), std::string::npos) << err;
    data.fluid.wall_film_.SetEnabled("Methanol", false);

    // No liquid data (nitrogen has a saturation curve but no liquid fits).
    data.fluid.wall_film_.SetEnabled("Water", false);
    data.fluid.wall_film_.SetEnabled("Nitrogen", true);
    err.clear();
    EXPECT_FALSE(data.fluid.WallFilmChecks(err));
    EXPECT_NE(err.find("Nitrogen"), std::string::npos) << err;
    data.fluid.wall_film_.SetEnabled("Nitrogen", false);
    data.fluid.wall_film_.SetEnabled("Water", true);

    // Non-positive multiplier and hold-up.
    data.fluid.wall_film_.rate_multiplier = 0.0;
    err.clear();
    EXPECT_FALSE(data.fluid.WallFilmChecks(err));
    EXPECT_NE(err.find("rate multiplier"), std::string::npos) << err;
    data.fluid.wall_film_.rate_multiplier = 1.0;
    data.fluid.wall_film_.evaporation_holdup = -1e-3;
    err.clear();
    EXPECT_FALSE(data.fluid.WallFilmChecks(err));
    EXPECT_NE(err.find("evaporation hold-up"), std::string::npos) << err;
    data.fluid.wall_film_.evaporation_holdup = 1e-3;

    // Removing the component switches its film off.
    data.fluid.RemoveComponent("Water");
    EXPECT_FALSE(data.fluid.wall_film_.Any());
  }

  // A component without a saturation curve cannot condense.
  TEST(WallFilmChecks, RefusesAComponentWithoutASaturationCurve) {
    Fluid fluid;
    fluid.components_ = {"NotAComponent"};
    fluid.wall_film_.SetEnabled("NotAComponent", true);
    std::string err;
    EXPECT_FALSE(fluid.WallFilmChecks(err));
    EXPECT_NE(err.find("no saturation curve"), std::string::npos) << err;
    for (const auto& c : kComponentProperties) {
      if (c.p_sat.valid) continue;
      Fluid f;
      f.components_ = {std::string(c.name)};
      f.wall_film_.SetEnabled(std::string(c.name), true);
      err.clear();
      EXPECT_FALSE(f.WallFilmChecks(err)) << c.name;
    }
  }

  // ---- round trips ---------------------------------------------------------------

  void MakeDeck(UserData& data) {
    data.fluid.AddComponent("Nitrogen");
    data.fluid.AddComponent("Water");
    data.fluid.wall_film_.SetEnabled("Water", true);
    data.fluid.wall_film_.rate_multiplier = 2.5;
    data.fluid.wall_film_.evaporation_holdup = 4e-3;
    data.ic.wall_liquid_film = 0.125;
  }

  TEST(WallFilmRoundTrip, CerealKeepsTheFilmSettings) {
    UserData a;
    MakeDeck(a);
    std::string json;
    json = adsim::test::V1DeckText(a, "simulation");
    UserData b;
    LoadFromString(b, json);
    EXPECT_TRUE(b.fluid.wall_film_.Enabled("Water"));
    EXPECT_FALSE(b.fluid.wall_film_.Enabled("Nitrogen"));
    EXPECT_DOUBLE_EQ(b.fluid.wall_film_.rate_multiplier.Get(), 2.5);
    EXPECT_DOUBLE_EQ(b.fluid.wall_film_.evaporation_holdup.Get(), 4e-3);
    EXPECT_DOUBLE_EQ(b.ic.wall_liquid_film.Get(), 0.125);
    // A second load and save changes nothing (the first load also normalises
    // unrelated parts of a freshly built deck, as every load does).
    std::string once, twice;
    once = adsim::test::V1DeckText(b, "simulation");
    UserData c;
    LoadFromString(c, once);
    twice = adsim::test::V1DeckText(c, "simulation");
    EXPECT_EQ(once, twice);
    EXPECT_TRUE(c.fluid.wall_film_.Enabled("Water"));
  }

  // A deck from before the film (Fluid 4, InitialConditions 3) loads with it off.
  TEST(WallFilmRoundTrip, OldVersionsLoadWithTheFilmOff) {
    UserData a;
    MakeDeck(a);
    std::string json;
    json = adsim::test::V1DeckText(a, "simulation");
    auto drop = [&](const std::string& key) {
      const size_t at = json.find("\"" + key + "\"");
      ASSERT_NE(at, std::string::npos) << key;
      // From the preceding comma to the end of the value (the next comma or brace
      // outside brackets/braces).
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
    drop("Wall_Film_Components");
    drop("Wall_Film_Rate_Multiplier");
    drop("Wall_Film_Evaporation_Holdup");
    drop("Initial_Wall_Liquid_Film");
    // The liquid hold-up's fields of the later versions (Fluid 6,
    // InitialConditions 5).
    drop("Holdup_Components");
    drop("Holdup_Rate_Multiplier");
    drop("Holdup_Evaporation_Holdup");
    drop("Holdup_Max_Holdup");
    drop("Initial_Liquid_Holdup");
    for (const char* key : {"Phase", "Liquid_Reference_Temperature", "Liquid_Reference_Pressure",
                            "Liquid_Molar_Volume", "Liquid_Expansivity", "Liquid_Compressibility",
                            "Liquid_Association_Factor", "Solute_Molar_Volume", "User_Components",
                            "Solute_Diffusivity", "Component_Abstol"})
      drop(key);
    // The class versions: the first occurrence of each class writes it.
    auto set_version = [&](const std::string& section, int from, int to) {
      const size_t s = json.find("\"" + section + "\"");
      ASSERT_NE(s, std::string::npos) << section;
      const std::string key = "\"cereal_class_version\": " + std::to_string(from);
      const size_t v = json.find(key, s);
      ASSERT_NE(v, std::string::npos) << section;
      json.replace(v, key.size(), "\"cereal_class_version\": " + std::to_string(to));
    };
    set_version("Fluid", 8, 4);
    set_version("Initial_Conditions", 5, 3);
    UserData b;
    LoadFromString(b, json);
    EXPECT_FALSE(b.fluid.wall_film_.Any());
    EXPECT_DOUBLE_EQ(b.fluid.wall_film_.rate_multiplier.Get(), WallFilmCondensation::kDefaultRateMultiplier);
    EXPECT_DOUBLE_EQ(b.fluid.wall_film_.evaporation_holdup.Get(), WallFilmCondensation::kDefaultEvaporationHoldup);
    EXPECT_DOUBLE_EQ(b.ic.wall_liquid_film.Get(), 0.0);
  }

  TEST(WallFilmRoundTrip, RegistryLeaves) {
    UserData data;
    data.fluid.AddComponent("Nitrogen");
    data.fluid.AddComponent("Water");
    ParameterRegistry reg(data);
    for (const char* path : {"condensation.wall_film.enabled[Water]", "condensation.wall_film.enabled[Nitrogen]",
                             "condensation.wall_film.rate_multiplier", "condensation.wall_film.evaporation_holdup",
                             "initial.wall_liquid_film"})
      EXPECT_NE(reg.Find(path), nullptr) << path;
    EXPECT_FALSE(reg.Find("condensation.wall_film.enabled[Water]")->GetValue() != 0.0);
    reg.Find("condensation.wall_film.enabled[Water]")->SetValue(1.0);
    EXPECT_TRUE(data.fluid.wall_film_.Enabled("Water"));
    reg.Find("condensation.wall_film.rate_multiplier")->SetValue(3.0);
    reg.Find("condensation.wall_film.evaporation_holdup")->SetValue(2e-3);
    reg.Find("initial.wall_liquid_film")->SetValue(0.5);
    EXPECT_DOUBLE_EQ(data.fluid.wall_film_.rate_multiplier.Get(), 3.0);
    EXPECT_DOUBLE_EQ(data.fluid.wall_film_.evaporation_holdup.Get(), 2e-3);
    EXPECT_DOUBLE_EQ(data.ic.wall_liquid_film.Get(), 0.5);
    EXPECT_EQ(reg.Find("condensation.wall_film.evaporation_holdup")->Info().unit, "mol/m2");
    EXPECT_EQ(reg.Find("initial.wall_liquid_film")->Info().unit, "mol/m2");
    reg.Find("condensation.wall_film.enabled[Water]")->SetValue(0.0);
    EXPECT_FALSE(data.fluid.wall_film_.Any());
  }

  // The deck view shows the leaves under its "condensation" node (nothing
  // under "other"), with the registry's values.
  TEST(WallFilmRoundTrip, DeckViewShowsTheCondensationNode) {
    UserData data;
    MakeDeck(data);
    namespace rj = CEREAL_RAPIDJSON_NAMESPACE;
    rj::Document view;
    view.Parse(DeckView(data).c_str());
    ASSERT_FALSE(view.HasParseError());
    ASSERT_TRUE(view.HasMember("condensation"));
    EXPECT_EQ(view["other"]["values"].Size(), 0u);
    std::map<std::string, const rj::Value*> by_path;
    for (const auto& v : view["condensation"]["values"].GetArray()) by_path[v["path"].GetString()] = &v;
    ASSERT_TRUE(by_path.count("condensation.wall_film.enabled[Water]"));
    ASSERT_TRUE(by_path.count("condensation.wall_film.rate_multiplier"));
    ASSERT_TRUE(by_path.count("condensation.wall_film.evaporation_holdup"));
    EXPECT_DOUBLE_EQ((*by_path["condensation.wall_film.rate_multiplier"])["value"].GetDouble(), 2.5);
    bool found_ic = false;
    for (const auto& v : view["initial_conditions"]["values"].GetArray())
      if (std::string(v["path"].GetString()) == "initial.wall_liquid_film") {
        found_ic = true;
        EXPECT_DOUBLE_EQ(v["value"].GetDouble(), 0.125);
      }
    EXPECT_TRUE(found_ic);
  }

}  // namespace
}  // namespace adsim
