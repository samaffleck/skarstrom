/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The tapered bed shape (TaperedBed): a cone whose diameter is linear over the
// packed bed. Its cells against the closed forms of a frustum, the deck checks,
// the registry, the deck file and the deck view.

#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <string>

#include <gtest/gtest.h>
#include <cereal/external/rapidjson/document.h>

#include "../integration/cycle_state_decks.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/deck_view.h"
#include "adsim/objects/reactor.h"
#include "adsim/objects/user_data.h"
#include "adsim/objects/wall_design.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/solver/cost_estimator.h"

namespace adsim {
namespace {

using namespace test_decks;
constexpr double kPi = std::numbers::pi;
constexpr double kBottom = 0.1, kTop = 0.25;  // [m], over a bed of 1 m

double Diameter(double z) { return kBottom + (kTop - kBottom) * z; }
double Frustum(double d0, double d1, double h) { return kPi * h * (d0 * d0 + d0 * d1 + d1 * d1) / 12.0; }

// Two layers (0.6 m of 6 cells, 0.4 m of 8 cells): the slope of the cone does
// not change at the interface.
UserData Tapered(double bottom = kBottom, double top = kTop) {
  UserData data = TwoLayerDeck(6, 8);
  build::SetBedShape(data, "tapered");
  auto& shape = std::get<TaperedBed>(data.bed.shape_);
  shape.bottom_diameter = bottom;
  shape.top_diameter = top;
  return data;
}

// The text a load and a save give: a deck built in code gains the defaults that
// every load adds.
std::string SavedOnceLoaded(UserData& data) {
  UserData loaded;
  LoadDeck(loaded, SaveDeck(data));
  return SaveDeck(loaded);
}

TEST(TaperedBed, CellsAreFrustaOfOneCone) {
  UserData data = Tapered();
  Equations eq;
  std::string error;
  ASSERT_TRUE(data.EvaluateAllExpressions(error) && data.PerformChecks(error)) << error;
  data.Initialise(eq);
  const DomainVectors& dv = eq.domain_vectors;
  EXPECT_FALSE(dv.uniform_area);
  ASSERT_EQ(dv.bed_cell_indices.size(), 14u);
  double z = 0.0, volume = 0.0, mass = 0.0;
  for (int i : dv.bed_cell_indices) {
    const double d0 = Diameter(z), d1 = Diameter(z + dv.cell_width[i]);
    EXPECT_NEAR(dv.face_area[i - 1], 0.25 * kPi * d0 * d0, 1e-14) << i;
    EXPECT_NEAR(dv.face_area[i], 0.25 * kPi * d1 * d1, 1e-14) << i;
    EXPECT_NEAR(dv.volume[i], Frustum(d0, d1, dv.cell_width[i]), 1e-15) << i;
    EXPECT_NEAR(dv.di[i], std::sqrt(4.0 * dv.area[i] / kPi), 1e-14) << i;
    z += dv.cell_width[i];
    volume += dv.volume[i];
    mass += dv.volume[i] * dv.bulk_density[i];
  }
  EXPECT_NEAR(z, 1.0, 1e-14);
  const double exact = Frustum(kBottom, kTop, 1.0);
  EXPECT_NEAR(volume, exact, 1e-13 * exact);
  EXPECT_NEAR(data.bed.GetPackedVolume(), exact, 1e-13 * exact);
  EXPECT_NEAR(data.bed.GetArea() * data.bed.GetLength(), exact, 1e-13 * exact);
  EXPECT_NEAR(GetAdsorbentMass(data.bed, data.adsorbent_directory), mass, 1e-13 * mass);
}

TEST(TaperedBed, ChecksRefuseABadDiameterAndAStructuredLayer) {
  std::string error;
  {
    UserData data = Tapered(0.0, -0.1);
    EXPECT_FALSE(data.bed.PerformChecks(data.adsorbent_directory, error));
    EXPECT_NE(error.find("The bottom diameter of the tapered bed is 0 m"), std::string::npos) << error;
    EXPECT_NE(error.find("The top diameter of the tapered bed is -0.1 m"), std::string::npos) << error;
  }
  UserData data = Tapered();
  error.clear();
  ASSERT_TRUE(data.bed.PerformChecks(data.adsorbent_directory, error)) << error;
  auto& layer = data.bed.layers_.layers_[1];
  build::SetLayerKind(data, layer.id_, "monolith");
  // The closures of a channel, so that the shape is the only fault.
  build::SetDispersion(data, layer.id_, "constant");
  build::SetHeatDispersion(data, layer.id_, "constant");
  build::SetInternalHeatTransfer(data, layer.id_, "constant");
  EXPECT_FALSE(data.bed.PerformChecks(data.adsorbent_directory, error));
  EXPECT_NE(error.find("a tapered bed holds packed layers only"), std::string::npos) << error;
  build::SetBedShape(data, "cylinder");
  error.clear();
  EXPECT_TRUE(data.bed.PerformChecks(data.adsorbent_directory, error)) << error;
}

TEST(TaperedBed, VesselCostTakesTheLateralAreaOfTheCone) {
  const VesselCost cost;
  UserData data = Tapered();
  const auto& wall = data.bed.wall_;
  const double steel = wall.thickness_ * GetWallMaterialProperties(wall.material).density;  // [kg/m2]
  const double price = kVesselMaterialCost.at(wall.material) * cost.installation_factor;    // [1/kg]
  const double slant = std::sqrt(1.0 + 0.25 * (kTop - kBottom) * (kTop - kBottom));
  const double lateral = 0.5 * kPi * (kBottom + kTop) * slant;
  const double heads = 1.09 * 0.25 * kPi * (kBottom * kBottom + kTop * kTop);
  const double exact = (lateral + heads) * steel * price;
  EXPECT_NEAR(cost.CalculateCost(data.bed), exact, 1e-13 * exact);
}

// The shapes of a constant area keep their cost bit for bit: the expression
// with one diameter.
TEST(TaperedBed, VesselCostOfTheOtherShapesIsUnchanged) {
  const VesselCost cost;
  for (const char* kind : {"cylinder", "square", "rectangle"}) {
    UserData data = TwoLayerDeck(6, 8);
    build::SetBedShape(data, kind);
    const auto& bed = data.bed;
    const double D = bed.GetHydraulicDiameter(), t_w = bed.wall_.thickness_;
    const double rho = GetWallMaterialProperties(bed.wall_.material).density;
    double L = 0.0;
    for (const auto& layer : bed.layers_.layers_) L += layer.domain_.length;
    const double mass_shell = std::numbers::pi * D * L * t_w * rho;
    const double mass_heads = 2.0 * 1.09 * (std::numbers::pi / 4.0) * D * D * t_w * rho;
    const double vessel_mass = mass_shell + mass_heads;
    const double cost_per_kg = kVesselMaterialCost.at(bed.wall_.material);
    EXPECT_EQ(cost.CalculateCost(bed), vessel_mass * cost_per_kg * cost.installation_factor) << kind;
  }
}

TEST(TaperedBed, HasNoWallDesign) {
  EXPECT_FALSE(WallDesignInputFor(Tapered().bed).has_value());
}

TEST(TaperedBed, RegistryAndDeckFileRoundTrip) {
  UserData data = Tapered();
  ParameterRegistry reg(data);
  EXPECT_EQ(reg.Find("bed.diameter"), nullptr);
  for (const char* path : {"bed.bottom_diameter", "bed.top_diameter"}) {
    ASSERT_NE(reg.Find(path), nullptr) << path;
    EXPECT_EQ(reg.Get(path).Info().unit, "m");
  }
  reg.Get("bed.bottom_diameter").SetText("0.08");
  reg.Get("bed.top_diameter").SetText("12 [cm]");
  data.EvaluateAllExpressions();
  const std::string text = SavedOnceLoaded(data);
  UserData back;
  DeckLoadReport report;
  LoadDeck(back, text, &report);
  EXPECT_EQ(report.source_format_version, kDeckFormatVersion);
  const auto* shape = std::get_if<TaperedBed>(&back.bed.shape_);
  ASSERT_NE(shape, nullptr);
  EXPECT_DOUBLE_EQ(shape->bottom_diameter.Get(), 0.08);
  EXPECT_DOUBLE_EQ(shape->top_diameter.Get(), 0.12);
  EXPECT_EQ(SaveDeck(back), text);
  EXPECT_TRUE(std::holds_alternative<TaperedBed>(data.Clone().bed.shape_));
}

// Version 7 only adds a shape: a version 6 file gives the same deck, no note.
TEST(TaperedBed, AVersion6FileLoadsWithoutAChange) {
  UserData data = TwoLayerDeck(6, 8);
  const std::string now = SavedOnceLoaded(data);
  std::string old = now;
  const std::string key = "\"format_version\": ";
  const size_t at = old.find(key + std::to_string(kDeckFormatVersion));
  ASSERT_NE(at, std::string::npos);
  old.replace(at, key.size() + 1, key + "6");
  UserData back;
  DeckLoadReport report;
  LoadDeck(back, old, &report);
  EXPECT_EQ(report.source_format_version, 6);
  EXPECT_TRUE(report.notes.empty());
  EXPECT_EQ(SaveDeck(back), now);
}

TEST(TaperedBed, DeckViewGivesTheVolumeAndTheMass) {
  auto derived = [](UserData& data) {
    CEREAL_RAPIDJSON_NAMESPACE::Document view;
    view.Parse(DeckView(data).c_str());
    EXPECT_FALSE(view.HasParseError());
    std::map<std::string, double> out;
    for (const auto& e : view["bed"]["derived"].GetArray())
      out[e["key"].GetString()] = e["value"].IsNumber() ? e["value"].GetDouble() : -1.0;
    return out;
  };
  UserData data = Tapered();
  data.EvaluateAllExpressions();
  auto d = derived(data);
  ASSERT_EQ(d.size(), 2u);
  EXPECT_NEAR(d.at("bed_volume"), Frustum(kBottom, kTop, 1.0), 1e-12);
  const double mass = GetAdsorbentMass(data.bed, data.adsorbent_directory);
  EXPECT_NEAR(d.at("adsorbent_mass"), mass, 1e-12 * mass);
  UserData empty;  // no layer yet: null
  EXPECT_EQ(derived(empty).at("bed_volume"), -1.0);
}

}  // namespace
}  // namespace adsim
