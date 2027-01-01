/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The radial annulus bed shape (RadialAnnulusBed): rings of packing between an
// inner and an outer radius, crossed radially. Its cells and its shell against
// the closed forms, the deck checks, the wall design, the vessel cost, the
// registry, the deck file and the deck view.

#include <cmath>
#include <map>
#include <numbers>
#include <string>

#include <gtest/gtest.h>
#include <cereal/external/rapidjson/document.h>

#include "../integration/cycle_state_decks.h"
#include "adsim/equations/ambient_air.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_io.h"
#include "adsim/objects/deck_view.h"
#include "adsim/objects/reactor.h"
#include "adsim/objects/user_data.h"
#include "adsim/objects/wall_design.h"
#include "adsim/parameters/parameter_registry.h"
#include "adsim/solver/cost_estimator.h"
#include "adsim/solver/deck_warnings.h"

namespace adsim {
namespace {

using namespace test_decks;
constexpr double kPi = std::numbers::pi;
constexpr double kInner = 0.25, kDepth = 1.0, kOuter = kInner + kDepth, kHeight = 3.0;  // [m]

// Two layers, 0.6 m of 6 cells and 0.4 m of 8 cells, and a void at the top end.
UserData Annulus(RadialFlowDirection direction) {
  UserData data = TwoLayerDeck(6, 8);
  build::SetBedShape(data, "radial_annulus");
  auto& shape = std::get<RadialAnnulusBed>(data.bed.shape_);
  shape.inner_radius = kInner;
  shape.height = kHeight;
  shape.flow_direction = direction;
  return data;
}

std::string SavedOnceLoaded(UserData& data) {
  UserData loaded;
  LoadDeck(loaded, SaveDeck(data));
  return SaveDeck(loaded);
}

class RadialAnnulus : public ::testing::TestWithParam<RadialFlowDirection> {
 protected:
  bool Inward() const { return GetParam() == RadialFlowDirection::Inward; }
  double Radius(double z) const { return Inward() ? kOuter - z : kInner + z; }
};

TEST_P(RadialAnnulus, CellsAreRings) {
  UserData data = Annulus(GetParam());
  Equations eq;
  std::string error;
  ASSERT_TRUE(data.EvaluateAllExpressions(error) && data.PerformChecks(error)) << error;
  data.Initialise(eq);
  const DomainVectors& dv = eq.domain_vectors;
  EXPECT_FALSE(dv.uniform_area);
  ASSERT_EQ(dv.bed_cell_indices.size(), 14u);
  double z = 0.0, volume = 0.0, mass = 0.0;
  for (int i : dv.bed_cell_indices) {
    const double r0 = Radius(z), r1 = Radius(z + dv.cell_width[i]);
    EXPECT_NEAR(dv.face_radius[i - 1], r0, 1e-14) << i;
    EXPECT_NEAR(dv.face_radius[i], r1, 1e-14) << i;
    EXPECT_NEAR(dv.face_area[i - 1], 2.0 * kPi * r0 * kHeight, 1e-12) << i;
    EXPECT_NEAR(dv.face_area[i], 2.0 * kPi * r1 * kHeight, 1e-12) << i;
    EXPECT_NEAR(dv.volume[i], kPi * std::abs(r1 * r1 - r0 * r0) * kHeight, 1e-12) << i;
    EXPECT_NEAR(dv.area[i], dv.volume[i] / dv.cell_width[i], 1e-12) << i;
    z += dv.cell_width[i];
    volume += dv.volume[i];
    mass += dv.volume[i] * dv.bulk_density[i];
  }
  const double exact = kPi * (kOuter * kOuter - kInner * kInner) * kHeight;
  EXPECT_NEAR(volume, exact, 1e-13 * exact);
  EXPECT_NEAR(data.bed.GetPackedVolume(), exact, 1e-13 * exact);
  EXPECT_NEAR(data.bed.GetArea() * data.bed.GetLength(), exact, 1e-13 * exact);
  EXPECT_NEAR(GetAdsorbentMass(data.bed, data.adsorbent_directory), mass, 1e-13 * mass);
  // The void has the area of the bed end that it touches, and no radius.
  const int top_void = dv.top_void_cell_index;
  ASSERT_GT(top_void, 0);
  EXPECT_NEAR(dv.area[top_void], 2.0 * kPi * Radius(kDepth) * kHeight, 1e-12);
  EXPECT_TRUE(std::isnan(dv.face_radius[top_void]));
}

// One wall, the outer shell, on the outermost bed cell.
TEST_P(RadialAnnulus, TheWallIsTheOuterShell) {
  UserData data = Annulus(GetParam());
  Equations eq;
  data.EvaluateAllExpressions();
  data.Initialise(eq);
  const DomainVectors& dv = eq.domain_vectors;
  const int shell = Inward() ? dv.bed_cell_indices.front() : dv.bed_cell_indices.back();
  EXPECT_EQ(dv.shell_cell, shell);
  EXPECT_EQ(dv.WallHeight(), kHeight);
  const double t = data.bed.wall_.thickness_, r_s = kOuter + t;
  const int N = static_cast<int>(dv.volume.size());
  for (int i = 1; i < N - 1; ++i) {
    const double V = dv.volume[i], d_i = dv.di[i], d_o = dv.de[i];
    const double inner = dv.WithWallFactor(4.0 * V / d_i, i), outer = dv.WithWallFactor(4.0 * d_o * V / (d_i * d_i), i);
    const double wall = dv.WithWallFactor(V * (d_o * d_o - d_i * d_i) / (d_i * d_i), i);
    EXPECT_EQ(dv.HasNoWall(i), i != shell) << i;
    EXPECT_EQ(dv.wall_ratio_top[i], 0.0) << i;
    EXPECT_EQ(dv.wall_ratio_bottom[i], 0.0) << i;
    if (i == shell) {
      EXPECT_NEAR(inner, 2.0 * kPi * kOuter * kHeight, 1e-12);
      EXPECT_NEAR(outer, 2.0 * kPi * r_s * kHeight, 1e-12);
      EXPECT_NEAR(dv.wall_outer_area[i], outer, 1e-12);
      EXPECT_NEAR(wall, kPi * (r_s * r_s - kOuter * kOuter) * kHeight, 1e-12);
    } else {
      EXPECT_EQ(inner, 0.0) << i;
      EXPECT_EQ(dv.wall_outer_area[i], 0.0) << i;
      EXPECT_EQ(wall, 0.0) << i;
    }
  }
}

TEST_P(RadialAnnulus, ChecksRefuseWhatTheShapeDoesNotHave) {
  std::string error;
  auto passes = [&](const UserData& d) {
    error.clear();
    return d.bed.PerformChecks(d.adsorbent_directory, error);
  };
  auto says = [&](const char* text) { return error.find(text) != std::string::npos; };
  UserData data = Annulus(GetParam());
  ASSERT_TRUE(passes(data)) << error;
  auto& shape = std::get<RadialAnnulusBed>(data.bed.shape_);
  shape.inner_radius = 0.0;
  shape.height = -1.0;
  EXPECT_FALSE(passes(data));
  EXPECT_TRUE(says("The inner radius of the radial annulus bed is 0 m")) << error;
  EXPECT_TRUE(says("The height of the radial annulus bed is -1 m")) << error;
  shape.inner_radius = kInner;
  shape.height = kHeight;

  // The bed-to-wall coefficient: constant in the outermost layer. The other
  // layer does not touch the shell, so its model has no effect.
  auto& layers = data.bed.layers_.layers_;
  const size_t outer = layers[Inward() ? 0 : 1].id_, inner = layers[Inward() ? 1 : 0].id_;
  for (const auto& [kind, name] : std::map<std::string, const char*>{{"dixon", "Dixon's"}, {"leva", "Leva's"},
                                                                     {"li_finlayson", "Li and Finlayson's"},
                                                                     {"martin_nilles", "Martin and Nilles's"}}) {
    build::SetInternalHeatTransfer(data, outer, kind);
    EXPECT_FALSE(passes(data)) << kind;
    EXPECT_TRUE(says(name) && says("use a constant coefficient")) << error;
    build::SetInternalHeatTransfer(data, outer, "constant");
    build::SetInternalHeatTransfer(data, inner, kind);
    EXPECT_TRUE(passes(data)) << kind << error;
    build::SetInternalHeatTransfer(data, inner, "constant");
  }

  build::SetWallBoundary(data, "fixed");
  EXPECT_FALSE(passes(data));
  EXPECT_TRUE(says("no end to hold at a fixed temperature")) << error;
  build::SetWallBoundary(data, "zero_flux");
  ASSERT_TRUE(passes(data)) << error;

  build::SetLayerKind(data, layers[1].id_, "monolith");
  build::SetDispersion(data, layers[1].id_, "constant");
  build::SetHeatDispersion(data, layers[1].id_, "constant");
  build::SetInternalHeatTransfer(data, layers[1].id_, "constant");
  EXPECT_FALSE(passes(data));
  EXPECT_TRUE(says("a radial annulus bed holds packed layers only")) << error;
}

TEST_P(RadialAnnulus, WallDesignAndVesselCostAreThoseOfTheShell) {
  UserData data = Annulus(GetParam());
  const auto in = WallDesignInputFor(data.bed);
  ASSERT_TRUE(in.has_value());
  EXPECT_DOUBLE_EQ(in->inner_diameter, 2.0 * kOuter);
  EXPECT_DOUBLE_EQ(in->length, kHeight);

  UserData cylinder = TwoLayerDeck(6, 8);
  cylinder.bed.shape_ = CylinderBed{ExpressionParam{2.0 * kOuter}};
  cylinder.bed.layers_.layers_[0].domain_.length = 1.8;
  cylinder.bed.layers_.layers_[1].domain_.length = 1.2;
  const double cost = VesselCost{}.CalculateCost(cylinder.bed);
  EXPECT_NEAR(VesselCost{}.CalculateCost(data.bed), cost, 1e-13 * cost);
}

// Natural convection on the shell: the height of the vessel, not the radial
// depth, and only the model of the layer that touches it.
TEST_P(RadialAnnulus, NaturalConvectionReadsTheHeight) {
  UserData data = Annulus(GetParam());
  const size_t outermost = data.bed.GetOutermostLayerIndex();
  auto& layers = data.bed.layers_.layers_;
  build::SetExternalHeatTransfer(data, layers[outermost].id_, "churchill_chu_vertical");
  EXPECT_TRUE(NaturalConvectionWarnings(data.bed).empty());  // 2.5 m wide, 3 m high
  {
    // 0.14 m wide and 3 m high: too slender for a plate. A plate as high as the
    // radial depth (0.02 m) would not be.
    UserData slender = Annulus(GetParam());
    auto& slender_layers = slender.bed.layers_.layers_;
    std::get<RadialAnnulusBed>(slender.bed.shape_).inner_radius = 0.05;
    for (auto& layer : slender_layers) layer.domain_.length = 0.01;
    build::SetExternalHeatTransfer(slender, slender_layers[outermost].id_, "churchill_chu_vertical");
    EXPECT_EQ(NaturalConvectionWarnings(slender.bed).size(), 1u);
    build::SetExternalHeatTransfer(slender, slender_layers[outermost].id_, "constant");
    build::SetExternalHeatTransfer(slender, slender_layers[1 - outermost].id_, "churchill_chu_vertical");
    EXPECT_TRUE(NaturalConvectionWarnings(slender.bed).empty());
  }

  build::SetExternalHeatTransfer(data, layers[outermost].id_, "churchill_chu_vertical");
  Equations eq;
  data.EvaluateAllExpressions();
  data.Initialise(eq);
  const int shell = eq.domain_vectors.shell_cell;
  auto& layer = data.bed.layers_.layers_[outermost];
  eq.wall_temperature.var.assign(eq.wall_temperature.var.size(), 330.0);
  layer.equations_.external_heat_transfer_model_->Update(eq, layer, data.bed.wall_, 300.0);
  EXPECT_DOUBLE_EQ(eq.external_heat_transfer_coefficient.var[shell],
                   ambient_air::ChurchillChuCoefficient(true, 330.0, 300.0, kHeight, eq.domain_vectors.de[shell]));
}

TEST_P(RadialAnnulus, RegistryAndDeckFileRoundTrip) {
  UserData data = Annulus(GetParam());
  ParameterRegistry reg(data);
  EXPECT_EQ(reg.Find("bed.diameter"), nullptr);
  ASSERT_NE(reg.Find("bed.flow_direction"), nullptr);
  EXPECT_EQ(reg.Get("bed.inner_radius").Info().unit, "m");
  EXPECT_EQ(reg.Get("bed.inner_radius").Info().upper, 5.0);
  EXPECT_EQ(reg.Get("bed.height").Info().upper, 30.0);
  reg.Get("bed.inner_radius").SetText("40 [cm]");
  reg.Get("bed.height").SetText("6");
  reg.Get("bed.flow_direction").SetText("outward");
  EXPECT_THROW(reg.Get("bed.flow_direction").SetText("sideways"), std::invalid_argument);
  data.EvaluateAllExpressions();
  const std::string text = SavedOnceLoaded(data);
  UserData back;
  DeckLoadReport report;
  LoadDeck(back, text, &report);
  EXPECT_EQ(report.source_format_version, kDeckFormatVersion);
  const auto* shape = std::get_if<RadialAnnulusBed>(&back.bed.shape_);
  ASSERT_NE(shape, nullptr);
  EXPECT_DOUBLE_EQ(shape->inner_radius.Get(), 0.4);
  EXPECT_DOUBLE_EQ(shape->height.Get(), 6.0);
  EXPECT_EQ(shape->flow_direction, RadialFlowDirection::Outward);
  EXPECT_EQ(SaveDeck(back), text);
  EXPECT_TRUE(std::holds_alternative<RadialAnnulusBed>(data.Clone().bed.shape_));
}

INSTANTIATE_TEST_SUITE_P(Directions, RadialAnnulus,
                         ::testing::Values(RadialFlowDirection::Inward, RadialFlowDirection::Outward),
                         [](const auto& info) {
                           return std::string(info.param == RadialFlowDirection::Inward ? "Inward" : "Outward");
                         });

TEST(RadialAnnulusDeck, TheDefaultIsInward) {
  UserData data = TwoLayerDeck(6, 8);
  build::SetBedShape(data, "radial_annulus");
  const auto& shape = std::get<RadialAnnulusBed>(data.bed.shape_);
  EXPECT_EQ(shape.inner_radius.Get(), 0.1);
  EXPECT_EQ(shape.height.Get(), 1.0);
  EXPECT_TRUE(shape.Inward());
}

// Version 8 only adds a shape: a version 7 file gives the same deck, no note.
TEST(RadialAnnulusDeck, AVersion7FileLoadsWithoutAChange) {
  UserData data = TwoLayerDeck(6, 8);
  build::SetBedShape(data, "tapered");
  const std::string text = SavedOnceLoaded(data);
  std::string v7 = text;
  auto replace = [&](const std::string& from, const std::string& to) {
    const size_t at = v7.find(from);
    ASSERT_NE(at, std::string::npos) << from;
    v7.replace(at, from.size(), to);
  };
  replace("deck-v8.json", "deck-v7.json");
  replace("\"format_version\": 8", "\"format_version\": 7");
  UserData back;
  DeckLoadReport report;
  LoadDeck(back, v7, &report);
  EXPECT_EQ(report.source_format_version, 7);
  EXPECT_TRUE(report.notes.empty());
  EXPECT_EQ(SaveDeck(back), text);
}

TEST(RadialAnnulusDeck, TheDeckViewGivesTheOuterRadius) {
  UserData data = Annulus(RadialFlowDirection::Inward);
  auto derived = [&] {
    CEREAL_RAPIDJSON_NAMESPACE::Document view;
    view.Parse(DeckView(data).c_str());
    std::map<std::string, double> out;
    for (const auto& e : view["bed"]["derived"].GetArray()) out[e["key"].GetString()] = e["value"].GetDouble();
    return out;
  };
  const auto d = derived();
  EXPECT_NEAR(d.at("outer_radius"), kOuter, 1e-14);
  EXPECT_NEAR(d.at("bed_volume"), kPi * (kOuter * kOuter - kInner * kInner) * kHeight, 1e-12);
  build::SetBedShape(data, "cylinder");
  EXPECT_FALSE(derived().count("outer_radius"));
}

}  // namespace
}  // namespace adsim
