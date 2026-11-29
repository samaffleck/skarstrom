/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Liquid-phase correlations offered beside the gas ones (none is a default):
//   Chung and Wen (1968, AIChE J. 14, 857): eb Pe = 0.2 + 0.011 Re^0.48,
//     Pe = (u / eb) d_p / D_ax, so D_ax = u d_p / (0.2 + 0.011 Re^0.48);
//   Wilke and Chang (1955, AIChE J. 1, 264):
//     D_AB = 7.4e-8 (phi M_B)^0.5 T / (mu_B V_A^0.6) [cm2/s, g/mol, cP, cm3/mol].
// Values were worked out by hand (Python, double precision). The Wilson and
// Geankoplis film correlation is tested in test_film_correlation.cpp.
#include <cmath>
#include <set>
#include <string>

#include <gtest/gtest.h>
#include <cereal/archives/json.hpp>
#include <cereal/external/rapidjson/document.h>

#include "adsim/equations/binary_diffusion_model.h"
#include "adsim/equations/dispersion_model.h"
#include "adsim/objects/deck_builder.h"
#include "adsim/objects/deck_view.h"
#include "adsim/objects/user_data.h"
#include "adsim/simulation.h"

namespace adsim {
namespace {

TEST(ChungWen, HandValues) {
  struct Case { double re, u, dp, expected; };
  const Case cases[] = {{0.01, 0.002, 0.0015, 1.4910082806152007e-05},
                        {1.0, 0.01, 0.0015, 7.109004739336492e-05},
                        {10.0, 0.05, 0.002, 0.000428780669389168}};
  for (const Case& c : cases)
    EXPECT_NEAR(DispersionModelChungWen::Coefficient(c.re, c.u, c.dp), c.expected, 1e-12 * c.expected);
  // No flow, no dispersion; a very slow flow tends to 5 u d_p.
  EXPECT_EQ(DispersionModelChungWen::Coefficient(0.0, 0.0, 1e-3), 0.0);
  EXPECT_NEAR(DispersionModelChungWen::Coefficient(0.0, 1e-3, 1e-3), 5.0 * 1e-6, 1e-18);
}

TEST(ChungWen, KindAndDefaults) {
  const auto& kinds = build::DispersionKinds();
  ASSERT_GT(kinds.size(), 5u);
  EXPECT_EQ(kinds[static_cast<int>(AxialDispersionType::CHUNG_WEN)], "chung_wen");
  EXPECT_EQ(kinds[static_cast<int>(AxialDispersionType::WAKAO_FUNAZKRI)], "wakao_funazkri");
  const auto model = CreateAxialDispersionModel(AxialDispersionType::CHUNG_WEN);
  ASSERT_NE(model, nullptr);
  EXPECT_EQ(model->GetModelType(), AxialDispersionType::CHUNG_WEN);
  EXPECT_FALSE(model->PerComponent());
  EXPECT_EQ(model->ReadsTransportProperties() & kMolecularDiffusion, 0u);
  EXPECT_NE(model->ReadsTransportProperties() & kReynoldsNumber, 0u);
}

// A layer with the new kind: saved, loaded, and the same kind; the deck view
// schema offers it.
TEST(ChungWen, DeckRoundTripAndSchema) {
  Simulation sim;
  UserData& d = sim.Data();
  build::AddComponent(d, "CarbonDioxide");
  build::AddComponent(d, "Nitrogen");
  const auto ads = build::AddAdsorbent(d, "13X");
  const auto layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{ads, 1.0}});
  build::SetDispersion(d, layer, "chung_wen");
  EXPECT_EQ(d.bed.layers_.Get(layer).equations_.dispersion_model_->GetModelType(), AxialDispersionType::CHUNG_WEN);

  std::string text;
  SaveToString(d, text);
  UserData loaded;
  LoadFromString(loaded, text);
  ASSERT_EQ(loaded.bed.layers_.layers_.size(), 1u);
  const auto* disp = loaded.bed.layers_.layers_[0].equations_.dispersion_model_.get();
  ASSERT_NE(disp, nullptr);
  EXPECT_EQ(disp->GetModelType(), AxialDispersionType::CHUNG_WEN);

  // A structured layer cannot take it (a packed-bed correlation).
  build::SetLayerKind(d, layer, "laminate");
  EXPECT_NE(d.bed.layers_.Get(layer).equations_.dispersion_model_->GetModelType(), AxialDispersionType::CHUNG_WEN);

  rapidjson::Document schema;
  schema.Parse(DeckViewSchema().c_str());
  ASSERT_FALSE(schema.HasParseError());
  std::set<std::string> found;
  const auto& e = schema["definitions"]["Layer"]["properties"]["dispersion"]["enum"];
  for (const auto& k : e.GetArray())
    if (k.IsString()) found.insert(k.GetString());
  EXPECT_TRUE(found.count("chung_wen"));
}

// Benzene (V_A = 96.0 cm3/mol, Le Bas) in water at 298.15 K, mu = 0.894 cP,
// phi = 2.6, M_B = 18.015: 1.0921192998897548e-5 cm2/s by hand; the measured
// value is about 1.1e-5 to 1.3e-5 cm2/s (the correlation's error is ~10 %).
TEST(WilkeChang, BenzeneInWater) {
  const double d = WilkeChangDiffusivity(kWilkeChangPhiWater, 18.015e-3, 298.15, 0.894e-3, 96.0e-6);
  EXPECT_NEAR(d, 1.0921192998897548e-9, 0.01 * 1.0921192998897548e-9);
  EXPECT_GT(d, 0.9e-9);
  EXPECT_LT(d, 1.4e-9);
  EXPECT_DOUBLE_EQ(kWilkeChangPhiMethanol, 1.9);
  EXPECT_DOUBLE_EQ(kWilkeChangPhiEthanol, 1.5);
  EXPECT_DOUBLE_EQ(kWilkeChangPhiUnassociated, 1.0);
  // D scales as sqrt(phi): unassociated solvent gives sqrt(1/2.6) of water's.
  EXPECT_NEAR(WilkeChangDiffusivity(1.0, 18.015e-3, 298.15, 0.894e-3, 96.0e-6) / d, std::sqrt(1.0 / 2.6), 1e-12);
}

}  // namespace
}  // namespace adsim
