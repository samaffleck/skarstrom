/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The oxidative degradation mechanism of the library entry Lewatit VP OC 1065
// (Snackers et al., RSC Sustainability 2026, doi:10.1039/d6su00583g, Table 1):
// the entry file carries the mechanism, and its rate reproduces the paper's.
#include "../pch.h"

#include <map>
#include <string>

#include <gtest/gtest.h>

#include "adsim/equations/reaction_kinds.h"
#include "adsim/objects/degradation.h"
#include "adsim/objects/porous_media.h"

namespace adsim {
namespace {

// The oxidative rate [1/s] of the entry at T [K], 21 % O2 and 1.01325 bar, activity a.
double OxidativeRate(const Adsorbent& ads, double T_K, double a = 1.0) {
  const std::map<std::string, double> y{{"Oxygen", 0.21}, {"Nitrogen", 0.79}};
  ReactionState s;
  s.T = T_K;
  s.P = 101325.0;
  s.y = &y;
  return ads.degradation_.Rate("CarbonDioxide", s, a);
}

TEST(LewatitDegradation, EntryCarriesTheOxidativeMechanism) {
  Adsorbent ads;
  LoadAdsorbentFromJSON("../data/adsorbents/lewatit_vp_oc_1065_low2023.json", ads);
  ads.degradation_.EvaluateExpressions(EvalContext{});
  ASSERT_EQ(ads.degradation_.mechanisms_.size(), 1u);
  const DegradationMechanism& m = ads.degradation_.mechanisms_.front();
  EXPECT_EQ(m.name_, "Oxidative");
  EXPECT_EQ(m.target_, "CarbonDioxide");
  EXPECT_EQ(m.basis_, RateBasis::PartialPressure);
  EXPECT_EQ(m.activity_order_.Get(), 1.0);
  const auto* r = dynamic_cast<const PowerLawRate*>(m.rate_.get());
  ASSERT_NE(r, nullptr);
  EXPECT_EQ(r->pre_exp_factor_.GetExpr(), "1364.97 / (0.21 * 1.01325)");
  EXPECT_NEAR(r->pre_exp_factor_.Get(), 6414.860244615982, 1e-9);
  EXPECT_EQ(r->activation_energy_.Get(), 61500.0);
  ASSERT_EQ(r->order_.size(), 1u);
  EXPECT_EQ(r->order_.at("Oxygen").Get(), 1.0);
  EXPECT_TRUE(ads.degradation_.initial_activity_.empty());  // fresh sorbent
}

// Rates at 21 % O2 and 1.01325 bar (paper: 1.45e-6 1/s at 85 C).
TEST(LewatitDegradation, RatesMatchThePaper) {
  Adsorbent ads;
  LoadAdsorbentFromJSON("../data/adsorbents/lewatit_vp_oc_1065_low2023.json", ads);
  ads.degradation_.EvaluateExpressions(EvalContext{});
  EXPECT_NEAR(OxidativeRate(ads, 273.15 + 85.0), 1.4648e-6, 1e-3 * 1.4648e-6);
  EXPECT_NEAR(OxidativeRate(ads, 273.15 + 46.8), 1.244e-7, 1e-3 * 1.244e-7);
  EXPECT_NEAR(OxidativeRate(ads, 273.15 + 25.0), 2.295e-8, 1e-3 * 2.295e-8);
  // First order in the activity.
  EXPECT_NEAR(OxidativeRate(ads, 273.15 + 85.0, 0.5), 0.5 * OxidativeRate(ads, 273.15 + 85.0), 1e-20);
}

}  // namespace
}  // namespace adsim
