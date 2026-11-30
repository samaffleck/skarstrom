/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Sensitivity outputs for the reaction KPIs (sensitivity::KPINames()):
// a packed catalyst bed with one first-order reaction A -> B, 20 cells and one
// 5 s feed step. The values EvaluateSample returns equal the KPIRecord fields,
// each per component, and a deck without reactions gives NaN.

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"
#include "adsim/solver/sensitivity.h"

namespace adsim {
namespace {

const std::string N2 = "Nitrogen", BUT = "Butane", IBUT = "Isobutane";

Simulation BuildReactor(bool reaction) {
  Simulation sim;
  UserData& d = sim.Data();
  for (const auto& c : {N2, BUT, IBUT}) build::AddComponent(d, c);
  const AdsorbentID cat = build::AddAdsorbent(d, "Catalyst");
  build::SetBedShape(d, "cylinder");
  build::SetWallMaterial(d, "ss316l");
  build::SetWallBoundary(d, "zero_flux");
  const size_t layer = build::AddLayer(d, "Bed");
  build::SetLayerComposition(d, layer, {{cat, 1.0}});
  build::SetMomentum(d, layer, "kozeny_carman");
  build::SetDispersion(d, layer, "constant");
  build::SetHeatDispersion(d, layer, "constant");
  build::SetInternalHeatTransfer(d, layer, "constant");
  build::SetExternalHeatTransfer(d, layer, "constant");
  const size_t feed = build::AddStep(d, "Feed");
  build::SetFlowBoundary(d, feed, "bottom", "inlet");
  const size_t feed_in = build::AddStream(d, feed, "bottom", "Feed inlet", "velocity", "constant");
  const size_t outlet = build::SetPressureBoundary(d, feed, "top", "outlet", "constant");
  if (reaction) {
    const ReactionID r = build::AddReaction(d, cat, "R1", {{BUT, -1}, {IBUT, 1}}, "power_law");
    build::SetReactionBasis(d, cat, r, "concentration");
  }
  sim.RefreshParameters();
  const std::vector<std::pair<std::string, std::string>> values = {
      {"bed.diameter", "0.05"},
      {"adsorbent[Catalyst].solid_density", "1000"},
      {"adsorbent[Catalyst].heat_capacity", "900"},
      {"adsorbent[Catalyst].particle_void_fraction", "0.4"},
      {"layer[Bed].length", "0.2"},
      {"layer[Bed].cells", "20"},
      {"layer[Bed].bed_void_fraction", "0.4"},
      {"layer[Bed].particle_diameter", "5e-3"},
      {"initial.pressure", "1e5"},
      {"initial.temperature", "400"},
      {"initial.y[" + N2 + "]", "1"},
      {"step[Feed].time", "5"},
      {"step[Feed].bottom[Feed inlet].velocity", "0.1"},
      {"step[Feed].bottom[Feed inlet].temperature", "400"},
      {"step[Feed].bottom[Feed inlet].y[" + N2 + "]", "0.9"},
      {"step[Feed].bottom[Feed inlet].y[" + BUT + "]", "0.1"},
      {"step[Feed].top.pressure", "1e5"},
  };
  for (const auto& [path, text] : values) sim.SetParameterText(path, text);
  if (reaction) {
    // Da = 1: rho_b k L / u = 1 at u = 0.1 m/s.
    const double k = 0.1 / ((1.0 - 0.4) * 1000.0 * 0.2);
    sim.SetParameterText("adsorbent[Catalyst].reaction[R1].rate.pre_exp_factor", std::to_string(k));
    sim.SetParameterText("adsorbent[Catalyst].reaction[R1].heat_of_reaction", "0");
    sim.SetParameterText("adsorbent[Catalyst].reaction[R1].heat_mode", "constant");
  }
  d.settings.advection_scheme_ = AdvectionScheme::Upwind;
  d.settings.css.method_ = CSSMethod::NONE;
  d.bed.equations_.energy_balance_mode_ = EnergyBalanceMode::ISOTHERMAL;
  build::SetKPI(d, BUT, {feed_in}, {outlet});
  build::SetKPI(d, IBUT, {feed_in}, {outlet});
  if (reaction) build::SetReactionKPI(d, BUT, {IBUT});
  sim.RefreshParameters();
  return sim;
}

const std::vector<std::string> kReactionKPIs = {"conversion", "selectivity", "reaction_yield", "space_time_yield",
                                                "peak_temperature"};

TEST(SensitivityReactionKPIs, NamesAreListedAndParsed) {
  const auto& names = sensitivity::KPINames();
  for (const auto& k : kReactionKPIs) {
    EXPECT_NE(std::find(names.begin(), names.end(), k), names.end()) << k;
    EXPECT_NO_THROW(sensitivity::ParseOutput(BUT + "." + k)) << k;
  }
  // The earlier KPIs keep their names and order.
  EXPECT_EQ(names.front(), "purity");
  EXPECT_EQ(names[8], "cooling_duty");
  EXPECT_THROW(sensitivity::ParseOutput(BUT + ".nonsense"), std::invalid_argument);
}

TEST(SensitivityReactionKPIs, OutputsEqualTheKPIRecords) {
  Simulation sim = BuildReactor(true);
  const std::string deck = sim.ToJson();
  // Conversion and peak temperature on the key reactant; the rest on the product.
  const std::vector<sensitivity::Output> outputs = {
      {BUT, "conversion"},         {BUT, "peak_temperature"},     {IBUT, "selectivity"},
      {IBUT, "reaction_yield"},    {IBUT, "space_time_yield"},    {BUT, "selectivity"},
      {IBUT, "conversion"},        {BUT, "purity"}};
  sensitivity::RunPolicy policy;
  policy.require_css = false;
  policy.cycles = 2;
  ASSERT_NO_THROW(sensitivity::CheckStudy(deck, {sensitivity::Relative("step[Feed].time", 5.0, 0.1)}, outputs, policy));
  const auto sample = sensitivity::EvaluateSample(deck, {}, {}, outputs, policy);
  ASSERT_TRUE(sample.accepted) << sample.message;

  Simulation ref = Simulation::FromJson(deck);
  RunOptions ro;
  ro.cycles = 2;
  ro.on_message = [](LogLevel, const std::string&) {};
  ASSERT_TRUE(ref.Run(ro).Ok());
  const auto rows = ref.KPIs(-1);
  auto rec = [&](const std::string& c) -> const KPIRecord& {
    for (const auto& k : rows)
      if (k.component == c) return k;
    throw std::runtime_error("no record");
  };
  EXPECT_GT(rec(BUT).conversion, 0.3);
  EXPECT_DOUBLE_EQ(sample.outputs[0], rec(BUT).conversion);
  EXPECT_DOUBLE_EQ(sample.outputs[1], rec(BUT).peak_temperature);
  EXPECT_NEAR(sample.outputs[1], 400.0, 1.0);
  EXPECT_DOUBLE_EQ(sample.outputs[2], rec(IBUT).selectivity);
  EXPECT_NEAR(sample.outputs[2], 1.0, 1e-9);
  EXPECT_DOUBLE_EQ(sample.outputs[3], rec(IBUT).reaction_yield);
  EXPECT_DOUBLE_EQ(sample.outputs[4], rec(IBUT).space_time_yield);
  EXPECT_GT(sample.outputs[4], 0.0);
  // Defined only on their own components: NaN elsewhere.
  EXPECT_TRUE(std::isnan(sample.outputs[5]));
  EXPECT_TRUE(std::isnan(sample.outputs[6]));
}

TEST(SensitivityReactionKPIs, ADeckWithoutReactionsGivesNaN) {
  Simulation sim = BuildReactor(false);
  const std::string deck = sim.ToJson();
  const std::vector<sensitivity::Output> outputs = {{BUT, "conversion"}, {BUT, "purity"}};
  sensitivity::RunPolicy policy;
  policy.require_css = false;
  policy.cycles = 1;
  const auto sample = sensitivity::EvaluateSample(deck, {}, {}, outputs, policy);
  ASSERT_TRUE(sample.accepted) << sample.message;
  EXPECT_TRUE(std::isnan(sample.outputs[0]));
  // The default outputs are unchanged: four per tracked component.
  const auto defaults = sensitivity::DefaultOutputs(sim.Data());
  EXPECT_EQ(defaults.size(), 8u);
  for (const auto& o : defaults)
    EXPECT_EQ(std::find(kReactionKPIs.begin(), kReactionKPIs.end(), o.kpi), kReactionKPIs.end()) << o.Name();
}

}  // namespace
}  // namespace adsim
