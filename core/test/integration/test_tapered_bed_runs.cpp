/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Runs of a deck with the tapered bed shape: equal diameters give the run of
// the cylinder, and a cone keeps the moles of each component over a cycle.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpi_quadrature.h"

namespace adsim {
namespace {

class TaperedRuns : public ::testing::TestWithParam<const char*> {};

Simulation Load(const char* deck) {
  Simulation sim = Simulation::FromFile("../examples/decks/" + std::string(deck) + ".json");
  for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = std::min(layer.domain_.n_cells, 15);
  sim.Data().settings.css.method_ = CSSMethod::NONE;
  return sim;
}

void Taper(Simulation& sim, double bottom, double top) {
  build::SetBedShape(sim.Data(), "tapered");
  auto& shape = std::get<TaperedBed>(sim.Data().bed.shape_);
  shape.bottom_diameter = bottom;
  shape.top_diameter = top;
}

RunResult RunCycles(Simulation& sim, int cycles) {
  RunOptions options;
  options.cycles = cycles;
  options.on_message = [](LogLevel, const std::string&) {};
  return sim.Run(options);
}

TEST_P(TaperedRuns, EqualDiametersGiveTheCylinder) {
  Simulation cylinder = Load(GetParam()), taper = Load(GetParam());
  const double d = std::get<CylinderBed>(cylinder.Data().bed.shape_).diameter.Get();
  Taper(taper, d, d);
  const RunResult a = RunCycles(cylinder, 2), b = RunCycles(taper, 2);
  ASSERT_TRUE(a.Ok()) << a.message;
  ASSERT_TRUE(b.Ok()) << b.message;
  EXPECT_TRUE(cylinder.Log().GetDomain().uniform_area);
  EXPECT_FALSE(taper.Log().GetDomain().uniform_area);
  double worst = 0.0;
  auto compare = [&](double x, double y) {
    ASSERT_EQ(std::isfinite(x), std::isfinite(y));
    if (std::isfinite(x) && x != y) worst = std::max(worst, std::abs(x - y) / std::max(std::abs(x), std::abs(y)));
  };
  const auto ka = cylinder.KPIs(1), kb = taper.KPIs(1);
  ASSERT_EQ(ka.size(), kb.size());
  for (size_t i = 0; i < ka.size(); ++i) {
    ASSERT_EQ(ka[i].valid, kb[i].valid);
    if (!ka[i].valid) continue;
    compare(ka[i].purity, kb[i].purity);
    compare(ka[i].recovery, kb[i].recovery);
    compare(ka[i].productivity_mass, kb[i].productivity_mass);
    compare(ka[i].energy_consumption, kb[i].energy_consumption);
  }
  const int steps = static_cast<int>(cylinder.Data().cycle.step_list_.size());
  for (int s = 0; s < steps; ++s)
    for (auto v : {VariableType::PRESSURE, VariableType::TEMPERATURE, VariableType::WALL_TEMPERATURE}) {
      const auto x = cylinder.Log().GetVariable(1, s, v).values.back(), y = taper.Log().GetVariable(1, s, v).values.back();
      ASSERT_EQ(x.size(), y.size());
      for (size_t i = 0; i < x.size(); ++i) compare(x[i], y[i]);
    }
  std::printf("[%s] equal diameters: largest relative difference %.2e\n", GetParam(), worst);
  EXPECT_LT(worst, 1e-6);
}

TEST_P(TaperedRuns, ACycleKeepsTheMoles) {
  Simulation sim = Load(GetParam());
  const double d = std::get<CylinderBed>(sim.Data().bed.shape_).diameter.Get();
  Taper(sim, 1.4 * d, 0.6 * d);  // an area ratio of 5.4
  const RunResult r = RunCycles(sim, 2);
  ASSERT_TRUE(r.Ok()) << r.message;
  double moles = 0.0, step_moles = 0.0;
  for (const auto& c : sim.Data().fluid.components_) {
    const double e = CycleMassBalanceError(sim.Log(), sim.Boundaries(), 1, c);
    if (std::isfinite(e)) moles = std::max(moles, std::abs(e));
  }
  for (int s = 0; s < static_cast<int>(sim.Data().cycle.step_list_.size()); ++s) {
    const StepBalance* b = sim.Boundaries().GetStepBalance(1, s);
    ASSERT_TRUE(b && b->valid) << s;
    double scale = 0.0;
    for (double n : b->inventory_start) scale += std::abs(n);
    for (size_t c = 0; c < b->components.size(); ++c)
      step_moles = std::max(step_moles, std::abs(b->FaceNetIn(c) - b->InventoryChange(c)) / scale);
  }
  std::printf("[%s] cone: cycle balance %.2e, step balance %.2e\n", GetParam(), moles, step_moles);
  EXPECT_LT(moles, 2e-6);
  EXPECT_LT(step_moles, 5e-6);
}

INSTANTIATE_TEST_SUITE_P(Decks, TaperedRuns, ::testing::Values("Perez2019_A", "Illustrative_TSA_13X"),
                         [](const auto& info) { return std::string(info.param); });

}  // namespace
}  // namespace adsim
