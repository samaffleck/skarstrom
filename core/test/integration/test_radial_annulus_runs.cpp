/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Runs of a deck with the radial annulus bed shape: a cycle keeps the moles in
// both orientations, an inward bed is the mirror image of an outward one, and
// the results hold the radius, one wall temperature and no fluidisation.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <string>
#include <utility>

#include <gtest/gtest.h>

#include "adsim/objects/deck_builder.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpi_history.h"
#include "adsim/solver/kpi_quadrature.h"
#include "adsim/solver/operating_limits.h"
#include "cycle_state_decks.h"

namespace adsim {
namespace {

using namespace test_decks;
constexpr double kPi = std::numbers::pi;

RunResult RunCycles(Simulation& sim, int cycles) {
  RunOptions options;
  options.cycles = cycles;
  options.on_message = [](LogLevel, const std::string&) {};
  return sim.Run(options);
}

void SetAnnulus(UserData& data, double inner_radius, double height, RadialFlowDirection direction) {
  build::SetBedShape(data, "radial_annulus");
  auto& shape = std::get<RadialAnnulusBed>(data.bed.shape_);
  shape.inner_radius = inner_radius;
  shape.height = height;
  shape.flow_direction = direction;
}

// Two layers, a void region at each end and a shell that exchanges heat. The
// outer radius is 5 times the inner one.
UserData TwoLayerAnnulus(RadialFlowDirection direction, int cells1 = 9, int cells2 = 6) {
  UserData data = TwoLayerDeck(cells1, cells2);
  SetAnnulus(data, 0.25, 0.01, direction);
  data.bed.bottom_void_.enabled_ = true;
  data.bed.bottom_void_.volume_ = 5e-4;
  data.bed.ambient_temperature_ = 280.0;
  for (auto& layer : data.bed.layers_.layers_) {
    build::SetInternalHeatTransfer(data, layer.id_, "constant");
    build::SetExternalHeatTransfer(data, layer.id_, "constant");
    dynamic_cast<ConstantInternalHeatTransferModel&>(*layer.equations_.internal_heat_transfer_model_).heat_transfer_coefficient_ = 30.0;
    dynamic_cast<ConstantExternalHeatTransferModel&>(*layer.equations_.external_heat_transfer_model_).heat_transfer_coefficient_ = 15.0;
  }
  return data;
}

// The same bed described from its other end.
void Mirror(UserData& data) {
  auto& bed = data.bed;
  std::reverse(bed.layers_.layers_.begin(), bed.layers_.layers_.end());
  std::swap(bed.bottom_void_, bed.top_void_);
  auto& shape = std::get<RadialAnnulusBed>(bed.shape_);
  shape.flow_direction = shape.Inward() ? RadialFlowDirection::Outward : RadialFlowDirection::Inward;
  for (auto& step : data.cycle.step_list_) {
    std::swap(step.bottom_boundary_condition_, step.top_boundary_condition_);
    step.bottom_boundary_condition_->location_ = BoundaryLocation::BOTTOM;
    step.top_boundary_condition_->location_ = BoundaryLocation::TOP;
  }
}

struct Annuli : ::testing::TestWithParam<std::pair<const char*, RadialFlowDirection>> {};

TEST_P(Annuli, ACycleKeepsTheMoles) {
  const auto [deck, direction] = GetParam();
  Simulation sim = Simulation::FromFile("../examples/decks/" + std::string(deck) + ".json");
  auto& data = sim.Data();
  for (auto& layer : data.bed.layers_.layers_) {
    layer.domain_.n_cells = std::min(layer.domain_.n_cells, 30);
    build::SetInternalHeatTransfer(data, layer.id_, "constant");
    dynamic_cast<ConstantInternalHeatTransferModel&>(*layer.equations_.internal_heat_transfer_model_).heat_transfer_coefficient_ = 20.0;
  }
  build::SetWallBoundary(data, "zero_flux");
  data.settings.css.method_ = CSSMethod::NONE;
  // An area ratio of 5 and the volume of the cylinder.
  const double L = data.bed.GetLength(), volume = data.bed.GetPackedVolume(), r_i = 0.25 * L;
  SetAnnulus(data, r_i, volume / (kPi * L * (2.0 * r_i + L)), direction);
  const RunResult r = RunCycles(sim, 2);
  ASSERT_TRUE(r.Ok()) << r.message;
  double moles = 0.0, step_moles = 0.0;
  for (const auto& c : data.fluid.components_) {
    const double e = CycleMassBalanceError(sim.Log(), sim.Boundaries(), 1, c);
    if (std::isfinite(e)) moles = std::max(moles, std::abs(e));
  }
  for (int s = 0; s < static_cast<int>(data.cycle.step_list_.size()); ++s) {
    const StepBalance* b = sim.Boundaries().GetStepBalance(1, s);
    ASSERT_TRUE(b && b->valid) << s;
    double scale = 0.0;
    for (double n : b->inventory_start) scale += std::abs(n);
    for (size_t c = 0; c < b->components.size(); ++c)
      step_moles = std::max(step_moles, std::abs(b->FaceNetIn(c) - b->InventoryChange(c)) / scale);
  }
  const double energy =
      std::abs(ComputeCycleEnergyBalance(sim.Log(), sim.Boundaries(), 1, KPIIntegration::QUADRATURE).error);
  std::printf("[%s] annulus: cycle balance %.2e, step balance %.2e, energy %.2e\n", deck, moles, step_moles, energy);
  EXPECT_LT(moles, 2e-6);
  EXPECT_LT(step_moles, 5e-6);
  // The error of the grid: the cylinder of the same deck has 7e-4 on 30 cells,
  // and every shape falls to about 1e-4 on 60.
  EXPECT_LT(energy, 2e-3);
}

INSTANTIATE_TEST_SUITE_P(
    Decks, Annuli,
    ::testing::Values(std::pair{"Perez2019_A", RadialFlowDirection::Inward}, std::pair{"Perez2019_A", RadialFlowDirection::Outward},
                      std::pair{"Illustrative_TSA_13X", RadialFlowDirection::Inward},
                      std::pair{"Illustrative_TSA_13X", RadialFlowDirection::Outward}),
    [](const auto& info) {
      return std::string(info.param.first) + (info.param.second == RadialFlowDirection::Inward ? "_Inward" : "_Outward");
    });

// The same physical bed, numbered from the outer or from the inner end: every
// profile is the other one read backwards. (The closures of this deck are
// constants; a correlation reads the flow of the top face of its cell, which
// is a different face in the mirror image.)
TEST(RadialAnnulusRuns, InwardIsTheMirrorImageOfOutward) {
  Simulation inward, outward;
  inward.SetData(TwoLayerAnnulus(RadialFlowDirection::Inward));
  UserData mirrored = TwoLayerAnnulus(RadialFlowDirection::Inward);
  Mirror(mirrored);
  outward.SetData(std::move(mirrored));
  for (Simulation* sim : {&inward, &outward}) {
    sim->Data().settings.reltol = 1e-8;
    const RunResult r = RunCycles(*sim, 2);
    ASSERT_TRUE(r.Ok()) << r.message;
  }
  const auto& dv = inward.Log().GetDomain();
  const int N = static_cast<int>(dv.volume.size());
  ASSERT_EQ(outward.Log().GetDomain().shell_cell, N - 1 - dv.shell_cell);
  double worst = 0.0;
  for (int s = 0; s < 2; ++s)
    for (auto v : {VariableType::PRESSURE, VariableType::TEMPERATURE, VariableType::WALL_TEMPERATURE}) {
      const auto a = inward.Log().GetVariable(1, s, v).values.back(), b = outward.Log().GetVariable(1, s, v).values.back();
      ASSERT_EQ(a.size(), b.size());
      for (int i = 1; i < N - 1; ++i) worst = std::max(worst, std::abs(a[i] - b[N - 1 - i]) / std::abs(a[i]));
    }
  for (const auto& c : inward.Data().fluid.components_) {
    const auto a = inward.Log().GetComponentVariable(1, 1, ComponentVariableType::ADSORBED_CONCENTRATION, c).values.back();
    const auto b = outward.Log().GetComponentVariable(1, 1, ComponentVariableType::ADSORBED_CONCENTRATION, c).values.back();
    double top = 0.0, apart = 0.0;
    for (int i = 1; i < N - 1; ++i) {
      top = std::max(top, std::abs(a[i]));
      apart = std::max(apart, std::abs(a[i] - b[N - 1 - i]));
    }
    worst = std::max(worst, apart / top);
  }
  std::printf("[mirror] largest relative difference %.2e\n", worst);
  EXPECT_LT(worst, 1e-5);
}

class AnnulusResults : public ::testing::TestWithParam<RadialFlowDirection> {};

TEST_P(AnnulusResults, HoldTheRadiusAndOneWallTemperature) {
  Simulation sim;
  sim.SetData(TwoLayerAnnulus(GetParam()));
  ASSERT_TRUE(RunCycles(sim, 2).Ok());
  const bool inward = GetParam() == RadialFlowDirection::Inward;
  const auto& dv = sim.Log().GetDomain();
  const int step = 1;

  // The radius of every point of a profile: NaN in the two void regions.
  const AxialProfile T = sim.Profile("temperature", "", 1, step), u = sim.Profile("velocity", "", 1, step);
  ASSERT_EQ(T.radius.size(), T.z.size());
  ASSERT_EQ(u.radius.size(), u.z.size());
  EXPECT_EQ(sim.Radii().size(), T.z.size());
  EXPECT_EQ(sim.FaceRadii().size(), u.z.size());
  EXPECT_TRUE(std::isnan(T.radius.front()) && std::isnan(T.radius.back()));
  EXPECT_TRUE(std::isnan(u.radius.front()) && std::isnan(u.radius.back()));
  EXPECT_NEAR(u.radius[1], inward ? 1.25 : 0.25, 1e-13);
  EXPECT_NEAR(u.radius[u.cols - 2], inward ? 0.25 : 1.25, 1e-13);
  EXPECT_NEAR(T.radius[1], 0.5 * (u.radius[1] + u.radius[2]), 1e-14);

  // The wall temperature is that of the shell, which cools towards 280 K.
  const AxialProfile wall = sim.Profile("wall_temperature", "", 1, step);
  const size_t shell = static_cast<size_t>(dv.shell_cell - 1);
  EXPECT_EQ(shell, inward ? 1u : wall.cols - 2);
  for (size_t i = 0; i < wall.cols; ++i) EXPECT_EQ(std::isfinite(wall.values[i]), i == shell) << i;
  const double T_shell = wall.values[(wall.rows - 1) * wall.cols + shell];
  EXPECT_LT(T_shell, 297.9);
  EXPECT_GT(T_shell, 280.0);
  for (auto where : {SeriesLocation::Bottom, SeriesLocation::Top, SeriesLocation::Position})
    EXPECT_EQ(sim.Series("wall_temperature", "", where, 0.5, 1).values.back(), T_shell);

  // No lift of a bed by a flow that is normal to gravity, and a largest wall
  // temperature without the start values (298 K) of the cells without a wall.
  const AxialProfile lift = sim.Profile("approach_to_fluidisation", "", 1, step);
  EXPECT_TRUE(std::all_of(lift.values.begin(), lift.values.end(), [](double v) { return std::isnan(v); }));
  const OperatingLimitsReport report = CheckOperatingLimits(sim.Data(), sim.Log(), 1);
  ASSERT_EQ(report.steps.size(), 2u);
  for (const auto& s : report.steps) {
    EXPECT_TRUE(std::isnan(s.max_approach_to_fluidisation));
    EXPECT_LT(s.max_wall_temperature, 297.9);
  }
}

// On another grid the shell keeps its temperature: the outermost cell does not
// take a mean with the cells that have no wall.
TEST_P(AnnulusResults, ARemapKeepsTheShellTemperature) {
  Simulation source;
  source.SetData(TwoLayerAnnulus(GetParam(), 12, 8));
  ASSERT_TRUE(RunCycles(source, 2).Ok());
  const CycleState& x = source.FinalState();
  const bool inward = GetParam() == RadialFlowDirection::Inward;
  auto shell = [&](const CycleState& s) {
    const CycleStateField* f = s.FindField("Wall Temperature");
    const size_t cells = static_cast<size_t>(s.layers[0].cells + s.layers[1].cells);
    for (size_t k = 0; k < f->index.size(); ++k)
      if (f->cell[k] == (inward ? 2 : 1 + cells)) return s.y[f->index[k]];
    return std::numeric_limits<double>::quiet_NaN();
  };
  ASSERT_LT(shell(x), 297.9);
  for (const auto& [a, b] : {std::pair{6, 4}, std::pair{8, 5}, std::pair{24, 16}}) {
    Simulation target;
    target.SetData(TwoLayerAnnulus(GetParam(), a, b));
    EXPECT_EQ(shell(target.RemapState(x)), shell(x)) << a << " + " << b;
  }
}

// The start values of the cells without a wall never change, so Newton on the
// cycle map has directions in which the map is the identity.
TEST_P(AnnulusResults, NewtonReachesTheCyclicSteadyState) {
  Simulation sim;
  sim.SetData(TwoLayerAnnulus(GetParam(), 6, 4));
  auto& data = sim.Data();
  data.settings.css.method_ = CSSMethod::END_OF_CYCLE_STATE;
  sim.SetParameterText("settings.acceleration_method", "newton");
  const RunResult r = RunCycles(sim, 60);
  ASSERT_TRUE(r.Ok()) << r.message;
  EXPECT_EQ(r.status, RunStatus::ReachedCSS) << r.message;
}

INSTANTIATE_TEST_SUITE_P(Directions, AnnulusResults,
                         ::testing::Values(RadialFlowDirection::Inward, RadialFlowDirection::Outward),
                         [](const auto& info) {
                           return std::string(info.param == RadialFlowDirection::Inward ? "Inward" : "Outward");
                         });

}  // namespace
}  // namespace adsim
