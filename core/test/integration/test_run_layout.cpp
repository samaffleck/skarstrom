/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// Simulation::RunModel (solver/run_layout.h): the last run's layout, read
// from the run's solver (the deck holds no equations). After a run of an
// unchanged deck it must agree with the run's equations (RunEquations), and
// the degradation layout and cell masses built from it must equal those built
// from equations that the deck builds afresh (DegradationQuadratureLayout::For,
// DegradationCellMasses). Fast tier: one short cycle on a coarse grid per deck.

#include <algorithm>
#include <filesystem>
#include <string>

#include <gtest/gtest.h>

#include "adsim/objects/user_data.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpi_quadrature.h"
#include "adsim/solver/run_layout.h"

namespace adsim {
namespace {

const std::filesystem::path kDecks = std::filesystem::path("..") / "examples" / "decks";

// One cycle on at most `cells` cells per layer.
RunResult RunShort(Simulation& sim, int cells = 10) {
  for (auto& layer : sim.Data().bed.layers_.layers_) layer.domain_.n_cells = std::min(layer.domain_.n_cells, cells);
  RunOptions options;
  options.cycles = 1;
  options.on_message = [](LogLevel, const std::string&) {};
  return sim.Run(options);
}

void ExpectSameLayout(const DegradationQuadratureLayout& a, const DegradationQuadratureLayout& b) {
  EXPECT_EQ(a.n_cells, b.n_cells);
  EXPECT_EQ(a.Size(), b.Size());
  ASSERT_EQ(a.targets.size(), b.targets.size());
  for (size_t i = 0; i < a.targets.size(); ++i) {
    EXPECT_EQ(a.targets[i].adsorbent, b.targets[i].adsorbent);
    EXPECT_EQ(a.targets[i].target, b.targets[i].target);
    EXPECT_EQ(a.targets[i].offset, b.targets[i].offset);
  }
  ASSERT_EQ(a.mechanisms.size(), b.mechanisms.size());
  for (size_t i = 0; i < a.mechanisms.size(); ++i) {
    EXPECT_EQ(a.mechanisms[i].adsorbent, b.mechanisms[i].adsorbent);
    EXPECT_EQ(a.mechanisms[i].mechanism_id, b.mechanisms[i].mechanism_id);
    EXPECT_EQ(a.mechanisms[i].mechanism_index, b.mechanisms[i].mechanism_index);
    EXPECT_EQ(a.mechanisms[i].name, b.mechanisms[i].name);
    EXPECT_EQ(a.mechanisms[i].target, b.mechanisms[i].target);
    EXPECT_EQ(a.mechanisms[i].offset, b.mechanisms[i].offset);
  }
}

TEST(RunLayout, EmptyWithoutARun) {
  Simulation sim;
  EXPECT_TRUE(sim.RunModel().Empty());
  EXPECT_EQ(sim.RunModel().NumberOfCells(), 0);
  EXPECT_TRUE(sim.RunModel().CellAdsorbents().empty());
  EXPECT_FALSE(sim.RunModel().IsVoidCell(0));
  EXPECT_EQ(sim.RunEquations(), nullptr);

  sim.Load((kDecks / "Illustrative_DAC_TVSA_Degradation.json").string());
  EXPECT_TRUE(sim.RunModel().Empty());
  EXPECT_EQ(sim.RunEquations(), nullptr);
  EXPECT_TRUE(DegradationQuadratureLayout::For(sim).Empty());
  EXPECT_TRUE(DegradationCellMasses(sim.RunModel(), 1).empty());

  // A new Load clears the layout and the equations of the previous run.
  ASSERT_TRUE(RunShort(sim).Ok());
  EXPECT_FALSE(sim.RunModel().Empty());
  EXPECT_NE(sim.RunEquations(), nullptr);
  sim.Load((kDecks / "Illustrative_DAC_TVSA_Degradation.json").string());
  EXPECT_TRUE(sim.RunModel().Empty());
  EXPECT_EQ(sim.RunEquations(), nullptr);
}

class RunLayoutDecks : public ::testing::TestWithParam<std::string> {};

// After a run, RunModel() and the overloads built on it give what the run's
// equations, and equations the deck builds afresh, give.
TEST_P(RunLayoutDecks, MatchesTheDeckStateAfterARun) {
  Simulation sim;
  sim.Load((kDecks / (GetParam() + ".json")).string());
  ASSERT_TRUE(RunShort(sim).Ok());

  const RunLayout run = sim.RunModel();
  const Equations& state = *sim.RunEquations();
  ASSERT_FALSE(run.Empty());
  EXPECT_EQ(run.NumberOfCells(), static_cast<int>(state.pressure.var.size()));
  const DomainVectors& dv = state.domain_vectors;
  EXPECT_EQ(run.Domain().volume, dv.volume);
  EXPECT_EQ(run.Domain().cell_width, dv.cell_width);
  EXPECT_EQ(run.Domain().is_void_cell, dv.is_void_cell);
  EXPECT_EQ(run.Domain().bed_cell_indices, dv.bed_cell_indices);
  ASSERT_EQ(run.CellAdsorbents().size(), dv.cell_adsorbents.size());
  for (size_t n = 0; n < dv.cell_adsorbents.size(); ++n) {
    ASSERT_EQ(run.CellAdsorbents()[n].size(), dv.cell_adsorbents[n].size()) << "cell " << n;
    for (size_t k = 0; k < dv.cell_adsorbents[n].size(); ++k) {
      EXPECT_EQ(run.CellAdsorbents()[n][k].id, dv.cell_adsorbents[n][k].id);
      EXPECT_EQ(run.CellAdsorbents()[n][k].mass_fraction, dv.cell_adsorbents[n][k].mass_fraction);
      EXPECT_EQ(run.CellAdsorbents()[n][k].bulk_density, dv.cell_adsorbents[n][k].bulk_density);
    }
    EXPECT_EQ(run.IsVoidCell(n), dv.IsVoidCell(n));
  }

  Equations built;
  sim.Data().Initialise(built);
  ExpectSameLayout(DegradationQuadratureLayout::For(sim),
                   DegradationQuadratureLayout::For(sim.Data().adsorbent_directory, built.domain_vectors,
                                                    static_cast<int>(built.pressure.var.size())));
  for (const auto& [id, ads] : sim.Data().adsorbent_directory.GetAll()) {
    (void)ads;
    EXPECT_EQ(DegradationCellMasses(sim.RunModel(), id), DegradationCellMasses(RunLayout(built.domain_vectors), id))
        << "adsorbent " << id;
  }
}

INSTANTIATE_TEST_SUITE_P(ExampleDecks, RunLayoutDecks,
                         ::testing::Values("Illustrative_DAC_TVSA_Degradation",  // degradation mechanisms
                                           "Illustrative_Diluted_Bed",           // a mixed layer, no mechanisms
                                           "Illustrative_TSA_13X"));             // one adsorbent, no mechanisms

// The degradation deck has a non-empty block, so the comparison above is not
// between two empty layouts.
TEST(RunLayout, DegradationDeckHasTargets) {
  Simulation sim;
  sim.Load((kDecks / "Illustrative_DAC_TVSA_Degradation.json").string());
  ASSERT_TRUE(RunShort(sim).Ok());
  const DegradationQuadratureLayout layout = DegradationQuadratureLayout::For(sim);
  EXPECT_FALSE(layout.Empty());
  EXPECT_EQ(layout.n_cells, sim.RunModel().NumberOfCells());
  EXPECT_FALSE(sim.Degradation().targets.empty());
}

// The layout is the run's: replacing the deck after the run does not change it.
TEST(RunLayout, KeepsTheRunLayoutWhenTheDeckIsReplaced) {
  Simulation sim;
  sim.Load((kDecks / "Illustrative_TSA_13X.json").string());
  ASSERT_TRUE(RunShort(sim, 8).Ok());
  const int cells = sim.RunModel().NumberOfCells();
  const std::vector<double> volume = sim.RunModel().Domain().volume;
  ASSERT_GT(cells, 0);

  UserData other;
  LoadFromJson(other, (kDecks / "Illustrative_DAC_TVSA_Degradation.json").string());
  sim.SetData(std::move(other));
  EXPECT_FALSE(sim.RunModel().Empty());
  EXPECT_EQ(sim.RunModel().NumberOfCells(), cells);
  EXPECT_EQ(sim.RunModel().Domain().volume, volume);
}

}  // namespace
}  // namespace adsim
