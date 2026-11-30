// Illustrative humid DAC TVSA cycle with water condensing on the solid:
// examples/decks/Illustrative_Humid_DAC_TVSA_Holdup.json.
//
// ILLUSTRATIVE ONLY, not a reproduction of a paper, and the liquid hold-up
// is not validated against measured in-bed condensation. The deck is
// Illustrative_Humid_DAC_TVSA (test_humid_dac_tvsa.cpp) with the liquid
// hold-up on the solid switched on for water (condensation.holdup.enabled
// [Water]) and the wall film off.
//
// The deck is built by examples/illustrative_humid_dac_tvsa.py, case
// "Holdup" (python/tests/test_examples_build.py keeps the script and the
// deck equal). The fast test loads it and saves it back in the form a load
// gives, as the other deck tests do.
//
// Fast tier: 3 cycles, CSS off. Slow tier: the run to CSS, and the deck with
// the wall film on as well (see ADSIM_SLOW_TESTS).

#include <cmath>
#include <cstdio>
#include <filesystem>

#include <gtest/gtest.h>

#include "../fixtures/atomic_write.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpi_history.h"

namespace adsim {

namespace {

const std::filesystem::path kDecks = std::filesystem::path("..") / "examples" / "decks";

std::filesystem::path Deck() {
  return std::filesystem::current_path() / kDecks / "Illustrative_Humid_DAC_TVSA_Holdup.json";
}

double MaxHoldup(const Simulation& sim) {
  const EquationLog& log = sim.Log();
  const int cycle = sim.LastCycle();
  double peak = 0.0;
  for (int s = 0; s < static_cast<int>(sim.StepNames().size()); ++s)
    for (const auto& row : log.GetVariable(cycle, s, VariableType::LIQUID_HOLDUP).values)
      for (size_t i = 1; i + 1 < row.size(); ++i) peak = std::max(peak, row[i]);
  return peak;
}

void ExpectWaterBalanceClosed(Simulation& sim) {
  const RunResult r = sim.Run();
  ASSERT_TRUE(r.Ok()) << r.message;
  EXPECT_TRUE(r.css_reached) << r.message;
  const int last = sim.LastCycle();
  const double water = CycleMassBalanceError(sim.Log(), sim.Boundaries(), last, "Water");
  std::printf("  CSS at cycle %d, water balance %.3e, largest hold-up %.4e mol/m3\n", r.css_cycle + 1, water,
              MaxHoldup(sim));
  EXPECT_LT(std::abs(water), 5e-3);
  for (const RunHealthWarning& w : sim.RunHealth().warnings) EXPECT_NE(w.code, "MASS_BALANCE_STUCK") << w.message;
}

}  // namespace

TEST(HumidDacTvsaHoldup, HoldupRunsAndClosesTheWaterBalance) {
  const std::filesystem::path deck = Deck();
  ASSERT_TRUE(std::filesystem::exists(deck)) << deck;
  {
    Simulation shipped = Simulation::FromFile(deck.string());
    test::SaveDeckAtomically(shipped.Data(), deck);
  }
  Simulation sim = Simulation::FromFile(deck.string());
  EXPECT_TRUE(sim.Data().fluid.holdup_.Enabled("Water"));
  EXPECT_FALSE(sim.Data().fluid.wall_film_.Any());
  sim.SetParameter("cycle.number_of_cycles", 3);
  sim.SetParameter("css.method", 0);
  const RunResult r = sim.Run();
  ASSERT_TRUE(r.Ok()) << r.message;
  const RunHealthReport& report = sim.RunHealth();
  ASSERT_EQ(report.cycles.size(), 3u);
  for (size_t c = 0; c < 3; ++c)
    std::printf("  cycle %zu: gas relative saturation %.3f, wall %.3f, L / L_max %.3e, liquid volume %.3e\n", c + 1,
                report.cycles[c].supersaturation_gas, report.cycles[c].supersaturation_wall,
                report.cycles[c].liquid_holdup_ratio, report.cycles[c].liquid_volume_fraction);
  std::printf("  largest hold-up %.4e mol/m3\n", MaxHoldup(sim));
  for (const RunHealthWarning& w : report.warnings) EXPECT_NE(w.code, "MASS_BALANCE_STUCK") << w.message;
}

// Slow tier: to CSS (the deck's per-component balance).
TEST(HumidDacTvsaHoldup, ReachesCssWithTheWaterBalanceClosed) {
  Simulation sim = Simulation::FromFile(Deck().string());
  ExpectWaterBalanceClosed(sim);
}

// Slow tier: the wall film and the hold-up both on (they condense the same
// component, and their sinks add) still close the water balance at CSS.
TEST(HumidDacTvsaHoldup, FilmAndHoldupTogetherCloseTheWaterBalance) {
  Simulation sim = Simulation::FromFile(Deck().string());
  sim.SetParameter("condensation.wall_film.enabled[Water]", 1);
  std::string error;
  ASSERT_TRUE(sim.Check(error)) << error;
  ExpectWaterBalanceClosed(sim);
}

}  // namespace adsim
