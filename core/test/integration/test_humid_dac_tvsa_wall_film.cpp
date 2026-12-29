// Illustrative humid DAC TVSA cycle with water condensing on the wall:
// examples/decks/Illustrative_Humid_DAC_TVSA_Wall_Film.json.
//
// ILLUSTRATIVE ONLY, not a reproduction of a paper. The deck is
// Illustrative_Humid_DAC_TVSA (test_humid_dac_tvsa.cpp) with the wall liquid
// film switched on for water (condensation.wall_film.enabled[Water]). Without
// the film, the water-rich gas that the heating step leaves passes its
// saturation pressure at the cold wall in the cooling step (relative
// saturation 2.13, 2.39, 2.56 in cycles 1-3, 1.41 at CSS). With the film, the
// vapour above saturation condenses on the wall, so the wall measure falls.
//
// The deck is built by examples/illustrative_humid_dac_tvsa.py, case
// "WallFilm" (python/tests/test_examples_build.py keeps the script and the
// deck equal). The fast test loads it and saves it back in the form a load
// gives, as the other deck tests do.
//
// Fast tier: 3 cycles, CSS off. Slow tier: the run to CSS (see
// ADSIM_SLOW_TESTS).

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

double MaxFilm(const Simulation& sim) {
  const EquationLog& log = sim.Log();
  const int cycle = sim.LastCycle();
  double peak = 0.0;
  for (int s = 0; s < static_cast<int>(sim.StepNames().size()); ++s)
    for (const auto& row : log.GetVariable(cycle, s, VariableType::WALL_LIQUID_FILM).values)
      for (size_t i = 1; i + 1 < row.size(); ++i) peak = std::max(peak, row[i]);
  return peak;
}

}  // namespace

TEST(HumidDacTvsaWallFilm, FilmTakesTheVapourAboveSaturationAtTheWall) {
  const std::filesystem::path deck = std::filesystem::current_path() / kDecks / "Illustrative_Humid_DAC_TVSA_Wall_Film.json";
  ASSERT_TRUE(std::filesystem::exists(deck)) << deck;
  {
    Simulation shipped = Simulation::FromFile(deck.string());
    test::SaveDeckAtomically(shipped.Data(), deck);
  }

  auto run3 = [](const std::filesystem::path& path, bool film) {
    Simulation sim = Simulation::FromFile(path.string());
    EXPECT_EQ(sim.Data().fluid.wall_film_.Enabled("Water"), film);
    sim.SetParameter("cycle.number_of_cycles", 3);
    sim.SetParameter("css.method", 0);
    const RunResult r = sim.Run();
    EXPECT_TRUE(r.Ok()) << r.message;
    return sim;
  };
  Simulation with = run3(deck, true);
  Simulation without = run3(std::filesystem::current_path() / kDecks / "Illustrative_Humid_DAC_TVSA.json", false);

  const RunHealthReport& a = with.RunHealth();
  const RunHealthReport& b = without.RunHealth();
  ASSERT_EQ(a.cycles.size(), 3u);
  ASSERT_EQ(b.cycles.size(), 3u);
  for (size_t c = 0; c < 3; ++c) {
    std::printf("  cycle %zu: wall relative saturation %.3f with the film, %.3f without; gas %.3f / %.3f\n", c + 1,
                a.cycles[c].supersaturation_wall, b.cycles[c].supersaturation_wall, a.cycles[c].supersaturation_gas,
                b.cycles[c].supersaturation_gas);
    EXPECT_LT(a.cycles[c].supersaturation_wall, b.cycles[c].supersaturation_wall) << "cycle " << c + 1;
  }
  // The film forms and its water closes the cycle balance.
  const double peak = MaxFilm(with);
  std::printf("  largest film %.4e mol/m2\n", peak);
  EXPECT_GT(peak, 1e-3);
  for (const RunHealthWarning& w : with.RunHealth().warnings) EXPECT_NE(w.code, "MASS_BALANCE_STUCK") << w.message;
  // With the film on, water is judged only on the gas at the end of each
  // step (issue #386): no SUPERSATURATION. Without it, the cold wall fires.
  std::printf("  gas relative saturation at the end of a step: %.4f with the film\n",
              a.cycles.back().supersaturation_step_end);
  for (const RunHealthWarning& w : a.warnings) EXPECT_NE(w.code, "SUPERSATURATION") << w.message;
  EXPECT_TRUE(std::isnan(b.cycles.back().supersaturation_step_end));
  bool fires_without = false;
  for (const RunHealthWarning& w : b.warnings) fires_without = fires_without || w.code == "SUPERSATURATION";
  EXPECT_TRUE(fires_without);
}

// Slow tier: to CSS (the deck's per-component balance).
TEST(HumidDacTvsaWallFilm, ReachesCssWithTheWaterBalanceClosed) {
  const std::filesystem::path deck = std::filesystem::current_path() / kDecks / "Illustrative_Humid_DAC_TVSA_Wall_Film.json";
  Simulation sim = Simulation::FromFile(deck.string());
  // WENO: with a wall film on this coarse grid, WENOScaled (the default) and
  // Upwind do not settle to CSS (issue #576).
  sim.Data().settings.advection_scheme_ = AdvectionScheme::WENO;
  const RunResult r = sim.Run();
  ASSERT_TRUE(r.Ok()) << r.message;
  EXPECT_TRUE(r.css_reached) << r.message;
  const int last = sim.LastCycle();
  const double water = CycleMassBalanceError(sim.Log(), sim.Boundaries(), last, "Water");
  std::printf("  CSS at cycle %d, water balance %.3e, wall saturation %.3f\n", r.css_cycle + 1, water,
              sim.RunHealth().cycles.back().supersaturation_wall);
  EXPECT_LT(std::abs(water), 5e-3);
  for (const RunHealthWarning& w : sim.RunHealth().warnings) EXPECT_NE(w.code, "MASS_BALANCE_STUCK") << w.message;
  EXPECT_LT(sim.RunHealth().cycles.back().supersaturation_wall, 1.41);  // 1.41 at CSS without the film
}

}  // namespace adsim
