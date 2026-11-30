// Illustrative steam-regenerated DAC TVSA cycle with water condensing on the
// solid: examples/decks/Illustrative_Steam_DAC_TVSA.json.
//
// ILLUSTRATIVE ONLY, not a reproduction of a paper, and the liquid hold-up
// is not validated against measured in-bed condensation (no open dataset
// with measured in-bed condensate is known). Five steps on APDES-NFC:
// adsorption of humid air (20 C, 50 % RH), evacuation to 0.3 bar, a purge of
// steam at 0.3 bar and 80 C (dew point 69 C) onto a bed near 28 C, drying at
// 50 mbar, pressurisation. A 75 C jacket keeps the wall above the dew point
// from evacuation to pressurisation. The sorbent takes up water slowly, so
// at the steam front the gas passes saturation at the bed temperature and
// water condenses on the solid (condensation.holdup.enabled[Water]; about
// 70 mol/m3 of bed at the feed end); the hold-up evaporates as the hot steam
// behind the front reaches it, and none is left at the end of the steam
// step. LIQUID_HOLDUP stays silent (L / L_max 2.2e-3, 0.13 % of the void).
//
// SUPERSATURATION fires, in the gas, at the condensation front: the hold-up
// grows only while the gas is supersaturated at the bed temperature (the
// check's threshold is 1). The largest value, 2.31, is in the first cell for
// a fraction of a second as the steam meets the cold bed. The wall stays
// below saturation (0.79) thanks to the jacket.
//
// The deck is built by examples/illustrative_steam_dac_tvsa.py
// (python/tests/test_examples_build.py keeps the script and the deck equal).
// The fast test loads it and saves it back in the form a load gives, as the
// other deck tests do.
//
// Fast tier: 3 cycles, CSS off. Slow tier: the run to CSS (57 cycles,
// about 1 min; see ADSIM_SLOW_TESTS).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <string>

#include <gtest/gtest.h>

#include "../fixtures/atomic_write.h"
#include "adsim/simulation.h"
#include "adsim/solver/kpi_history.h"

namespace adsim {

namespace {

const std::filesystem::path kDecks = std::filesystem::path("..") / "examples" / "decks";

std::filesystem::path Deck() {
  return std::filesystem::current_path() / kDecks / "Illustrative_Steam_DAC_TVSA.json";
}

// Steps: 0 adsorption, 1 evacuation, 2 steam purge, 3 drying, 4 pressurisation.
constexpr int kSteam = 2;

// The largest hold-up of step s of the last cycle, or of its last logged row.
double MaxHoldup(const Simulation& sim, int step, bool last_row_only = false) {
  const AxialProfile p = sim.Profile("liquid_holdup", {}, -1, step);
  double peak = 0.0;
  const size_t start = last_row_only && p.rows > 0 ? (p.rows - 1) * p.cols : 0;
  for (size_t k = start; k < p.values.size(); ++k) peak = std::max(peak, p.values[k]);
  return peak;
}

void ExpectCondensesAndEvaporates(const Simulation& sim) {
  const double steam = MaxHoldup(sim, kSteam);
  const double end_of_steam = MaxHoldup(sim, kSteam, true);
  double other = 0.0;
  for (int s : {0, 1, 3, 4}) other = std::max(other, MaxHoldup(sim, s));
  std::printf("  hold-up: largest %.3f mol/m3 in the steam purge, %.3e at its end, %.3e in the other steps\n", steam,
              end_of_steam, other);
  EXPECT_GT(steam, 30.0);
  EXPECT_LT(end_of_steam, 1e-3);
  EXPECT_LT(other, 1.0);
  const RunHealthReport& report = sim.RunHealth();
  for (const RunHealthWarning& w : report.warnings) {
    EXPECT_NE(w.code, "LIQUID_HOLDUP") << w.message;
    EXPECT_NE(w.code, "MASS_BALANCE_STUCK") << w.message;
    if (w.code == "SUPERSATURATION") EXPECT_EQ(w.step_name, "Steam purge") << w.message;
  }
  const RunHealthCycle& last = report.cycles.back();
  std::printf("  relative saturation: gas %.3f, wall %.3f; L / L_max %.3e, liquid %.3e of the void\n",
              last.supersaturation_gas, last.supersaturation_wall, last.liquid_holdup_ratio,
              last.liquid_volume_fraction);
  EXPECT_LT(last.supersaturation_gas, 2.5);   // the condensation front (2.31)
  EXPECT_LT(last.supersaturation_wall, 1.0);  // the jacket keeps the wall dry (0.79)
}

}  // namespace

TEST(SteamDacTvsa, SteamCondensesOnTheBedAndEvaporates) {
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
  ASSERT_EQ(sim.RunHealth().cycles.size(), 3u);
  ExpectCondensesAndEvaporates(sim);
}

// Slow tier: to CSS (the deck's per-component balance), with the water
// balance closed.
TEST(SteamDacTvsa, ReachesCssWithTheWaterBalanceClosed) {
  Simulation sim = Simulation::FromFile(Deck().string());
  const RunResult r = sim.Run();
  ASSERT_TRUE(r.Ok()) << r.message;
  EXPECT_TRUE(r.css_reached) << r.message;
  const int last = sim.LastCycle();
  const double water = CycleMassBalanceError(sim.Log(), sim.Boundaries(), last, "Water");
  std::printf("  CSS at cycle %d, water balance %.3e\n", r.css_cycle + 1, water);
  EXPECT_LT(std::abs(water), 5e-3);
  ExpectCondensesAndEvaporates(sim);
}

}  // namespace adsim
