// Illustrative humid DAC TVSA cycle with water condensing on the solid:
// examples/decks/Illustrative_Humid_DAC_TVSA_Holdup.json.
//
// ILLUSTRATIVE ONLY, not a reproduction of a paper, and the liquid hold-up
// is not validated against measured in-bed condensation. The deck is
// Illustrative_Humid_DAC_TVSA (test_humid_dac_tvsa.cpp) with the liquid
// hold-up on the solid switched on for water (condensation.holdup.enabled
// [Water]), the wall film off, and chilled water (8 C) in the jacket and the
// internal exchanger during adsorption. The 20 C humid air (p_w = 1.15 kPa)
// is supersaturated against the cold bed (p_sat(8 C) = 1.07 kPa): once the
// sorbent near the feed end is loaded, the excess vapour condenses there
// (about 35 mol/m3 of bed at CSS, at z = 1.75 cm, at the end of adsorption),
// and the hold-up evaporates again in the heating step. LIQUID_HOLDUP stays
// silent (L / L_max 1.1e-3, 0.06 % of the void), and so does SUPERSATURATION:
// water condenses, so it is judged only on the gas at the end of each step.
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
#include <map>
#include <string>
#include <vector>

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

// The largest hold-up of step s of the last cycle (every step when s < 0),
// or of its last logged row only.
double MaxHoldup(const Simulation& sim, int step = -1, bool last_row_only = false) {
  const EquationLog& log = sim.Log();
  const int cycle = sim.LastCycle();
  double peak = 0.0;
  for (int s = 0; s < static_cast<int>(sim.StepNames().size()); ++s) {
    if (step >= 0 && s != step) continue;
    const auto& rows = log.GetVariable(cycle, s, VariableType::LIQUID_HOLDUP).values;
    for (size_t r = last_row_only && !rows.empty() ? rows.size() - 1 : 0; r < rows.size(); ++r)
      for (size_t i = 1; i + 1 < rows[r].size(); ++i) peak = std::max(peak, rows[r][i]);
  }
  return peak;
}

// Steps of the deck: 0 adsorption, 1 evacuation, 2 heating, 3 cooling,
// 4 pressurisation. The hold-up forms in adsorption and is gone by the end of
// heating.
void ExpectHoldupFormsAndEvaporates(const Simulation& sim) {
  const double adsorption = MaxHoldup(sim, 0);
  const double end_of_heating = MaxHoldup(sim, 2, true);
  std::printf("  hold-up: largest %.3f mol/m3 in adsorption, %.3e at the end of heating\n", adsorption,
              end_of_heating);
  EXPECT_GT(adsorption, 10.0);
  EXPECT_LT(end_of_heating, 1e-3);
  for (const RunHealthWarning& w : sim.RunHealth().warnings) EXPECT_NE(w.code, "LIQUID_HOLDUP") << w.message;
  // Water condenses, so SUPERSATURATION judges it only at the end of each
  // step (issue #386): the hold-up keeps the gas at saturation there.
  for (const RunHealthWarning& w : sim.RunHealth().warnings) EXPECT_NE(w.code, "SUPERSATURATION") << w.message;
  std::printf("  gas relative saturation at the end of a step: %.4f\n",
              sim.RunHealth().cycles.back().supersaturation_step_end);
  EXPECT_LT(sim.RunHealth().cycles.back().supersaturation_step_end, RunHealthThresholds::kSupersaturationCondensing);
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
  ExpectHoldupFormsAndEvaporates(sim);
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
  ExpectHoldupFormsAndEvaporates(sim);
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

// Parity: with the hold-up off (and with only the wall film on), the engine
// gives the results of the engine before the hold-up was added. The golden
// sums below are the end-of-step profiles of one cycle on 10 cells, from the
// engine at the commit before this feature (Linux, GCC, Release); on Linux
// the two engines gave bit-identical series (every logged series of four
// decks). Per step: the sums over the bed cells of P, T, T_w, y_Water,
// q_Water and q_CO2. The tolerance, 1e-5 relative (absolute below 1), only
// allows for another compiler or platform: Apple clang differs from the
// golden by up to 3e-8, at the solver's tolerance.
TEST(HumidDacTvsaHoldup, BothOffMatchesTheParityGolden) {
  const std::map<std::string, std::vector<double>> golden = {
    {"Illustrative_Humid_DAC_TVSA", {
      1000001.4398468371, 2935.604186402989, 2931.910046593965, 0.11475794718974369, 26.896440430392985, 6.647143365137969,
      200000.29494798402, 2922.4794095824936, 2931.6700675727043, 0.5045751497972132, 26.71710343406166, 6.645947106604593,
      200000.0070715193, 3679.0657915911447, 3681.485996612172, 9.126778077059432, 9.612036691228933, 4.704503125334116,
      6184.96780267894, 2931.500196585134, 2931.500001144654, 9.96504535537802, 11.137319317299328, 4.856755337538736,
      999999.9280859664, 2945.0299451358983, 2931.7683290743194, 0.06980095464257914, 11.254719660326044, 4.861103998659066,
    }},
    {"Illustrative_Humid_DAC_TVSA_Wall_Film", {
      1000001.4398468477, 2935.6042078634923, 2931.9100469192044, 0.11475796934011823, 26.896439797625614, 6.6471429642373305,
      200000.29494793294, 2922.4794464879997, 2931.6700687919424, 0.5045753185921904, 26.717103419863616, 6.64594700649241,
      200000.0070714899, 3679.065796961274, 3681.4859966423037, 9.12677526778692, 9.612029404345762, 4.704503164225247,
      6185.0559922467555, 2931.5002128918386, 2931.5000012395344, 9.964870765881995, 11.137311824285703, 4.856756460700087,
      999999.9280857428, 2945.029887984618, 2931.7683276429134, 0.06980126550384276, 11.254711070898875, 4.861104208456814,
    }},
  };
  for (const auto& [name, expected] : golden) {
    Simulation sim = Simulation::FromFile((std::filesystem::current_path() / kDecks / (name + ".json")).string());
    ASSERT_FALSE(sim.Data().fluid.holdup_.Any()) << name;
    sim.SetParameter("layer[1].cells", 10);
    sim.SetParameter("cycle.number_of_cycles", 1);
    sim.SetParameter("css.method", 0);
    const RunResult r = sim.Run();
    ASSERT_TRUE(r.Ok()) << r.message;
    const EquationLog& log = sim.Log();
    const int cycle = sim.LastCycle();
    const std::vector<int>& cells = log.GetDomain().bed_cell_indices;  // no ghosts
    auto sum = [&cells](const std::vector<double>& row) {
      double s = 0.0;
      for (int i : cells) s += row[i];
      return s;
    };
    std::vector<double> got;
    for (int s = 0; s < static_cast<int>(sim.StepNames().size()); ++s) {
      for (VariableType v : {VariableType::PRESSURE, VariableType::TEMPERATURE, VariableType::WALL_TEMPERATURE})
        got.push_back(sum(log.GetVariable(cycle, s, v).values.back()));
      got.push_back(sum(log.GetComponentVariable(cycle, s, ComponentVariableType::MOLE_FRACTION, "Water").values.back()));
      for (const char* c : {"Water", "CarbonDioxide"})
        got.push_back(sum(log.GetComponentVariable(cycle, s, ComponentVariableType::ADSORBED_CONCENTRATION, c).values.back()));
    }
    ASSERT_EQ(got.size(), expected.size()) << name;
    for (size_t k = 0; k < got.size(); ++k)
      EXPECT_NEAR(got[k], expected[k], 1e-5 * std::max(std::abs(expected[k]), 1.0)) << name << " entry " << k;
  }
}

}  // namespace adsim
