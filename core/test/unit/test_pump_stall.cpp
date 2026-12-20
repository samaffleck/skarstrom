/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
// The pump_stall operating-limit warning (issue #284): a pump stream whose
// power at the bed-end pressure is zero or negative for part of its step
// moves no gas then. The case-study decks drive the blowdown and the
// evacuation with W = W_max (1 - P/p_atm), which is negative while the bed
// end is above p_atm; from the decks' initial state the feed leaves the bed
// above p_atm, so in the first cycle the pump does not start.

#include <cstdio>
#include <filesystem>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/simulation.h"
#include "adsim/solver/operating_limits.h"
#include "../fixtures/atomic_write.h"

namespace adsim {
namespace {

const std::filesystem::path kDecks = std::filesystem::current_path() / ".." / "examples" / "decks";

void Coarse(Simulation& sim) {
  sim.SetParameterText("layer[1].cells", "20");
  sim.SetParameterText("css.method", "0");
}

std::vector<OperatingWarning> Stalls(const Simulation& sim) {
  std::vector<OperatingWarning> out;
  for (const auto& w : sim.OperatingLimits().warnings)
    if (w.limit == OperatingLimit::PumpStall) out.push_back(w);
  return out;
}

void RunOneCycle(Simulation& sim) {
  std::string error;
  ASSERT_TRUE(sim.Check(error)) << error;
  RunOptions options;
  options.cycles = 1;
  const RunResult r = sim.Run(options);
  ASSERT_TRUE(r.Ok()) << r.message;
}

}  // namespace

// The first cycle of the case-study deck: the pump stalls in the blowdown
// for the whole step, and the warning names it. Switched off, it is not
// reported.
TEST(PumpStall, CaseStudyPumpStallsInTheFirstCycle) {
  Simulation sim;
  sim.Load((kDecks / "Perez2019_CaseStudy_Base.json").string());
  Coarse(sim);
  RunOneCycle(sim);
  const auto stalls = Stalls(sim);
  ASSERT_FALSE(stalls.empty());
  bool blowdown = false;
  for (const auto& w : stalls) {
    std::printf("[PUMPSTALL] step %d: %.3f of the step\n", w.step, w.value);
    EXPECT_GT(w.value, kPumpStallFraction);
    EXPECT_LE(w.value, 1.0 + 1e-12);
    EXPECT_NE(w.message.find("pump stream"), std::string::npos) << w.message;
    if (sim.Data().cycle.step_list_.at(static_cast<size_t>(w.step)).step_name_ == "Blowdown") {
      blowdown = true;
      EXPECT_GT(w.value, 0.9) << w.message;  // the whole blowdown
    }
  }
  EXPECT_TRUE(blowdown);

  sim.SetParameterText("settings.warn_pump_stall", "0");
  EXPECT_TRUE(Stalls(sim).empty());
}

// With a reference pressure above the feed-end pressure the power is
// positive at the opening, and nothing is reported.
TEST(PumpStall, NoWarningWhileThePowerIsPositive) {
  Simulation sim;
  sim.Load((kDecks / "Perez2019_CaseStudy_Base.json").string());
  Coarse(sim);
  // W = W_max (1 - P / (1.05 p_atm)) on every pump stream.
  std::vector<std::string> paths;
  const std::string tail = ".power_poly_b";
  for (const auto& p : sim.Parameters().All()) {
    const std::string& path = p.Path();
    if (path.size() > tail.size() && path.compare(path.size() - tail.size(), tail.size(), tail) == 0)
      paths.push_back(path);
  }
  int changed = 0;
  for (const auto& path : paths) {
    sim.SetParameterText(path, "-vacuum_pump_power / (1.05 * p_atm)");
    ++changed;
  }
  ASSERT_GT(changed, 0);
  RunOneCycle(sim);
  EXPECT_TRUE(Stalls(sim).empty());
}

// The switch is written to a deck only when it is off: a deck that keeps
// the default saves without it, and both states load back.
TEST(PumpStall, SettingIsSavedOnlyWhenOff) {
  Simulation sim;
  sim.Load((kDecks / "Perez2019_A.json").string());
  EXPECT_TRUE(sim.Data().settings.warnings_.pump_stall);
  EXPECT_EQ(adsim::test::V1DeckText(sim.Data(), "simulation").find("Pump_Stall"), std::string::npos);

  sim.Data().settings.warnings_.pump_stall = false;
  const std::string off = adsim::test::V1DeckText(sim.Data(), "simulation");
  EXPECT_NE(off.find("Pump_Stall"), std::string::npos);
  Simulation copy;
  copy.LoadJson(off);
  EXPECT_FALSE(copy.Data().settings.warnings_.pump_stall);
}

}  // namespace adsim
