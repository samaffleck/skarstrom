/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The CSS check must not stop while the end-of-cycle state change is rising
// (CyclicSteadyState::StateChangeRising).
//
// The deck is the isothermal 13X Kr/Xe cycle of Luberti & Wright (2026),
// Run 26 (P/F 0.14, 9 bar, 50 cells), as the paper suite builds it
// (core/test/papers/luberti_2026/, saved with LUBERTI_SAVE), with the default
// CSS rule: per-component balance, state tolerance 2e-5, 3 consecutive
// cycles, 5 minimum cycles. The bed starts with pure Kr. Measured (Linux,
// GCC, no acceleration), state change by cycle (0-based):
//
//   cycle   3        4        5        6        7
//   change  3.08e-5  1.36e-5  8.01e-6  1.37e-5  3.78e-5
//   Kr recovery  57.11 % at cycles 3-5, 57.03 % at 6, then down to 50.80 %
//
// Cycles 4, 5 and 6 pass the single-cycle test, so the rule without the
// rising check stopped at cycle 6 with 57.03 % Kr recovery. The CSS (a run
// of 40 cycles with the check off) is 50.796 %. With the check, cycle 6 (up
// 1.71 times on cycle 5) does not count, and the run stops at cycle 22 with
// 50.800 %. Coarser grids (20 or 30 cells) do not show the early dip, so the
// test runs the deck's own grid (about 4 s).

#include <cmath>
#include <string>

#include <gtest/gtest.h>

#include "adsim/simulation.h"

namespace adsim {

  TEST(CSSRisingState, LubertiRun26DoesNotStopOnTheEarlyPlateau) {
    Simulation sim = Simulation::FromFile("test/fixtures/Luberti2026_Run26_isothermal.json");
    auto& data = sim.Data();
    // The plain run: Anderson stops the same way, but its jumps round
    // differently on each platform.
    data.settings.acc_css.method_ = AccelerationMethod::NONE;
    ASSERT_EQ(data.settings.css.method_, CSSMethod::MASS_BALANCE_COMPONENT);
    ASSERT_EQ(data.settings.css.consecutive_cycles_, 3);
    const double tol = data.settings.css.state_tolerance_.Get();

    RunOptions options;
    options.cycles = 60;
    options.on_message = [](LogLevel, const std::string&) {};
    const RunResult run = sim.Run(options);
    ASSERT_TRUE(run.Ok()) << run.message;
    ASSERT_TRUE(run.css_reached);

    // The early plateau: cycles 4-6 pass the single-cycle test, and cycle 6's
    // change rose on cycle 5's, so the count restarts there.
    const auto history = sim.CSSHistory();
    ASSERT_GT(history.size(), 6u);
    for (int c = 4; c <= 6; ++c) EXPECT_LE(history[c].state_change, tol) << "cycle " << c;
    EXPECT_TRUE(CyclicSteadyState::StateChangeRising(history[6].state_change, history[5].state_change, tol));
    EXPECT_EQ(history[6].passing_cycles, 0);
    EXPECT_FALSE(history[6].converged);

    // The stop is past the drift, at the CSS recovery.
    EXPECT_GE(run.css_cycle, 15);
    double recovery = std::nan("");
    for (const auto& k : sim.KPIs(-1))
      if (k.component == "Krypton") recovery = k.recovery;
    ASSERT_TRUE(std::isfinite(recovery));
    EXPECT_NEAR(recovery, 0.50796, 2e-4);
  }

}  // namespace adsim
