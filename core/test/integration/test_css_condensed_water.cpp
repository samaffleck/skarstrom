/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The CSS state test on condensed water (CyclicSteadyState::CondensateChange,
// issue #576). The liquid hold-up and the wall liquid film are gone at the end
// of a TVSA cycle, so the two fields hold only integrator noise there. That
// noise must not keep a settled deck from CSS, and a real change of the liquid
// must still count.

#include <cmath>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/simulation.h"
#include "adsim/solver/cyclic_steady_state.h"

namespace adsim {

  namespace {
    constexpr double kAbsTol = CyclicSteadyState::kCondensateAbsTol;
    constexpr double kStateTolerance = 2e-5;  // the default css.state_tolerance

    void ExpectReachesCss(const std::string& deck, int by_cycle) {
      Simulation sim = Simulation::FromFile("../examples/decks/" + deck + ".json");
      sim.Data().settings.advection_scheme_ = AdvectionScheme::WENOScaled;
      sim.SetParameter("cycle.number_of_cycles", 26);
      // GUARD: the deck's own criterion, not a loosened one.
      ASSERT_EQ(sim.Data().settings.css.method_, CSSMethod::END_OF_CYCLE_STATE);
      ASSERT_DOUBLE_EQ(sim.GetParameter("css.state_tolerance"), kStateTolerance);
      ASSERT_EQ(sim.Data().settings.css.consecutive_cycles_, 3);
      const RunResult r = sim.Run();
      ASSERT_TRUE(r.Ok()) << r.message;
      EXPECT_TRUE(r.css_reached) << r.message;
      EXPECT_LE(r.css_cycle + 1, by_cycle);
    }
  }

  TEST(CSSCondensedWater, UnresolvedChangeOfADryFieldIsZero) {
    // The hold-up deck at the ends of cycles 13 and 14 with weno_scaled: the
    // noise is of either sign, and one cell is just above the tolerance.
    const std::vector<double> previous(20, 0.0);
    std::vector<double> current(20, -5e-11);
    current.back() = -1.21e-6;
    EXPECT_EQ(CyclicSteadyState::CondensateChange(current, previous), 0.0);
    EXPECT_EQ(CyclicSteadyState::CondensateChange(previous, previous), 0.0);
  }

  TEST(CSSCondensedWater, ResolvedChangeCounts) {
    // Uniform fields, so that RMS(x) = x: (|a - b| - abstol) / max(a, abstol).
    auto change = [](double a, double b) {
      return CyclicSteadyState::CondensateChange(std::vector<double>(10, a), std::vector<double>(10, b));
    };
    // Wet: the subtraction is 1e-6 of the scale, well below the tolerance.
    EXPECT_NEAR(change(1.0, 1.0 - 1e-3), 1e-3 - 1e-6, 1e-12);
    EXPECT_GT(change(1.0, 1.0 - 2.2e-5), kStateTolerance);
    // A dry field that gets wet, a wet one that dries, and a film ten times
    // the tolerance that doubles: none passes the test.
    EXPECT_GT(change(1.0, 0.0), 0.99);
    EXPECT_GT(change(0.0, 1.0), 1e5);
    EXPECT_NEAR(change(20 * kAbsTol, 10 * kAbsTol), 0.45, 1e-9);
    EXPECT_GT(change(2.1 * kAbsTol, kAbsTol), kStateTolerance);
  }

  // Slow tier: the two decks to CSS with weno_scaled (their own scheme, set
  // here so that the test does not depend on it). They stop at cycles 12 and
  // 17, as with weno; before the fix they ran on past cycle 26 or stopped late.
  TEST(CSSCondensedWaterDecks, WallFilmReachesCssWithWenoScaled) {
    ExpectReachesCss("Illustrative_Humid_DAC_TVSA_Wall_Film", 14);
  }

  TEST(CSSCondensedWaterDecks, HoldupReachesCssWithWenoScaled) {
    ExpectReachesCss("Illustrative_Humid_DAC_TVSA_Holdup", 19);
  }

} // end adsim namespace
