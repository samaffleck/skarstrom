/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// Anderson acceleration of the approach to cyclic steady state on two bundled
// decks, as shipped (their own grid, start and CSS settings).
//
// Measured on these decks (cycle of the CSS stop, 0-based; Linux, GCC):
//
//   deck          plain  Aitken  Anderson
//   Perez2019_A      47      32        31
//   Perez2019_E     163      38        32
//
// Unchanged when re-measured on 2026-12-12, with the rule that a cycle whose
// state change rises does not pass. Re-measured 2026-12-03 when Aitken and
// Anderson began to fit in the state test's norm (issue #466; before, Anderson stopped at 35 and 41, Aitken at
// 32 and 53). Measured 2026-11-17 with each component's own dispersion
// coefficient (with one D_m for every component E's plain stop was 195,
// Aitken 59, Anderson 43).
//
// The reference KPIs are those of a long plain run with the CSS check off
// (cycle 499 for A, 999 for E). Over its last 300 cycles the reference
// itself wanders by 3e-8 (A) and 5e-7 (E) in purity and 2e-6 (A) and 5e-6
// (E) in recovery. The stops, references and errors were measured on the
// decks with the gas held in the bed voids only (particle_void_fraction 0;
// Aitken for A not re-measured), with the KPIs on the quadrature integrals
// and outlet component flows on the face composition (the references moved
// by up to 9e-5 when that became the reported basis); E re-measured when its
// vents got an N2 backflow composition and the outlet node mixing (its CSS
// moved by 1.2e-4 in purity and 8e-5 in recovery); re-measure them
// whenever the decks' inputs or the KPI basis change. Each test runs Anderson
// only (a plain run of E takes 70 s) and checks that it stops well before the
// plain run, at the same CSS.
//
// "The same CSS" is a KPI distance: the larger of the purity and recovery
// errors against the reference (as css_state_compare.h measures KPIs). The
// Anderson stop must be no further from the reference than the plain stop,
// or within kKpiAllowance (1e-4, the bound to which CSSRobustDeck holds a
// plain stop of the same stop rule). The stop rule bounds the change of the bed state over a cycle, not
// each KPI, so a stop may sit on either side of the reference in each KPI;
// which KPI comes out closer depends on the direction of the residual left
// at the stop. For Anderson that direction follows its jumps (a least-squares
// fit over the last cycles), which round differently on each compiler and
// CPU, so the stop cycle and the KPI split change between platforms while
// the distance stays inside the stop rule's resolution. Measured, Perez2019_E
// (purity error, recovery error; plain: 6.6e-5, 2.7e-5 on Linux):
//
//   Linux (GCC)            stop 43   4.4e-6   4.8e-6
//   macOS arm64 (clang)    stop 42   2.5e-5   5.8e-5
//
// Before, each KPI was held to max(its plain error, 5e-5): macOS failed on
// recovery (5.8e-5) while its distance (5.8e-5) is inside the plain stop's
// (6.6e-5). The plain stop and the reference are smooth plain runs; on Linux
// the plain stop reproduces the pinned errors to 1e-8, and plain cycles
// continued from the Anderson stop move its KPIs by at most 1e-5 over 40
// cycles (E), so the reference is not where the platforms differ.
//
// All of the above is on the decks with the ambient and wall ends at 293 K,
// as they were before the paper replication moved them to the rig's 298 K
// (2026-12-02); the test sets them back (HoldAt293K), since it tests the
// accelerator, not the paper. At 298 K (Linux, 2026-12-12, with the rule that
// a rising state change does not pass) E's plain stop is 166 and its Anderson
// stop 30, 13 tolerances from the reference in the state norm (plain 26) but
// 8.6e-5 from it in recovery (plain 4.8e-5); A stops at 53 and 31
// (docs/cyclic-steady-state.md).
//
// The spread of the Anderson stop of E at the stop rule's resolution
// (2026-12-06, Linux, GCC): 30 runs with the ambient temperature moved by
// 1e-9 to 2e-5 K (a 1e-9 K change is a rounding-level change of the inputs)
// stop at cycles 30 to 33, with purity errors of 2.9e-5 to 3.8e-5 and
// recovery errors of 5.0e-5 to 8.9e-5; 18 of the 30 stop at cycle 31 with a
// recovery error of 7.2e-5 to 7.8e-5. The unperturbed run stops at 32 at
// 5.4e-5, the low end. MSVC stops at 31 at 7.6e-5. All of them pass the
// state test for the consecutive cycles that the rule requires; the rule
// bounds the state change per cycle, and the KPI distance it leaves depends
// on where the last jump lands. The allowance was 6e-5, set from the one
// Linux stop, so most rounding-level changes failed it. It is now 1e-4. A
// stays near 3e-6 in recovery under the same changes.
// Slow tier: about 30 s (A) and 20 s (E).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include <gtest/gtest.h>

#include "adsim/simulation.h"

namespace adsim {

  namespace {
    struct DeckCase {
      const char* deck;
      int plain_stop;           // measured, plain run
      int max_anderson_stop;    // bound for the Anderson stop
      double ref_purity;        // CO2, long plain run
      double ref_recovery;
      double plain_purity_error;    // |plain stop - reference|, measured
      double plain_recovery_error;
    };

    // The 1e-4 to which CSSRobustDeck holds a plain stop of the same rule.
    // Rounding-level changes of the inputs move the Anderson stop of
    // Perez2019_E between cycles 30 and 33 and its KPI distance between
    // 5.0e-5 and 8.9e-5 (header); the plain stop is at 5.2e-5.
    constexpr double kKpiAllowance = 1e-4;

    void CheckAnderson(const DeckCase& c) {
      // The decks before 2026-12-05 (N2 start, measured adsorption pressures):
      // test/fixtures/legacy. The test checks the accelerator, not the paper.
      Simulation sim = Simulation::FromFile(std::string("test/fixtures/legacy/") + c.deck + "_feed_loaded.json");
      sim.SetParameter("bed.ambient_temperature", 293.0);  // HoldAt293K (header)
      sim.SetParameter("wall.fixed_temperature", 293.0);
      ASSERT_NE(sim.Data().settings.css.method_, CSSMethod::NONE);  // GUARD: the deck stops at CSS
      sim.Data().settings.acc_css.method_ = AccelerationMethod::ANDERSON;
      sim.Data().cycle.number_of_cycles_ = 300;
      int applied = 0;
      RunOptions options;
      options.log_level = LogLevel::MEDIUM;
      options.on_message = [&applied](LogLevel, const std::string& m) {
        if (m.find("CSS acceleration applied") != std::string::npos) ++applied;
      };
      const RunResult run = sim.Run(options);
      ASSERT_TRUE(run.Ok()) << run.message;
      ASSERT_TRUE(run.css_reached) << c.deck << ": no CSS in 300 cycles with Anderson";

      const KPIRecord* co2 = nullptr;
      const auto kpis = sim.KPIs(-1);  // keep alive: co2 points into it
      for (const auto& k : kpis)
        if (k.component == "CarbonDioxide") co2 = &k;
      ASSERT_NE(co2, nullptr);
      const double purity_error = std::abs(co2->purity - c.ref_purity);
      const double recovery_error = std::abs(co2->recovery - c.ref_recovery);
      std::printf("  %s: Anderson stop at cycle %d (plain %d), %d jumps; purity error %.2e"
                  " (plain %.2e), recovery error %.2e (plain %.2e)\n",
                  c.deck, run.css_cycle, c.plain_stop, applied, purity_error, c.plain_purity_error,
                  recovery_error, c.plain_recovery_error);

      EXPECT_GT(applied, 0);
      EXPECT_LE(run.css_cycle, c.max_anderson_stop) << c.deck << ": Anderson no longer shortens the run";
      // At the same CSS: the KPI distance (header), not each KPI.
      const double distance = std::max(purity_error, recovery_error);
      const double plain_distance = std::max(c.plain_purity_error, c.plain_recovery_error);
      EXPECT_LE(distance, std::max(plain_distance, kKpiAllowance))
          << c.deck << ": purity error " << purity_error << ", recovery error " << recovery_error;
    }
  }  // namespace

  TEST(CSSAndersonDecks, Perez2019AStopsSoonerAtTheSameKpis) {
    // Reference: cycle 499, CSS check off. Plain stop 47: purity 0.9952991418,
    // recovery 0.5973034897 (2026-12-12; errors 1e-9 and 2.8e-5, inside the
    // allowance like the pinned ones below).
    CheckAnderson({"Perez2019_A", 47, 40, 0.9952991407, 0.5972750574, 6.4e-7, 3.1e-5});
  }

  TEST(CSSAndersonDecks, Perez2019EStopsSoonerAtTheSameKpis) {
    // Reference: cycle 999, CSS check off (it wanders by 1e-7 in purity and
    // 1.3e-6 in recovery over its last 300 cycles). Plain stop 163: purity
    // 0.8725939128, recovery 0.9325080033 (2026-12-12; errors 5.4e-5 and
    // 4.6e-5).
    CheckAnderson({"Perez2019_E", 163, 70, 0.8725396620, 0.9324622930, 5.2e-5, 4.9e-5});
  }

}  // namespace adsim
