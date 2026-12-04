/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// CSS acceleration must not cost cycles (issue #466).
//
// Haghpanah2013_Fig5Benchmark (four-step CO2/N2 VSA, 10 cells) as shipped,
// with each acceleration method against the plain run. At the end of its
// cycle (the end of the evacuation) the bed holds no N2: its mole fraction is
// about 1e-11 and its loading 1e-14 mol/kg, round-off of either sign. Before
// the fix, measured on Linux (GCC), cycle of the CSS stop (0-based):
//
//   method          stop   scratch cycles
//   none              86
//   Aitken            87
//   Anderson         249
//   Newton-Krylov    165   692 (27 solves)
//
// Aitken and Anderson weighted each field by its own RMS, so N2's round-off
// outweighed the bed's real change (the wall temperature and the CO2
// loading, which approach the CSS at a rate of 0.951 per cycle): the jumps
// fitted the noise and did not move the state towards the CSS. Newton-Krylov
// fits in the state test's norm, but its damping (Glover) halved each step
// towards zero for the N2 entries, so alpha was about 1e-7 and no solve could
// move. Aitken and Anderson now scale the composition fields as the state
// test does, and the damping leaves an entry within the solve tolerance of
// zero to the projection's clipping. After the fix, on the deck as re-saved
// with the internal_energy convention fix (#417), with the Newton-Krylov
// start rule and cycle cap (#471):
//
//   method          stop   scratch cycles   CO2 purity / recovery error
//   none              95                    3.9e-7 / 1.8e-5
//   Aitken            47                    5.7e-7 / 1.5e-5
//   Anderson          38                    5.9e-7 / 1.6e-5
//   Newton-Krylov     15    24 (1 solve)    2.3e-7 / 7.0e-7
//
// The errors are against a 1000-cycle plain run with the CSS check off
// (kRefPurity, kRefRecovery); the plain stop's own error (1.8e-5) is inside
// the allowance used by CSSAndersonDecks.
//
// Each method must stop no later than the plain run, at the same CSS (the
// KPI distance as in CSSAndersonDecks). Newton-Krylov's scratch cycles are
// cycles the user waits for too: live and scratch cycles together must not
// exceed the plain run's cycles (issue #471). On the current deck (Linux,
// GCC), plain 96 cycles (stop 95); Newton-Krylov before the start rule and
// the cycle cap 14 + 83 scratch = 97 (a solve after cycle 3, at a natural
// change of 0.26, spent 39 cycles without converging and made the next solve
// run at the tighter reltol); now the first solve waits for a natural change
// of at most 0.05 (after cycle 11) and converges in 24 cycles: 16 + 24 = 40.
// Slow tier: four runs, about 30 s.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include <gtest/gtest.h>

#include "adsim/simulation.h"

namespace adsim {

  namespace {
    constexpr const char* kDeck = "../examples/decks/Haghpanah2013_Fig5Benchmark.json";
    // CO2, 1000-cycle plain run with the CSS check off (re-measured after the
    // deck changed with the internal_energy convention fix, #417).
    constexpr double kRefPurity = 0.982751926;
    constexpr double kRefRecovery = 0.817414340;
    constexpr double kKpiAllowance = 5e-5;

    struct Outcome {
      int stop = -1;            // 0-based CSS cycle
      int scratch_cycles = 0;   // Newton-Krylov cycle-map evaluations
      int jumps = 0;            // committed re-seeds
      double kpi_distance = 0.0;
    };

    Outcome RunTo(AccelerationMethod method) {
      Outcome out;
      Simulation sim = Simulation::FromFile(kDeck);
      EXPECT_NE(sim.Data().settings.css.method_, CSSMethod::NONE);  // GUARD: the deck stops at CSS
      sim.Data().settings.acc_css.method_ = method;
      RunOptions options;
      options.log_level = LogLevel::MEDIUM;
      options.on_message = [&out](LogLevel, const std::string& m) {
        if (m.find("CSS acceleration applied") != std::string::npos) ++out.jumps;
      };
      const RunResult run = sim.Run(options);
      EXPECT_TRUE(run.Ok()) << run.message;
      EXPECT_TRUE(run.css_reached) << AccelerationMethodList[static_cast<int>(method)] << ": no CSS";
      out.stop = run.css_cycle;
      for (const auto& r : sim.CSSHistory())
        if (r.newton_iterations >= 0) out.scratch_cycles += r.newton_cycles;
      for (const auto& k : sim.KPIs(-1)) {
        if (k.component != "CarbonDioxide") continue;
        out.kpi_distance = std::max(std::abs(k.purity - kRefPurity), std::abs(k.recovery - kRefRecovery));
      }
      std::printf("  %-22s stop %3d, %2d jumps, %3d scratch cycles, KPI distance %.2e\n",
                  AccelerationMethodList[static_cast<int>(method)], out.stop, out.jumps,
                  out.scratch_cycles, out.kpi_distance);
      return out;
    }
  }  // namespace

  TEST(CSSAccelerationDecks, Haghpanah2013Fig5BenchmarkNoMethodCostsCycles) {
    const Outcome plain = RunTo(AccelerationMethod::NONE);
    ASSERT_GE(plain.stop, 0);
    const double allowed_distance = std::max(plain.kpi_distance, kKpiAllowance);

    for (AccelerationMethod method : {AccelerationMethod::AITKEN, AccelerationMethod::ANDERSON,
                                      AccelerationMethod::NEWTON_KRYLOV}) {
      const char* name = AccelerationMethodList[static_cast<int>(method)];
      const Outcome acc = RunTo(method);
      ASSERT_GE(acc.stop, 0) << name;
      EXPECT_GT(acc.jumps, 0) << name;
      EXPECT_LE(acc.stop, plain.stop) << name << " needs more cycles than the plain run";
      EXPECT_LE(acc.kpi_distance, allowed_distance) << name << " stops further from the CSS";
      if (method == AccelerationMethod::NEWTON_KRYLOV) {
        const int total = acc.stop + 1 + acc.scratch_cycles;
        EXPECT_LE(total, plain.stop + 1)
            << "Newton-Krylov: " << acc.stop + 1 << " cycles and " << acc.scratch_cycles << " scratch cycles";
      }
    }
  }

}  // namespace adsim
