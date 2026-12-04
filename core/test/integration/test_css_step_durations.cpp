/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The cyclic steady state of a deck whose step ends on a pressure
// (StepEndCondition): the step's length is a result of the bed state, so the
// CSS test also needs the step durations to settle
// (CyclicSteadyState::StepDurationChange, part of EndOfCycleStateChange).
//
// Haghpanah2013_Fig5Benchmark (four-step CO2/N2 VSA, 10 cells) with its
// evacuation ending when the pressure at the closed top falls to 6.5 kPa
// (at its fixed 100 s it ends near 6.1 kPa; the bottom follows a set
// boundary pressure, so watching it would end the step at the same instant
// every cycle). The evacuation's length then changes from cycle to cycle
// while the bed loads up. Measured (Linux, GCC): the plain run stops at
// cycle 97 with an 81.158 s evacuation; Aitken at 50, Anderson at 37 and
// Newton-Krylov at 15, all within 1e-4 of that length. The two runs to CSS
// are in the slow tier (ADSIM_SLOW_TESTS).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

#include <gtest/gtest.h>

#include "adsim/simulation.h"
#include "adsim/solver/coupled_solver.h"
#include "adsim/solver/cyclic_steady_state.h"

namespace adsim {

  namespace {
    constexpr const char* kDeck = "../examples/decks/Haghpanah2013_Fig5Benchmark.json";
    constexpr double kTarget = 6.5e3;  // [Pa] the evacuation's end pressure at the top

    void EndEvacuationOnPressure(UserData& data) {
      Step& evac = data.cycle.GetStep("Evacuation");
      evac.end_condition_.enabled_ = true;
      evac.end_condition_.location_ = BoundaryLocation::TOP;
      evac.end_condition_.direction_ = EndPressureDirection::FALLING;
      evac.end_condition_.pressure_ = kTarget;
    }

    // The step lengths of one completed cycle (KPIHistory keeps every cycle).
    std::vector<double> Durations(const std::vector<StepEndPressure>& records) {
      std::vector<double> d;
      for (const auto& r : records) d.push_back(r.duration);
      return d;
    }

    double RelativeChange(const std::vector<double>& now, const std::vector<double>& before) {
      double change = 0.0;
      for (size_t s = 0; s < now.size() && s < before.size(); ++s)
        if (before[s] > 0.0) change = std::max(change, std::abs(now[s] - before[s]) / before[s]);
      return change;
    }
  }  // namespace

  // The CSS check reads the step durations from the log: its duration change
  // equals the relative change of the recorded step lengths, it is part of
  // the state change, and the run stops only once the durations have settled
  // to the state tolerance.
  TEST(CSSStepDurations, DurationChangeIsPartOfTheStateTest) {
    Simulation sim = Simulation::FromFile(kDeck);
    UserData& data = sim.Data();
    ASSERT_EQ(data.settings.css.method_, CSSMethod::MASS_BALANCE_COMPONENT);  // GUARD
    data.settings.acc_css.method_ = AccelerationMethod::NONE;
    EndEvacuationOnPressure(data);
    data.settings.max_cycles_to_keep_ = 400;  // every cycle stays in the log
    data.cycle.number_of_cycles_ = 400;
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;

    CoupledSolver solver{data};
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    ASSERT_TRUE(solver.ReachedCSS());
    const int stop = solver.GetCSSCycleIndex();
    const auto& history = solver.GetCSSHistory();
    const double tol = data.settings.css.state_tolerance_.Get();

    bool durations_moved = false;
    for (int c = 1; c <= stop; ++c) {
      const CSSResult& r = history.Cycle(c);
      const double expected = RelativeChange(Durations(solver.GetKPIHistory().StepPressures(c)),
                                             Durations(solver.GetKPIHistory().StepPressures(c - 1)));
      ASSERT_TRUE(std::isfinite(r.duration_change)) << "cycle " << c;
      EXPECT_NEAR(r.duration_change, expected, 1e-9 + 1e-6 * expected) << "cycle " << c;
      EXPECT_GE(r.state_change, r.duration_change) << "cycle " << c;
      if (r.duration_change > tol) durations_moved = true;
    }
    EXPECT_TRUE(durations_moved) << "GUARD: the evacuation's length must move on the way to CSS";
    // At the stop, the last consecutive passing cycles have settled durations.
    for (int c = stop - history.Cycle(stop).required_cycles + 1; c <= stop; ++c)
      EXPECT_LE(history.Cycle(c).duration_change, tol) << "cycle " << c;
    const auto& last = solver.GetKPIHistory().StepPressures(stop);
    EXPECT_TRUE(last.back().triggered);
    std::printf("  stop at cycle %d, evacuation %.4f s\n", stop, last.back().duration);
  }

  // A deck without an end condition has no duration change (NaN), so its
  // CSS test is the one it had.
  TEST(CSSStepDurations, DeckWithoutEndConditionHasNoDurationChange) {
    Simulation sim = Simulation::FromFile(kDeck);
    UserData& data = sim.Data();
    data.cycle.number_of_cycles_ = 3;
    data.settings.max_cycles_to_keep_ = 3;
    std::string error;
    ASSERT_TRUE(data.PerformChecks(error)) << error;
    CoupledSolver solver{data};
    ASSERT_GE(solver.IntegrateCycle(data.cycle, false), 0);
    for (int c = 0; c < 3; ++c) {
      EXPECT_TRUE(std::isnan(solver.GetCSSHistory().Cycle(c).duration_change)) << "cycle " << c;
      EXPECT_LT(CyclicSteadyState::StepDurationChange(solver.GetLog(), c), 0.0) << "cycle " << c;
    }
  }

  // Aitken, Anderson and Newton-Krylov reach the CSS on the trigger deck, at
  // the plain run's evacuation length (the step length is a non-smooth
  // function of the state: a crossing time).
  TEST(CSSStepDurations, AccelerationMethodsReachTheCSS) {
    auto run = [](AccelerationMethod method, double& evac, int& stop) {
      Simulation sim = Simulation::FromFile(kDeck);
      sim.Data().settings.acc_css.method_ = method;
      EndEvacuationOnPressure(sim.Data());
      sim.Data().cycle.number_of_cycles_ = 400;
      const RunResult r = sim.Run();
      const char* name = AccelerationMethodList[static_cast<int>(method)];
      ASSERT_TRUE(r.Ok()) << name << ": " << r.message;
      ASSERT_TRUE(r.css_reached) << name << ": no CSS";
      stop = r.css_cycle;
      const auto records = sim.StepEndPressures(stop);
      ASSERT_FALSE(records.empty());
      EXPECT_TRUE(records.back().triggered) << name;
      evac = records.back().duration;
      std::printf("  %-22s stop %3d, evacuation %.4f s\n", name, stop, evac);
    };
    double plain_evac = 0.0;
    int plain_stop = -1;
    run(AccelerationMethod::NONE, plain_evac, plain_stop);
    ASSERT_GT(plain_evac, 0.0);
    for (AccelerationMethod method : {AccelerationMethod::AITKEN, AccelerationMethod::ANDERSON,
                                      AccelerationMethod::NEWTON_KRYLOV}) {
      double evac = 0.0;
      int stop = -1;
      run(method, evac, stop);
      // The same CSS: the evacuation length within a few state tolerances.
      EXPECT_NEAR(evac, plain_evac, 1e-3 * plain_evac) << AccelerationMethodList[static_cast<int>(method)];
    }
  }

}  // namespace adsim
