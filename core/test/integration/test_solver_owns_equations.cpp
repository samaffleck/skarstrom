/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */

// The run's equations belong to the solver (CoupledSolver::GetEquations,
// Simulation::RunEquations), not to the deck:
//  * UserData has no equations member (compile-level check).
//  * A run that re-seeds its state (CSS acceleration, whose throwaway
//    integrator evaluates the solver's equations) gives the same doubles when
//    it is repeated: by a second solver on a fresh deck, by a new solver on the
//    deck the first run used, and by the same solver a second time. Nothing
//    that a run leaves in the deck changes the next run.
//  * The final state of a Simulation run is the state of the run's equations.
// Fast tier: a 12-cell PSA cycle, 5 cycles.

#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "adsim/equations/equation.h"
#include "adsim/objects/user_data.h"
#include "adsim/simulation.h"
#include "adsim/solver/coupled_solver.h"
#include "../validation/psa_cycle_case.h"

namespace adsim {
namespace {

  template <class T>
  constexpr bool kHasStateMember = requires(T& t) { t.state; };
  static_assert(!kHasStateMember<UserData>, "the deck must not hold the run's equations");

  constexpr int kCycles = 5;

  void BuildCase(UserData& data) {
    validation::BuildPsaCycle(data, 12);
    data.settings.reltol = 1e-8;
    data.settings.max_step = 2.0;
    data.settings.css.method_ = CSSMethod::NONE;
    data.settings.acc_css.method_ = AccelerationMethod::AITKEN;
    data.cycle.number_of_cycles_ = kCycles;
  }

  std::vector<double> Packed(const Equations& eq, bool derivative) {
    const int n = eq.GetSystemSize();
    std::vector<double> y(static_cast<size_t>(n)), yp(static_cast<size_t>(n));
    eq.PackBanded(y.data(), yp.data());
    return derivative ? yp : y;
  }

  struct Outcome {
    int retval = -1;
    int applied = 0;                  // committed re-seeds
    std::vector<double> y, yp;        // the run's equations at its end
    std::vector<double> loading;      // N2 loading at the end of the last logged step
    std::vector<double> pressure;     // pressure log of the last logged step, flattened
  };

  Outcome Integrate(CoupledSolver& solver, UserData& data) {
    Outcome out;
    data.settings.acc_css.ResetRun();
    solver.SetLogLevel(LogLevel::MEDIUM);
    solver.SetMessageCallback([&](LogLevel, const std::string& msg) {
      if (msg.find("CSS acceleration applied") != std::string::npos) ++out.applied;
    });
    std::string error;
    EXPECT_TRUE(data.PerformChecks(error)) << error;
    out.retval = solver.IntegrateCycle(data.cycle, false);
    out.y = Packed(solver.GetEquations(), false);
    out.yp = Packed(solver.GetEquations(), true);
    const auto& log = solver.GetLog();
    const int cycle = *log.sys_data.cycle_index_set_.rbegin();
    const int step = *log.sys_data.step_index_set_.rbegin();
    const auto q = log.GetComponentVariable(cycle, step, ComponentVariableType::ADSORBED_CONCENTRATION, "Nitrogen");
    if (!q.values.empty()) out.loading = q.values.back();
    for (const auto& row : log.GetVariable(cycle, step, VariableType::PRESSURE).values)
      out.pressure.insert(out.pressure.end(), row.begin(), row.end());
    return out;
  }

  void ExpectSame(const Outcome& a, const Outcome& b, const char* what) {
    EXPECT_EQ(a.retval, b.retval) << what;
    EXPECT_EQ(a.applied, b.applied) << what;
    EXPECT_EQ(a.y, b.y) << what;
    EXPECT_EQ(a.yp, b.yp) << what;
    EXPECT_EQ(a.loading, b.loading) << what;
    EXPECT_EQ(a.pressure, b.pressure) << what;
  }

  TEST(SolverOwnsEquations, ReseededRunsRepeatExactly) {
    UserData first_deck;
    BuildCase(first_deck);
    CoupledSolver first{first_deck};
    const Outcome reference = Integrate(first, first_deck);
    ASSERT_GE(reference.retval, 0);
    // GUARD: the case re-seeds, so the throwaway integrator ran.
    ASSERT_GE(reference.applied, 1) << "no CSS re-seed: the case no longer tests the throwaway integrator";
    ASSERT_FALSE(reference.y.empty());
    ASSERT_FALSE(reference.loading.empty());

    // A second solver on a fresh deck.
    UserData fresh_deck;
    BuildCase(fresh_deck);
    CoupledSolver fresh{fresh_deck};
    ExpectSame(reference, Integrate(fresh, fresh_deck), "fresh deck");

    // A new solver on the deck the first run used: the deck carries no
    // equation state from that run.
    CoupledSolver reused_deck{first_deck};
    ExpectSame(reference, Integrate(reused_deck, first_deck), "deck after a run");

    // The same solver again (its equations are rebuilt at the start of the run).
    ExpectSame(reference, Integrate(first, first_deck), "same solver");
  }

  TEST(SolverOwnsEquations, FinalStateIsTheRunsEquations) {
    UserData data;
    BuildCase(data);
    data.cycle.number_of_cycles_ = 2;
    Simulation sim;
    sim.SetData(std::move(data));
    EXPECT_EQ(sim.RunEquations(), nullptr);
    RunOptions options;
    options.on_message = [](LogLevel, const std::string&) {};
    const RunResult result = sim.Run(options);
    ASSERT_TRUE(result.Ok()) << result.message;
    ASSERT_NE(sim.RunEquations(), nullptr);
    ASSERT_TRUE(sim.HasFinalState());
    EXPECT_EQ(sim.FinalState().y, Packed(*sim.RunEquations(), false));
    EXPECT_EQ(sim.FinalState().yp, Packed(*sim.RunEquations(), true));
    EXPECT_EQ(sim.RunModel().NumberOfCells(), static_cast<int>(sim.RunEquations()->pressure.var.size()));
  }

}  // namespace
}  // namespace adsim
