/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// AdSim includes
#include "adsim/solver/run_state.h"

namespace adsim {

  class UserData;
  class Equations;

  // What the equations of one run read and write while the integrator
  // evaluates them: every equation update function (adsorbent_equations.h)
  // and the Equations update passes take a RunContext&, and IDA's user data
  // pointer is the RunContext of the run (UpdateResiduals, BandedJacobianFn).
  //
  // A RunContext refers to the UserData of the run (Data()), to the
  // equations of the run (Eq(): the solver's view of the column, which the
  // integrator owns and UserData::Initialise builds) and to the RunState of
  // the run (State(): the values the integrator writes that are not part of
  // the deck). It owns neither the UserData nor the equations, and both must
  // outlive it. The RunState is the one of the integrator (SolverData::State)
  // when the context is given one, else the context's own.
  //
  // A RunContext is bound to one UserData, one Equations and one RunState for
  // its lifetime and is not copyable, so that a pointer to it (IDA's user
  // data) stays valid.
  class RunContext {
  public:
    // A context with its own RunState (outside an integrator: the consistent
    // initial conditions, tests).
    RunContext(UserData& data, Equations& equations) noexcept
      : data_(&data), equations_(&equations), state_(&own_state_) {}
    // A context on the RunState of an integrator, which must outlive it.
    RunContext(UserData& data, Equations& equations, RunState& state) noexcept
      : data_(&data), equations_(&equations), state_(&state) {}

    RunContext(const RunContext&) = delete;
    RunContext& operator=(const RunContext&) = delete;

    // The UserData of the run.
    UserData& Data() const noexcept { return *data_; }
    // The equations of the run.
    Equations& Eq() const noexcept { return *equations_; }
    // The RunState of the run.
    RunState& State() const noexcept { return *state_; }

  private:
    UserData* data_;
    Equations* equations_;
    RunState own_state_;
    RunState* state_;
  };

} // end adsim namespace
