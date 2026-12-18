/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// AdSim includes
#include "adsim/solver/state.h"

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
  // integrator owns and UserData::Initialise builds) and to the State of the
  // run (State(): the values the run writes that are not part of the deck,
  // solver/state.h). It owns none of them, and all must outlive it. The State
  // is the one the equations are bound to (Equations::Run): the integrator's
  // (SolverData::State), which the three-argument constructor binds, or else
  // the equations' own.
  //
  // A RunContext is bound to one UserData, one Equations and one State for
  // its lifetime and is not copyable, so that a pointer to it (IDA's user
  // data) stays valid.
  class RunContext {
  public:
    // A context on the State the equations are bound to (outside an
    // integrator: the consistent initial conditions, tests).
    RunContext(UserData& data, Equations& equations);
    // A context on the State of an integrator, which must outlive it. Binds
    // the equations to it (Equations::BindState).
    RunContext(UserData& data, Equations& equations, adsim::State& state);

    RunContext(const RunContext&) = delete;
    RunContext& operator=(const RunContext&) = delete;

    // The UserData of the run.
    UserData& Data() const noexcept { return *data_; }
    // The equations of the run.
    Equations& Eq() const noexcept { return *equations_; }
    // The State of the run.
    adsim::State& State() const noexcept { return *state_; }

  private:
    UserData* data_;
    Equations* equations_;
    adsim::State* state_;
  };

} // end adsim namespace
