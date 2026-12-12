/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// AdSim includes
#include "adsim/solver/solver_profile.h"

// STL includes
#include <string>
#include <utility>

namespace adsim {

  class BandedJacobian;

  // The values that the integrator writes while it runs, and that are not part
  // of the deck: the integrator owns them (SolverData::State) for the run,
  // and the equations reach them through the RunContext (RunContext::State).
  // Nothing here is saved, and a run cannot change the deck through them.
  struct RunState {
    // Integrator time at the start of the running cycle step [s]. The boundary
    // values and the heating medium are functions of the time relative to it.
    double step_start_time = 0.0;

    // Integrator time of the residual being evaluated [s] (set by
    // UpdateResiduals; read by the manufactured sources and the heating
    // medium).
    double residual_time = 0.0;

    // Message of the first exception caught at the IDA residual boundary (see
    // UpdateResiduals) since the last TakeResidualError(); empty if none. The
    // solver appends it to its failure log.
    std::string residual_error;
    std::string TakeResidualError() { return std::exchange(residual_error, std::string{}); }

    // Wall-clock profile of the run. Collection is a run option
    // (RunOptions::profile; profile.enabled); off, every timer is a no-op.
    SolverProfile profile;

    // Jacobian builder of the live integrator, if a custom one is installed
    // (set by SolverData::Initialise, reset by SolverData::Free); nullptr
    // otherwise. The SolverData that owns this RunState owns the builder.
    BandedJacobian* jacobian = nullptr;
  };

} // end adsim namespace
