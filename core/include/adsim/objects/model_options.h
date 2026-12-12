/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

// AdSim includes
#include "adsim/equations/adsorbent_equations.h"  // DispersionClosure
#include "adsim/equations/manufactured_sources.h"
#include "adsim/equations/equation_of_state.h"  // CubicConstants

// STL includes
#include <functional>
#include <optional>


namespace adsim {

  struct JacobianEvaluationView;  // adsim/solver/jacobian.h

  // Options of one model that a deck does not hold: switches for
  // verification and tests. They belong to the UserData they are set on
  // (UserData::model_options_), are not serialised, and are not reachable from
  // a deck, Python or the web. Each run reads them from its own UserData, so
  // runs on other threads do not see them.
  struct ModelOptions {
    // The closure of the per-component dispersive flux (DispersionClosure,
    // adsorbent_equations.h). Read by the residuals.
    DispersionClosure dispersion_closure = DispersionClosure::kRamshaw;

    // false gives the reaction columns of the Jacobian IDA's increment, as
    // before they were treated specially (to reproduce the time-step
    // collapse). The integrator copies it into its BandedJacobian.
    bool reaction_increment = true;

    // Called with a read-only view of every successful Jacobian evaluation
    // (BandedJacobian::EvaluationView); empty: none. The integrator copies it
    // into its BandedJacobian.
    std::function<void(const JacobianEvaluationView&)> jacobian_observer;

    // Verification hook (method of manufactured solutions): source terms
    // added to the residuals, empty by default. See
    // adsim/equations/manufactured_sources.h.
    ManufacturedSources manufactured_sources;

    // Verification hook: the constants of a cubic EOS that every run of this
    // model takes in place of the deck's equation of state (a gas deck).
    // Omega_a = Omega_b = 0 gives the ideal gas through the real-gas code
    // path (the structural equivalence test). Empty: the deck's.
    std::optional<CubicConstants> cubic_constants;

    // TESTING ONLY. Setters for the fields above.
    void SetDispersionClosureForTesting(DispersionClosure closure) { dispersion_closure = closure; }
    // On: kRamshaw; off: kFick.
    void SetDispersionDriftCorrectionForTesting(bool on) {
      dispersion_closure = on ? DispersionClosure::kRamshaw : DispersionClosure::kFick;
    }
    void SetReactionIncrementForTesting(bool on) { reaction_increment = on; }
    void SetCubicConstantsForTesting(std::optional<CubicConstants> constants) { cubic_constants = constants; }
    void SetJacobianObserverForTesting(std::function<void(const JacobianEvaluationView&)> observer) {
      jacobian_observer = std::move(observer);
    }
  };

} // namespace adsim
