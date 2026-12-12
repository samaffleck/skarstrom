/*
 * Skarstrom - pressure and temperature swing adsorption simulator
 * Copyright (c) 2024-2026 Sam Affleck and contributors
 *
 * Licensed under the terms in the LICENSE file at the repository root.
 */
#pragma once

namespace adsim {

  class UserData;

  // What the equations of one run read and write while the integrator
  // evaluates them: every equation update function (adsorbent_equations.h)
  // and the Equations update passes take a RunContext&, and IDA's user data
  // pointer is the RunContext of the run (UpdateResiduals, BandedJacobianFn).
  //
  // A RunContext refers to the UserData of the run; it does not own it, and
  // the UserData must outlive it. At present it only forwards to that
  // UserData (Data()). Data that belongs to a run rather than to the deck can
  // become members of this class, and then the update functions read it from
  // here without a change to their signatures.
  //
  // A RunContext is bound to one UserData for its lifetime and is not
  // copyable, so that a pointer to it (IDA's user data) stays valid.
  class RunContext {
  public:
    explicit RunContext(UserData& data) noexcept : data_(&data) {}

    RunContext(const RunContext&) = delete;
    RunContext& operator=(const RunContext&) = delete;

    // The UserData of the run.
    UserData& Data() const noexcept { return *data_; }

  private:
    UserData* data_;
  };

} // end adsim namespace
