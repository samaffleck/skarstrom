### Added — a Newton method for cyclic steady state with the full cycle Jacobian (prototype)
- `CycleJacobian` (`adsim/solver/cycle_jacobian.h`, internal, C++ only) computes
  the Jacobian of the cycle map along one cycle, from the solver's own coloured
  matrices. It works across the step switches of a PSA cycle.
- `AccelerateCyclicSteadyState::newton_jacobian_ = NewtonJacobian::Assembled`
  makes the Newton-Krylov acceleration use it. Four slow VSA decks reach the same
  cyclic steady state 3 to 11 times faster than with Anderson. Decks that need
  few cycles gain nothing. It is off by default, is not in the deck file, and
  covers a single bed without connected streams or buffer tanks.
- `docs/cyclic-steady-state.md`, "Assembled cycle Jacobian and direct Newton":
  the method, the timings and the limits.
- `bench_css_sweep` takes the acceleration method as a variant (`acc=N`).
