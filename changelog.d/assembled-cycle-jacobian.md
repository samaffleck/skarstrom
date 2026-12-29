### Added — a Newton method for cyclic steady state with the full cycle Jacobian
- `settings.acceleration_method = "newton"` (value 4, in the deck file, the CLI
  and Python) solves for the cyclic steady state with the whole Jacobian of the
  cycle. Four slow VSA decks without connected streams reach the same cyclic
  steady state 3 to 11 times faster than with Anderson. Decks with connected
  streams, and decks that need few cycles, gain little (0.5 to 2 times). The default stays `none`.
- `CycleJacobian` (`adsim/solver/cycle_jacobian.h`, internal, C++ only) computes
  that Jacobian along one cycle, from the solver's own coloured matrices. It
  works across the step switches of a PSA cycle, and through connected streams
  and buffer tanks. A deck with a step that ends on a pressure uses finite
  differences instead.
- `docs/cyclic-steady-state.md`, "Newton with the whole cycle Jacobian": the
  method, the timings and the limits.
- `bench_css_sweep` takes the acceleration method as a variant (`acc=N`).
