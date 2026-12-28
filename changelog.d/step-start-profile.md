### Added — why the start of a cycle step costs so many integrator steps
- `bench_step_start` (`core/bench/`): records every attempted IDA step after a
  cycle-step switch (size, order, limiting unknown and cell, failures) and
  compares restart and step-growth variants at cyclic steady state against a
  tight-tolerance reference. The library carries no instrumentation.
- `IDASettings::step_growth_threshold_` (C++ only, off by default, not stored in
  a deck): the ratio from which IDA grows its step, in place of SUNDIALS' 2. A
  threshold of 1.2 takes 21-34 % fewer steps per cycle on five example decks.
- `docs/numerics.md`, "The start of a cycle step": the diagnosis, the measured
  remedies and a recommendation. No default changes.
