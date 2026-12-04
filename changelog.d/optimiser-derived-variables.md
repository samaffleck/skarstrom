### Added — derived and log-scale decision variables in the optimiser
- `skarstrom.optimisation.optimise` takes call-level variables: a key of
  `variables` that is a bare name (`"feed_per_cycle"`) is not in the deck,
  and the new `assign=` (path -> expression) writes the dependent values
  from it for every candidate, e.g.
  `assign={"variable[t_feed]": "feed_per_cycle / feed_velocity"}`. The
  bounds are on the derived variable; `result.x`, the new
  `result.assigned` and `result.table()` report both. The deck is not
  changed. An assignment to a global variable sets its formula.
- Log-scale variables: `(lower, upper, "log")` or
  `opt.bounds(lower, upper, scale="log")` search log10 of the value (the
  warm-start distances too).
- `skarstrom optimise` runs the optimiser from the command line (`--var`,
  `--assign`, `--maximise`/`--minimise`, `--at-least`/`--at-most`,
  `--json`, `--save`, `--out`).
- C++: `OptimizationVariable::log_scale`,
  `SimulationOptimizerSettings::assign`, `OptimizationEvaluation::assigned`
  and `IsCallLevelVariable` (`adsim/solver/optimisation.h`).
- Docs: the feed-per-cycle recipe (in the deck with `variable[<name>]`
  paths, or at the call) in Parametric Studies and the VSA case study.
  Existing optimisations give the same results.
