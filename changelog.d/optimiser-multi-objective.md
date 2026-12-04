### Added — multi-objective optimisation and seed points
- `skarstrom.optimisation.pareto` returns the Pareto front of two or more
  objectives: the non-dominated set of the feasible evaluations, each point
  with its decision variables, objective KPIs and KPIs (`.front`,
  `.front_table()`), plus every evaluation (`.table()`). The search is
  ParEGO-style: each iteration scores the points with a random augmented
  Chebyshev weighting of the normalised objectives, and the engine's
  MaxLIPO / trust-region search proposes the next point. This finds a front
  in tens of runs, including its non-convex parts. Constraints are a
  feasibility rule. Warm starts, assignments, log-scale variables,
  cancellation and the progress callback work as in `optimise`.
  `rerun_cold=True` re-runs each front point cold.
- Seed points: `seeds=` in `optimise` and `pareto` gives points that run
  first (a published operating point, an earlier optimum); the search builds
  on them. Without seeds, `optimise` gives the same results as before.
- `skarstrom optimise --front`, `--seed-point VAR=VALUE[,...]`,
  `--random-seed` and `--rerun-cold`.
- C++: `OptimizeSimulationFront`, `SimulationParetoResult`,
  `SimulationOptimizerSettings::seed_points`, `random_seed` and
  `rerun_front_cold`, `OptimizationEvaluation::objectives` and `violation`,
  `GlobalOptimizer::SetInitialEvaluations`, and `ParetoSearch`,
  `NonDominated`, `Hypervolume2D` (`adsim/solver/pareto.h`).
