### Added — lifetime objectives in the optimiser
- The lifetime KPIs (`cost_per_kg_life`, `cost_per_kg_life_undiscounted`,
  `net_removed_kg_life`, `net_removal_efficiency_life`, `ncrc_life`,
  `ncrc_life_undiscounted`) are accepted as objectives and constraints of
  `skarstrom.optimisation.optimise` and `pareto`, `skarstrom optimise` and
  `OptimizeSimulation` / `OptimizeSimulationFront`. Each candidate is then a
  lifetime run, cold at its start; per-cycle terms of the same problem read
  the first epoch (the fresh sorbent); there is no cold re-run of the optimum.
  Without a lifetime term the optimiser is unchanged.
- The optimum's `LifetimeResult` is kept: `result.lifetime` in Python
  (`front[i]["lifetime"]` for a front point), `SimulationOptimizationResult::lifetime`
  and `OptimizationEvaluation::lifetime` in C++.
- `lifetime=` options of `optimise` and `pareto` (replacement rule,
  integrator, `max_activity_change`, ...), `SimulationOptimizerSettings::lifetime`,
  and `skarstrom optimise --replacement`.
- `cost.adsorbent_replacement_years` (interval rule) and
  `lifetime.capacity_threshold` (threshold rule) can be decision variables of
  a lifetime problem; a variable that does not match the replacement rule is
  an error.
- `IsLifetimeOptimization` and `LifetimeKPIKey` (`adsim/solver/optimisation.h`),
  and `skarstrom.optimisation.LIFETIME_KPIS`. The optimiser's Python KPI list
  also accepts `net_removal_efficiency`, `net_removal_rate` and `ncrc`.
