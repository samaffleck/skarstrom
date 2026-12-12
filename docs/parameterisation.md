# Parametric Studies and Parameterisation

<!-- doc-setup
import os
import skarstrom
base = skarstrom.examples.Perez2019_A.load()
os.symlink(os.environ["SKARSTROM_DOC_REPO"] + "/core", "core")   # the page reads the repository's measured data
-->

Every settable deck value is a parameter with a stable path ([Python and the Command Line](python.md#parameter-paths)), so studies are ordinary Python loops around `sim.set(...)` and `sim.run()`. This page shows the three common patterns: a **parametric study** (sweep one input and watch a KPI), an **optimisation** (search inputs for the best KPI), and a **parameterisation** (fit deck parameters to measured data with `skarstrom.calibrate`). If you only need isotherm parameters from equilibrium uptake data, use [Isotherm Fitting](isotherm-fitting.md) instead: it fits the isotherm directly, with no column simulation, and is far faster.

Each trial is a full cycle simulation. Start from a copy of the deck (`sim.copy()`) so every trial begins from the same inputs, and keep the number of trials small.

## Choosing parameters

```python
import skarstrom

base = skarstrom.examples.Perez2019_A.load()
for p in base.parameters(tunable_only=True, search="time"):
    print(p.path, p.alias, p.value, p.unit, p.bounds)
```

`tunable_only=True` keeps the numeric model values that can be varied, each with suggested search bounds (`p.bounds`, by default ±50 % of the current value). Parameters are in SI base units (give another unit as a string, `"2 min"`, or with `unit=`; see [Units](python.md#units)). A parameter written as a formula is not tunable, because setting a number would replace the formula; vary the [global variable](global-variables.md) it refers to instead (`variable[<name>]`).

## Parametric study

Sweep the feed-step time of a CO₂ VSA cycle and record purity and recovery at cyclic steady state:

```python
import numpy as np

rows = []
for t_feed in np.linspace(30, 90, 5):
    sim = base.copy()
    sim.steps["Feed"].time = t_feed            # seconds
    r = sim.run()
    k = next(k for k in sim.kpis(cycle=-1) if k.component == "CarbonDioxide")
    rows.append((t_feed, k.purity, k.recovery, r.css_cycle))
```

`examples/notebooks/parametric_study.ipynb` is the executed version, with plots, and [Sensitivity Analysis and Error Bars](sensitivity.md) covers screening uncertain inputs and putting error bars on the KPIs. Independent trials parallelise well: run them in a `concurrent.futures.ProcessPoolExecutor`, one `Simulation` per process.

## Optimisation

Maximise CO₂ recovery subject to a purity floor, varying two inputs, with SciPy (any optimiser that takes a Python objective works):

<!-- long: 30 cycle simulations to optimum -->
```python
from scipy.optimize import minimize

def objective(x):
    sim = base.copy()
    sim.update({"step[Feed].time": x[0], "step[Evacuation].time": x[1]})
    if not sim.run().ok:
        return 1e3                              # a failed trial scores worst
    k = next(k for k in sim.kpis(cycle=-1) if k.component == "CarbonDioxide")
    penalty = 100.0 * max(0.0, 0.95 - k.purity)  # purity >= 95 %
    return -k.recovery + penalty

res = minimize(objective, x0=[60.0, 120.0], method="Nelder-Mead", options={"maxfev": 30})
```

The engine's own optimiser, `skarstrom.optimisation.optimise`, does the same search without the loop: it runs dlib's MaxLIPO with a trust region over registry paths, warm-starts each candidate from the cyclic steady state of the nearest earlier one, and re-runs the optimum cold. See [Python: Optimisation](python.md#optimisation) for its options. `skarstrom optimise` is the same search from the command line.

### Derived decision variables

!!! note "New in 0.20"
    Call-level variables and `assign=` in `skarstrom.optimisation.optimise`, log-scale variables (`(lower, upper, "log")` or `opt.bounds(..., scale="log")`), `result.assigned`, and the `skarstrom optimise` command.

Sometimes the quantity that sets the answer is not a deck value but a combination of them. In a PSA cycle, the feed that enters the bed in one cycle is the feed velocity times the adsorption time, and it is often the dominant variable. A search over the velocity and the time as two separate variables then spends its evaluations along a ridge on which only their product matters. A search over the product and one of the two is better conditioned.

There are two ways to search a derived quantity.

**In the deck.** Write the dependent value as an expression of [global variables](global-variables.md), then optimise over the variables by their paths `variable[<name>]`. The case-study deck `Perez2019_CaseStudy_Base` already sets the feed time from `variable[t_feed]` and the feed velocity from `variable[feed_velocity]`. Add a variable for the feed per cycle and write `t_feed` as a formula of it:

<!-- long: 20 cycle simulations to cyclic steady state -->
```python
from skarstrom import optimisation as opt

sim = skarstrom.examples.Perez2019_CaseStudy_Base.load()
sim.add_variable("feed_per_cycle", 0.08487 * 99, category="length")   # m of feed per cycle (v x t)
sim.add_variable("t_feed", category="time", formula="feed_per_cycle / feed_velocity")
result = opt.optimise(
    sim,
    {"variable[feed_per_cycle]": (4, 12), "variable[feed_velocity]": (0.04, 0.12)},
    objectives=[opt.maximise("CarbonDioxide", "recovery")],
    constraints=[opt.at_least("CarbonDioxide", "purity", 0.9, penalty=10)],
    evaluations=20,
)
```

A variable written as a formula (`t_feed` above) is not a decision variable; the variables it uses are.

**At the call.** Leave the deck as it is. A key of `variables` that is a bare name (`"feed_per_cycle"`, letters, digits and `_`) is a *call-level variable*: it is not in the deck. `assign` maps a registry path to an expression, and each candidate's copy of the deck gets that value written from the candidate's values. The expressions can use the call-level variables and the deck's global variables:

<!-- long: 20 cycle simulations to cyclic steady state -->
```python
sim = skarstrom.examples.Perez2019_CaseStudy_Base.load()
result = opt.optimise(
    sim,
    {"feed_per_cycle": (4, 12), "variable[feed_velocity]": (0.04, 0.12)},
    assign={"variable[t_feed]": "feed_per_cycle / feed_velocity"},
    objectives=[opt.maximise("CarbonDioxide", "recovery")],
    constraints=[opt.at_least("CarbonDioxide", "purity", 0.9, penalty=10)],
    evaluations=20,
)
result.x          # {"feed_per_cycle": ..., "variable[feed_velocity]": ...}: the bounds are on these
result.assigned   # {"variable[t_feed]": ...}: the value written at the optimum
result.table()    # one column per decision variable and per assigned path
result.apply(sim) # writes the registry variables and the assigned values (as numbers)
```

The bounds are on the derived variable, and `result.x` and the table report it. `sim` does not change: each candidate adds the call-level variables to its own copy. An assignment can write any numeric parameter (a step time, a flow, a pressure, a global variable, which then holds the expression as its formula), but not a decision variable. A call-level name must not be the name of a global variable of the deck (use `variable[<name>]` for those), and at least one assignment must use it, so a misspelt path is an error and not a silent extra variable. `optimise` checks every assignment at the middle of the box before the first run.

**Log scale.** A quantity that spans orders of magnitude (a valve coefficient, a pump power, a rate constant) is searched better in its logarithm. Give `(lower, upper, "log")` or `opt.bounds(lower, upper, scale="log")`; both bounds must be positive. The search and the warm-start distances then use log10 of the value; `result.x` and the table stay in the value's units.

The same search from the command line, with the bounds after the path or name and `:log` for a log-scale variable:

<!-- no-run: 35 cycle simulations to cyclic steady state -->
```bash
skarstrom optimise Perez2019_CaseStudy_Base \
    --var feed_per_cycle:4:12 --var "variable[feed_velocity]:0.04:0.12" \
    --var "variable[vacuum_pump_power]:1:30:log" \
    --assign "variable[t_feed]=feed_per_cycle / feed_velocity" \
    --maximise CarbonDioxide.recovery --at-least CarbonDioxide.purity=0.9:10 \
    --evaluations 20 --save optimum.json --out optimum_deck.json
```

`--maximise` and `--minimise` take `COMPONENT.KPI[:WEIGHT]`, `--at-least` and `--at-most` take `COMPONENT.KPI=TARGET[:PENALTY]`, and `--json` prints the result and every evaluation. A `--var` without bounds uses the registry's suggested bounds.

### Multi-objective optimisation

!!! note "New in 0.20"
    `skarstrom.optimisation.pareto`, seed points (`seeds=` in `optimise` and `pareto`), and `skarstrom optimise --front`, `--seed-point`.

Purity and recovery pull against each other, so a design study usually wants the whole trade-off (the Pareto front) rather than one optimum. `opt.pareto` returns it directly, with the same variables, warm starts and assignments as `opt.optimise`:

<!-- long: 30 cycle simulations to cyclic steady state -->
```python
from skarstrom import optimisation as opt

front = opt.pareto(
    base,
    {"step[Feed].time": (60, 150), "step[Evacuation].time": (100, 200)},
    objectives=[opt.maximise("CarbonDioxide", "purity"), opt.maximise("CarbonDioxide", "recovery")],
    constraints=[opt.at_least("CarbonDioxide", "recovery", 0.5)],   # a feasibility rule
    seeds=[{"step[Feed].time": 99, "step[Evacuation].time": 132}],    # e.g. the published point
    evaluations=30,
)
front.front          # [{index, x, assigned, objectives, kpis, cold}, ...], by the first objective
front.front_table()  # the same as a DataFrame
front.table()        # every evaluation, with on_front and violation
design = base.copy()
front.apply(design, 0)   # set one front point in a deck
```

Each run to cyclic steady state is expensive, so the search is built for tens of evaluations, not the thousands an evolutionary method needs. It is ParEGO (Knowles, 2006) on the engine's own search:

1. The seed points run first, then a Latin hypercube of `init_samples` points.
2. Each iteration draws random weights for the objectives. It normalises each objective by the range found so far and scores every point by the augmented Chebyshev function max<sub>k</sub> w<sub>k</sub> f<sub>k</sub> + 0.05 Σ w<sub>k</sub> f<sub>k</sub>. This function reaches the non-convex parts of a front, which a weighted sum of the objectives cannot reach.
3. The MaxLIPO / trust-region search of `opt.optimise` takes every point with its score and proposes the next point.

An objective's `weight` is not used. A constraint is a feasibility rule, not a penalty: a candidate that violates it scores worse than every feasible one and is never on the front. A failed run scores worst of all. `rerun_cold=True` re-runs each front point from the deck's initial conditions (one run per point) and reports those values. `random_seed` fixes the weights and the start design. The front is the non-dominated set of the feasible evaluations, so it is only as dense as the budget allows. The engine tests check it on functions with known fronts (`core/test/unit/test_pareto.cpp`).

**Seed points.** `seeds=` in `opt.optimise` and `opt.pareto` gives points to evaluate first: a published operating point or an earlier optimum. Each point is a mapping `{variable: value}` or a sequence in the order of `variables`. The search builds on these points, and they count towards `evaluations`. From the command line, use `--seed-point "VAR=VALUE,VAR=VALUE"`; with `--front`, `skarstrom optimise` returns the front (`--out FILE` then writes `FILE_<n>.json` for each front point).

### Parallel batches

!!! note "New in 0.21"
    `workers=` in `opt.optimise` and `opt.pareto`; `parallel_batches` and `threads` in `SimulationOptimizerSettings` and in the problem's `options`.

Some candidates of a search do not depend on each other's results: the seed points; MaxLIPO's start (the middle of the box, then random points, until the search holds max(3, number of variables) evaluations); the seed points and the Latin hypercube of `opt.pareto`; and the cold re-runs of its front. `workers=k` runs each such group as one batch on `k` threads of this process. The other candidates still run one at a time, because each one depends on the results before it. Lifetime candidates are not batched.

<!-- long: 30 cycle simulations to cyclic steady state -->
```python
front = opt.pareto(
    base,
    {"step[Feed].time": (60, 150), "step[Evacuation].time": (100, 200)},
    objectives=[opt.maximise("CarbonDioxide", "purity"), opt.maximise("CarbonDioxide", "recovery")],
    evaluations=30, init_samples=8, rerun_cold=True,
    workers=4,   # the 8 start points, then the front's cold re-runs, 4 at a time
)
```

Every candidate of a batch warm-starts from the cache as it was when the batch began. The batch's final states are added to the cache after the batch, in evaluation order. Thus any `workers >= 1` gives the same candidates and results, bit for bit. The default (`workers=None`) evaluates one candidate at a time, and each candidate warm-starts from every earlier candidate, as before. With `warm_start=True` the batched results can differ from the default results at the level of the CSS tolerance; with `warm_start=False` they are the same. The speed-up is at most the size of a batch, so batches help most with a large `init_samples` or a long front. In C++, set `SimulationOptimizerSettings::parallel_batches = true` and `threads`; in the problem JSON, the options `parallel_batches` and `threads`. A WebAssembly build without threads runs a batch on the calling thread, with the same results.

### Lifetime objectives

!!! note "New in 0.20"
    Lifetime KPIs as objectives and constraints of `opt.optimise` and `opt.pareto` (and of `OptimizeSimulation` in C++), the `lifetime=` options, `result.lifetime`, the replacement interval and threshold as decision variables, and `skarstrom optimise --replacement`.

A sorbent that ages changes the best cycle. A hotter regeneration or a hotter first air contact can make each cycle cheaper and still cost more over the plant life, because the sorbent loses capacity faster. To optimise for the life, give a lifetime KPI ([Lifetime runs](degradation.md#lifetime-runs)) as an objective or a constraint, by its key or as `life:<key>` (`opt.LIFETIME_KPIS`, and the metrics of kind `lifetime` in the problem manifest):

| Key | Unit | Better | What it is |
|---|---|---|---|
| `cost_per_kg_life` | 1/kg | lower | Discounted levelised cost over the plant life. |
| `cost_per_kg_life_undiscounted` | 1/kg | lower | Total cost over total product. |
| `net_removed_kg_life` | kg | higher | CO2 captured less the emissions it causes (CO2 only). |
| `net_removal_efficiency_life` | - | higher | Net removal over CO2 captured (CO2 only). |
| `ncrc_life` | 1/kg | lower | Discounted cost over discounted net removal (CO2 only). |
| `ncrc_life_undiscounted` | 1/kg | lower | Total cost over total net removal (CO2 only). |
| `productivity_life` | kg/(kg s) | higher | Product per kg of adsorbent per second of operation. *New in 0.21.* |
| `energy_per_kg_life` | J/kg | lower | Compressor and vacuum-pump work per kg of product. *New in 0.21.* |
| `thermal_per_kg_life` | J/kg | lower | Heat supplied per kg of product. *New in 0.21.* |
| `product_kg` | kg | higher | Product of one column over the plant life. *New in 0.21.* |
| `sorbent_used_kg` | kg | lower | First fill plus the replacements of one column; the same for every component. *New in 0.21.* |

The money unit is the deck's currency. The other values of `LifetimeResult.kpis` are not optimiser KPIs: `replacements` is a count (`sorbent_used_kg` gives the same information in kg), `operating_years` is the horizon (an input), `cycles` is the horizon over the cycle time, and `mean_capacity_at_replacement` is set by the replacement rule and has no better direction.

<!-- long: eight lifetime runs of the DAC TVSA deck (tens of CSS solves each) -->
```python
import skarstrom
from skarstrom import optimisation as opt

sim = skarstrom.examples.Illustrative_DAC_TVSA_Degradation.load()
sim["cost.plant_life_years"] = 2.5
result = opt.optimise(
    sim,
    {"variable[T_cool_end]": (313.15, 363.15), "cost.adsorbent_replacement_years": (0.5, 2.5)},   # K, years
    objectives=[opt.minimise("CarbonDioxide", "cost_per_kg_life")],
    constraints=[opt.at_least("CarbonDioxide", "purity", 0.9, penalty=10)],   # read at the first epoch
    lifetime={"replacement": "interval", "max_activity_change": 0.05},
    evaluations=8,
)
result.x                      # the optimum
result.lifetime               # its LifetimeResult: .kpis, .yearly, .activity(), .epoch_table
result.lifetime.yearly[["product_kg", "cost_per_kg_cumulative"]]
```

How a lifetime problem is evaluated:

- **Each candidate is a lifetime run** (`Simulation.run_lifetime` on the candidate's deck). The run starts cold, and the lifetime driver warm-starts its own CSS solves from one epoch to the next. There is no warm-start cache across candidates and no cold re-run of the optimum: the search's value is the reported value (`result.cost == result.search_cost`).
- **Per-cycle terms read the first epoch.** A per-cycle KPI in the same problem (purity, recovery, energy) is the value at the first epoch's CSS, that is, for the fresh sorbent. Step-end pressure terms are not available with a lifetime term.
- **The optimum's run is kept.** `result.lifetime` is the optimum's `LifetimeResult` (and `evaluations[best_index]["lifetime"]`); the other evaluations release theirs. With `opt.pareto`, every front point keeps its run (`front[i]["lifetime"]`). The `progress` callback sees each evaluation with its run.
- **Undefined KPIs** score as any undefined KPI: the candidate costs 10¹⁰ (with `pareto`, it is never on the front). For example, `ncrc_life` is undefined when an emission factor the process uses is not set, and the NCRC is undefined when the net removal is not positive.
- **Options.** `lifetime=` takes the run options of `run_lifetime` (`replacement`, `integrator`, `fixed_cycles`, `reuse_lives`, `max_epochs`) and the deck settings `max_activity_change`, `capacity_threshold` and `max_epoch_years` (written as `lifetime.<name>` for each candidate). The deck's `Lifetime` block applies to what you do not give. `cycles=` limits each CSS solve of the run, and `require_css=True` rejects a candidate when a solve of its run stops before the CSS.
- **Replacement variables.** `cost.adsorbent_replacement_years` (the interval rule) and `lifetime.capacity_threshold` (the threshold rule, bounds in (0, 1)) can be decision variables in a lifetime problem. A variable that does not match the rule of the runs is an error that names the rule; neither is a decision variable without a lifetime term.
- **Without a lifetime term nothing changes.** Seeds, call-level variables, assignments, log-scale variables and `opt.pareto` work the same with lifetime terms.

**Cost.** A lifetime run is tens of CSS solves (the [Lifetime runs](degradation.md#lifetime-runs) integrator takes an epoch per `max_activity_change` of activity, two solves per epoch with Heun, and copies later lives with the interval rule), so each evaluation costs tens of ordinary runs. Keep `evaluations` small, start with a coarse `max_activity_change` (0.05 to 0.1) and a short horizon, and use Ctrl-C (or a `progress` callback that raises) to stop. Candidates run one at a time.

From the command line, a lifetime KPI is an ordinary `COMPONENT.KPI`, and `--replacement` overrides the rule of the runs:

<!-- long: lifetime runs of the DAC TVSA deck -->
```bash
skarstrom optimise Illustrative_DAC_TVSA_Degradation --set cost.plant_life_years=2.5 \
    --var "variable[T_cool_end]:313.15:363.15" --minimise CarbonDioxide.cost_per_kg_life \
    --replacement interval --setting lifetime.max_activity_change=0.05 --evaluations 8 --json -q
```

In C++, `OptimizeSimulation` and `OptimizeSimulationFront` switch to lifetime runs when `IsLifetimeOptimization(cost)` is true; `SimulationOptimizerSettings::lifetime` holds the run options, and `SimulationOptimizationResult::lifetime` (and `OptimizationEvaluation::lifetime`) the kept `LifetimeResult`.

### Operating limits and the optimisation problem

!!! note "New in 0.21"
    `opt.limit` and `limits=` of `opt.optimise` and `opt.pareto`, `skarstrom optimise --limit` and `--problem`,
    `opt.optimise_problem` and `opt.problem_manifest`, the `feasible`, `limits` and `run_health` entries of
    an evaluation, `OptimisationRun` and `ParseOptimisationProblem` in C++
    (`adsim/solver/optimisation_driver.h`), the reaction KPIs (`conversion`, `selectivity`,
    `reaction_yield`, `space_time_yield`, `peak_temperature`) as objectives and constraints, and
    `max_pressure_drop_per_metre` in `sim.operating_limits()`.

A cycle that meets its purity and recovery can still be one you cannot run: the bed lifts, the vacuum pump cannot reach the pressure, or the run did not settle. `limits=` holds every candidate to such operating limits, as penalties on the cost like a constraint:

| Limit | Measure (last logged cycle) | Bound | Violation |
|---|---|---|---|
| `fluidisation` | The largest approach to fluidisation over the steps ([Operating-limit warnings](wall-design.md#operating-limit-warnings)) | ≤ target | as it is |
| `min_pressure` | The lowest bed pressure over the steps [Pa] | ≥ target | relative to the target |
| `pressure_drop` | The largest bed pressure drop per metre over the logged times of the steps, \(\lvert P(z_\text{last}) - P(z_\text{first})\rvert / (z_\text{last} - z_\text{first})\) between the end cells of the column [Pa/m] | ≤ target | relative to the target |
| `healthy_css` | 1 when the [run-health checks](run-health.md) passed and the run reached its cyclic steady state, else 0 | ≥ 1 | as it is |

The pressure limits count the violation as a fraction of the target, so the penalty does not depend on the unit: a run 2 kPa under a 10 kPa floor violates it by 0.2. A limit whose measure is undefined (a failed run) makes the candidate cost 10¹⁰, as an undefined KPI does. With `opt.pareto`, the limits join the feasibility rule.

<!-- long: three runs of the VSA deck -->
```python
import skarstrom
from skarstrom import optimisation as opt
from skarstrom import ureg as u

result = opt.optimise(
    skarstrom.examples.Perez2019_A.load(),
    {"step[Feed].time": (60, 150)},
    objectives=[opt.maximise("CarbonDioxide", "recovery")],
    constraints=[opt.at_least("CarbonDioxide", "purity", 0.9, penalty=10)],
    limits=[opt.limit("fluidisation", 1.0, penalty=10),
            opt.limit("min_pressure", 10 * u.kPa, penalty=10),
            opt.limit("pressure_drop", 10e3, penalty=10),     # Pa/m
            opt.limit("healthy_css", penalty=5)],
    evaluations=3, cycles=3,
)
best = result.evaluations[result.best_index]
best["feasible"], best["limits"], best["run_health"]
```

Every evaluation reports its measures (`limits`: `fluidisation`, `min_pressure`, `pressure_drop`, `healthy`, `css`), the codes of its run-health warnings (`run_health`) and `feasible` (the run was accepted and every constraint and limit holds), whether or not the problem has limits. The KPIs of every tracked component are reported, not only those of the terms. With lifetime objectives, the measures, the run health and the CSS verdict are those of the lifetime run's first CSS solve (the fresh sorbent), as its per-cycle KPIs are the first epoch's; no extra run is made (`LifetimeResult.first_solve_limits` in C++).

**The problem as JSON.** The same problem can be given as one JSON object, which every front end runs through the same engine driver, so a problem set up in the web workspace gives the same result in Python and on the command line:

```python
import skarstrom
from skarstrom import optimisation as opt

sim = skarstrom.examples.Illustrative_TSA_13X.load()
problem = {
    "variables": [{"path": "step[1].time", "lower": 1500, "upper": 2500}],
    "objectives": [{"component": "CarbonDioxide", "metric": "recovery", "direction": "max"}],
    "constraints": [{"component": "CarbonDioxide", "metric": "purity", "sense": ">=", "target": 0.9,
                     "penalty": 10}],
    "limits": [{"kind": "healthy_css", "penalty": 5}],
    "options": {"method": "maxlipo", "evaluations": 2, "init_samples": 2, "warm_start": True,
                "rerun_cold": False, "cycles": 2, "settings": {"layer[1].cells": 6}},
}
result = opt.optimise_problem(sim, problem)       # the result as a dict
result["status"], result["x"], result["cost"]
row = result["evaluations"][0]                    # one row per candidate
row["kpis"]["CarbonDioxide"]["purity"], row["limits"], row["feasible"]
opt.problem_manifest()["sections"]["options"]     # every field, its type, default and unit
```

A metric is a KPI key (`purity`, `energy_consumption`, `cost_per_kg_life` or `life:cost_per_kg_life`, `end_pressure_bottom` for a `step[...]` component). Each metric of the manifest gives its `unit`, its `kind` (`cycle`, `step` or `lifetime`) and which way is `better` (`higher`, `lower` or `none`; *new in 0.21*). The options are `method` (`maxlipo`, or `pareto` for a front), `evaluations`, `init_samples`, `seed` (the pareto method's; the MaxLIPO search is deterministic), `warm_start`, `rerun_cold`, `rerun_front_cold`, `parallel_batches` and `threads` (*new in 0.21*; [Parallel batches](#parallel-batches)), `require_css`, `cycles`, `cache_capacity`, `settings`, `assign`, `seed_points` and `lifetime`. `skarstrom optimise deck.json --problem problem.json` runs a problem file and prints the result JSON; `--limit KIND=TARGET[:PENALTY]` adds a limit to an ordinary `skarstrom optimise`.

**Chunked runs.** In C++, `OptimisationRun` (`adsim/solver/optimisation_driver.h`) runs the optimisation in chunks, as `Simulation::Start` / `Advance` / `Stop` runs one simulation, so a host that must yield (a browser worker) calls `Advance(ms)` and reads `Evaluations()` between chunks. `OptimizeSimulation`, `OptimizeSimulationFront`, `opt.optimise`, `opt.pareto` and `skarstrom optimise` are this driver run to its end: the same candidates, warm starts and result, whatever the chunk length.

<!-- no-run: C++ -->
```cpp
#include "adsim/solver/optimisation_driver.h"

adsim::OptimisationRun run(deck_json, adsim::ParseOptimisationProblem(problem_json));
if (!run.Start()) std::cerr << run.Message() << "\n";      // the set-up checks
size_t shown = 0;
while (run.Advance(100) == adsim::RunStatus::Running)
  for (; shown < run.Evaluations().size(); ++shown)
    std::cout << adsim::OptimisationEvaluationJson(run.Evaluations()[shown], run) << "\n";
std::cout << adsim::OptimisationResultJson(run) << "\n";
```

### Multi-objective optimisation with NSGA-II

An evolutionary method needs many more runs, but it parallelises well and gives a dense front. `examples/optimise_nsga2.py` does this with [pymoo](https://pymoo.org)'s NSGA-II (`pip install pymoo`): two decision variables (feed time and evacuation pressure of `Perez2019_A`), two objectives (CO₂ purity and recovery at cyclic steady state), and every generation's candidates run in parallel processes. The core of it:

<!-- long: needs pymoo; runs 20 generations of 24 cycle simulations -->
```python
from concurrent.futures import ProcessPoolExecutor
from pymoo.algorithms.moo.nsga2 import NSGA2
from pymoo.core.problem import Problem
from pymoo.optimize import minimize

def evaluate(x):                                   # one candidate, in a worker process
    sim = base.copy()
    sim.set("step[Feed].time", x[0], unit="s")
    sim.set("step[Evacuation].bottom.pressure_double_exponential_end", x[1], unit="kPa")
    if not sim.run().ok:
        return [1.0, 1.0]                          # a failed run scores worst
    k = next(k for k in sim.kpis(cycle=-1) if k.component == "CarbonDioxide")
    return [-k.purity, -k.recovery]                # pymoo minimises

class CycleDesign(Problem):
    def __init__(self):
        super().__init__(n_var=2, n_obj=2, xl=[60, 2], xu=[150, 6])
    def _evaluate(self, X, out, *args, **kwargs):
        out["F"] = list(pool.map(evaluate, X))

with ProcessPoolExecutor() as pool:
    res = minimize(CycleDesign(), NSGA2(pop_size=24), ("n_gen", 20))
res.X, -res.F                                      # Pareto-optimal designs and their KPIs
```

Each run is single-threaded, so a population evaluates on as many cores as you give it. Constraints (a purity floor, a power limit) go in pymoo's `G` output; other optimisers (SciPy, Optuna, BoTorch) wrap the same `evaluate` function. Use the per-component CSS check for the KPIs a search compares ([Cyclic steady state](cyclic-steady-state.md)).

The engine's single-objective optimiser is `adsim/solver/optimisation.h` (dlib's MaxLIPO with a trust region); from Python it is `skarstrom.optimisation.optimise` (above), and any Python optimiser works as shown.

## Fitting parameters to measured data

!!! note "New in 0.12"
    `skarstrom.calibrate`, `Simulation.calibrate`, `skarstrom.calibration` (`Case`, `Parameter`,
    `CalibrationResult`, `CancelToken`), `skarstrom calibrate` on the command line, and the C++
    object `adsim/solver/calibration.h`.

To fit deck parameters to measurements (a saturation capacity to a breakthrough curve, a
dispersion coefficient per flow rate, a heat-transfer coefficient to a thermocouple), call
`sim.calibrate` for one deck or `skarstrom.calibrate` for several. Do not write your own optimiser
loop: the calibration object handles bounds, log scales, several datasets and several experiments,
runs the simulations in parallel threads, and gives standard errors and correlations.

It fits the measured data stored in the deck ([Experimental data](python.md#experimental-data)).
Each dataset must be bound to the quantity it measures (`dataset.observable`, see
[What a dataset measures](python.md#what-a-dataset-measures)); the bundled decks with data are
bound already.

### One deck

```python
import skarstrom
from skarstrom import calibration as cal

sim = skarstrom.examples.Illustrative_Diluted_Bed.load()
sim["layer[1].cells"] = 12                     # a coarse grid keeps this example quick
sim.experimental_data                          # outlet CO2, outlet flow and a thermocouple, all bound

result = sim.calibrate(
    [cal.Parameter("adsorbent[1].isotherm[CarbonDioxide].m2", 4, 8)],   # path, lower, upper (SI)
    datasets=["outlet_CO2_mole_fraction[-]_Qin=100[ccm]"],               # default: every bound dataset
    max_simulations=20)
print(result.table())
```

<!-- no-run: printed output -->
```console
parameter                                estimate  std error  rel.     unit    start  bounds  scale
---------------------------------------  --------  ---------  -------  ------  -----  ------  ------
adsorbent[1].isotherm[CarbonDioxide].m2  6.86277   0.0147849  0.215 %  mol/kg  6.04   4 .. 8  linear

dataset                                   case    points  rmse      nrmse      max |error|  weight
----------------------------------------  ------  ------  --------  ---------  -----------  ------
outlet_CO2_mole_fraction[-]_Qin=100[ccm]  case 1  29      0.059729  0.0599598  0.139976     1

objective S = 0.00359518, sigma^2 = 1.2840e-04, 29 residuals
least_squares: budget after 11 iterations, 20 simulations, 0.9 s
reached the budget of 20 runs
```

The numbers depend on the grid: a 12-cell bed is too coarse for a real fit. Read the result:

```python
est = result["adsorbent[1].isotherm[CarbonDioxide].m2"]
est.value, est.std_error, est.at_bound          # SI units (mol/kg here)
fit = result.datasets[0]
fit.rmse, fit.nrmse, fit.points                 # in the dataset's own units
fit.x, fit.measured, fit.simulated, fit.residuals   # NumPy arrays at the measured points
result.objective_trace, result.simulations, result.stop_reason, result.notes
result.apply(sim)                               # write the estimate into the deck (a normal edit)
calibrated = result.calibrated()                # or a new Simulation with it
result.to_json("fit.json")                      # everything, including the calibrated deck
```

`result.plot()` (matplotlib) shows each dataset with the simulation at the start and at the
estimate, and the residuals below. The deck passed to `calibrate` is never changed by the fit.

A parameter is a registry path (`sim.parameters(tunable_only=True)` lists them). A bare path,
`sim.calibrate(["adsorbent[1].isotherm[CarbonDioxide].m2"])`, takes the registry's suggested bounds;
`cal.Parameter(path, lower, upper, scale="linear"|"log", shared=True, start=None)` sets them.
Bounds and the start are in SI units, or carry their own like everywhere else in the package:
`cal.Parameter("step[1].time", "10 min", "1 h")`, `cal.Parameter("step[1].time", 10, 60, unit="min")`
or a pint quantity. The start defaults to the deck's value.

### The objective

The objective is a weighted sum of squares over every measured point $k$ of every dataset $d$:

$$
S = \sum_k r_k^2, \qquad r_k = \sqrt{\frac{w_d}{n_d}}\;\frac{y_{sim}(x_k) - y_k}{s_k}
$$

with $y_{sim}$ interpolated linearly at each measured $x_k$ (a KPI is matched by cycle). $s_k$ is
the point's uncertainty when the dataset gives one, else the range of the dataset's $y$ values, so
datasets in different units are comparable. $w_d$ is the dataset's weight and $n_d$ its number of
points, so a densely sampled curve does not outweigh a sparse one. Points that the simulation does
not cover (measured after the end of the simulated cycle) are left out and counted
(`fit.skipped`, with a note).

For a cyclic process measured once per cycle,
[`examples/calibrate_cycle_kpis.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/calibrate_cycle_kpis.py)
binds purity and recovery histories to KPI observables (`sk.Observable("recovery", "CarbonDioxide",
cycle_offset=-1)`, x the cycle number) and fits two parameters of `Perez2019_A` to them. *New in 0.12.*

### Several experiments: shared and per-case parameters

Experiments at different conditions (flow rates, feed compositions) are fitted together as
*cases*. A **shared** parameter takes one value for every case (an isotherm capacity); a
**per-case** parameter takes one value in each (a dispersion coefficient, which depends on the
flow). The three Ward 2022 breakthrough runs, with the outlet CO₂ and a thermocouple at half weight:

```python
cases = []
for q in (50, 100, 200):
    deck = skarstrom.examples.get(f"Ward2022_Q{q}ccm").load()
    deck["layer[1].cells"] = 20                                    # coarse, for this example
    cases.append(cal.Case(deck, [f"outlet_CO2_mole_fraction[-]_Qin={q}[ccm]",
                                 (f"temperature[K]_z=0.0715[m]_Qin={q}[ccm]", 0.5)],   # (name, weight)
                          name=f"{q} ccm"))

result = skarstrom.calibrate(
    cases,
    [cal.Parameter("adsorbent[1].isotherm[CarbonDioxide].m2", 3, 8),             # shared
     cal.Parameter("layer[1].dispersion_coefficient", 1e-6, 1e-3, scale="log", shared=False)],
    differences="central", max_simulations=60)
for p in result.parameters:
    print(f"{p.name}  {p.value:.4g} +- {p.std_error:.2g}")
result.correlation                              # NumPy matrix, in the order of result.parameters
```

<!-- no-run: printed output -->
```console
adsorbent[1].isotherm[CarbonDioxide].m2  5.9 +- 0.0036
layer[1].dispersion_coefficient [50 ccm]  3.411e-05 +- 2.6e-06
layer[1].dispersion_coefficient [100 ccm]  3.656e-05 +- 5.5e-06
layer[1].dispersion_coefficient [200 ccm]  9.82e-05 +- 1.2e-05
```

This took 60 simulations (about 3 s on four threads). A case is a `cal.Case(sim, datasets, weight=,
name=, cycles=, require_css=, settings=)`, a `(sim, [dataset names], weight)` tuple or just a
Simulation (every bound dataset). A per-case parameter can have bounds and a start per case
(`case_bounds=`, `case_start=`). `result.apply(i)` writes case `i`'s values into its own deck, and
`result.calibrated()` returns one calibrated Simulation per case. The deck is not changed by the
fit, and the shipped Ward decks use the paper's own values, with nothing fitted (see
[Validation](validation.md#ward-2022)): the example is a demonstration, not a recommendation.
A fuller fit of the three runs to the measured curves (shared q_s,2 and dispersion factor, one
inside heat transfer coefficient per flow, the digitising errors as uncertainties) is
[`examples/calibrate_ward_2022.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/calibrate_ward_2022.py)
(with a notebook, `examples/notebooks/calibrate_ward_2022.ipynb`). *New in 0.12.*

### Reading the standard errors and correlations

The standard errors come from the Jacobian $J$ at the estimate, $\mathrm{cov} = \sigma^2 (J^\mathsf{T}
J)^{-1}$ with $\sigma^2 = S / (N - p)$ for $N$ residuals and $p$ estimated values (`result.sigma2`).
When the datasets give uncertainties, $\sigma^2$ near 1 means that the residuals match them. For a
log-scale parameter the standard error is the value times the standard error of its logarithm.

- A **large relative error** (`est.relative_error`) means the data barely fix the value. Fit fewer
  parameters, or add a dataset that responds to it.
- A **correlation** near ±1 (`result.correlation`) means two parameters change the fit in the same
  way, and the data fix only a combination of them (an isotherm capacity and affinity, typically).
  Their individual standard errors are then large; fix one of them, or add data at other conditions.
- A standard error of **NaN** means the data do not depend on a parameter at all, or $N \le p$:
  `result.notes` says which.
- At a bound (`est.at_bound`), the standard error is only a local statement: widen the bounds if
  the bound is not physical.

A fitted value absorbs whatever else moves the measured curve (dead volume, the detector, the bed
temperature), so check it against independent data: fit one flow rate and compare with another.

### Bootstrap intervals

!!! note "New in 0.13"
    `uncertainty="bootstrap"` and the `bootstrap_samples`, `bootstrap_max_iterations`,
    `bootstrap_seed` and `interval_level` options; `Estimate.bootstrap_std_error`,
    `Estimate.interval`, `Estimate.bootstrap_at_bound`; `--bootstrap N`, `--seed` and `--level` on
    `skarstrom calibrate`; `Options::uncertainty` in C++.

The Jacobian standard errors are a linearisation at the estimate. A residual bootstrap checks
them without that assumption: after the fit, the model is refitted to `bootstrap_samples` synthetic
data sets, each the fitted curve plus residuals drawn with replacement from the fit's own
residuals of the same dataset (centred, and inflated by $\sqrt{N/(N-p)}$). The spread of the
refitted values is the bootstrap standard error, and their percentiles give the interval.

```python
result = sim.calibrate(
    [cal.Parameter("adsorbent[1].isotherm[CarbonDioxide].m2", 4, 8)],
    datasets=["outlet_CO2_mole_fraction[-]_Qin=100[ccm]"], max_simulations=20,
    uncertainty="bootstrap", bootstrap_samples=4, bootstrap_max_iterations=3)   # use 100-200
est = result["adsorbent[1].isotherm[CarbonDioxide].m2"]
est.std_error, est.bootstrap_std_error          # Jacobian and bootstrap, SI units
est.interval                                    # (2.5 %, 97.5 %) percentiles at interval_level=0.95
est.bootstrap_at_bound                          # share of refits that ended at a bound
result.bootstrap_estimates                      # refits x estimates (NumPy)
result.bootstrap_correlation
```

Each refit starts at the estimate with the Jacobian already made there, takes at most
`bootstrap_max_iterations` iterations (default 10) and warm-starts from the cached steady states
near the estimate, so it is much cheaper than the fit. The whole bootstrap still costs about
`bootstrap_samples` (default 100) short fits: use it on a coarse grid, or when the Jacobian
errors are in doubt. The draws use `bootstrap_seed` (default 1): the same seed gives the same
intervals. `result.table()` adds the bootstrap columns, and `progress` reports each refit
(`info["bootstrap_sample"]`). The Jacobian errors and correlations are always reported too.

When the two disagree, prefer the bootstrap interval:

- **A parameter at a bound.** The refits can only move inwards, so the interval is one-sided and
  the Jacobian standard error is not a standard deviation. `result.notes` says so.
- **Strongly correlated parameters.** The valley of the objective is curved, so the linear
  ellipse has the wrong shape and size. Compare `result.bootstrap_correlation` with
  `result.correlation`.
- **A model far from linear over the interval** (a capacity near the point where the
  breakthrough leaves the measured window, for example).

`result.notes` flags a parameter whose two standard errors differ by more than a factor of 2.
Two limits apply to both methods. The residuals of a time series are correlated in time, which the
residual bootstrap ignores (it draws points independently), so both understate the uncertainty of
a densely sampled curve. And neither includes model error: an interval says how well the data fix
the value within this model, not how right the model is.

### Choosing the method

- `method="least_squares"` (the default) is a bounded Levenberg–Marquardt method with a
  finite-difference Jacobian. Each Jacobian column is one run per case that the parameter affects,
  and the columns run in parallel threads (`threads=`, default the cores minus one). It is the fast
  choice from a reasonable start, and the only one that gives standard errors along the way.
- `method="global"` is a derivative-free MaxLIPO search over the bounds (`global_evaluations=`
  candidates, default 30; the cases of a candidate run in parallel). Choose it when the start is
  poor or the objective may have several minima. `refine=True` then polishes its best point with
  least squares, which also gives the standard errors.
- `differences="central"` doubles the cost of each Jacobian but is needed for strongly correlated
  parameters: forward differences can stall the fit in the narrow valley of the objective.
- `max_simulations` caps the runs (one case run is one simulation); `ftol` and `xtol` stop least
  squares when the objective or the values stop changing.

```python
result = sim.calibrate([("adsorbent[1].isotherm[CarbonDioxide].m2", 4, 8)], method="global",
                       global_evaluations=4, threads=2)      # (path, lower, upper) also works
result.stop_reason                              # "global_done"
```

`progress=f` calls `f(info)` after each iteration (`info["iteration"]`, `["objective"]`,
`["values"]`, `["simulations"]`); return `False` to stop. Ctrl-C stops the fit and raises
`KeyboardInterrupt`; a `cal.CancelToken()` passed as `cancel=` stops it from another thread, and
the result is then the best point so far (`result.cancelled`). For a cyclic deck, runs start from
the cyclic steady state of the nearest point already run (`warm_start=True`); tighten the CSS
tolerance in the case's `settings` so that it does not add noise to the finite differences.

From a terminal, `skarstrom calibrate` does the same
([Command line](python.md#command-line)):

```bash
skarstrom examples copy Illustrative_Diluted_Bed .
skarstrom calibrate Illustrative_Diluted_Bed.json --set "layer[1].cells=12" \
    --param "adsorbent[1].isotherm[CarbonDioxide].m2:4:8" \
    --dataset "outlet_CO2_mole_fraction[-]_Qin=100[ccm]" \
    --max-simulations 20 --out calibrated.json --json fit.json -q
```

Add `--bootstrap N` (with `--seed` and `--level`) for bootstrap intervals.

### Calibration from C++

The engine's object is `adsim/solver/calibration.h` (namespace `adsim::calibration`), which the
Python API wraps:

| Object | What it holds |
|---|---|
| `Case` | One experiment: the deck (`Case::FromFile(path)`, `Case::FromData(user_data)`, or the JSON text in `deck_json`), the datasets to fit (`Dataset("name", weight)` or `Dataset(index)`; empty means every bound dataset) and a run policy (`sensitivity::RunPolicy`: a cycle cap, whether a run must reach cyclic steady state, registry text sets applied before the parameters). CSS is not required by default. |
| `Parameter` | A tunable registry path, its bounds, `Scale::Linear` or `Scale::Log`, an optional start (default: the deck's value) and the sharing: `Shared(path, lower, upper)` gives one value for every case, `PerCase(path, lower, upper)` one value per case (with optional per-case bounds and starts). |
| `Problem` | The cases and parameters, checked at construction against every deck: an unknown path, or a dataset that is missing or unbound, is an error that names the case. |
| `Options` | The solver (`Solver::LeastSquares`, the default, or `Solver::Global` with `refine`), the run budget (`max_simulations`), stopping tolerances, the finite-difference scheme and step, the number of threads, warm starts, the uncertainty method (`Uncertainty::Jacobian`, the default, or `Uncertainty::Bootstrap` with its refits, seed and interval level), and the `progress` and `cancel` callbacks. |
| `Result` | Per parameter: the estimate, its standard error, whether it is at a bound (with the bootstrap: its bootstrap standard error, percentile interval and share of refits at a bound). The correlation matrix (and the bootstrap one). Per dataset: RMSE, NRMSE, the maximum error, the points used, the residuals and the simulated series at the estimate. The objective trace, the runs made and failed, the solver and why it stopped, and one calibrated deck per case. |

```cpp
#include "adsim/solver/calibration.h"
namespace cal = adsim::calibration;

std::vector<cal::Case> cases = {
    cal::Case::FromFile("Q50.json", {cal::Dataset("outlet_CO2"), cal::Dataset("T_z=0.0715", 0.5)}),
    cal::Case::FromFile("Q100.json", {cal::Dataset("outlet_CO2"), cal::Dataset("T_z=0.0715", 0.5)})};
std::vector<cal::Parameter> parameters = {
    cal::Shared("adsorbent[1].isotherm[CarbonDioxide].m2", 3.0, 8.0),
    cal::PerCase("layer[1].dispersion_coefficient", 1e-6, 1e-3, cal::Scale::Log)};
cal::Problem problem(cases, parameters);

cal::Options options;
options.max_simulations = 200;
options.progress = [](const cal::Progress& p) { std::printf("%d  S = %g\n", p.iteration, p.objective); };
cal::Result r = cal::Calibrate(problem, options);
for (const auto& p : r.parameters)
  std::printf("%s = %g +- %g%s\n", p.label.c_str(), p.estimate, p.standard_error, p.at_lower || p.at_upper ? " (at a bound)" : "");
```

The deck and dataset names in the C++ example are illustrative. The header documents every option,
the treatment of points the simulation does not cover, warm starts and determinism. The engine also
has the lower-level extraction and RMSE helpers (`adsim/solver/parameterisation.h`:
`SimulatedSeries`, `CompareWithSimulation`, `ExtractBulkTimeSeries`, `ComputeRMSE`), which front
ends use.

### Rolling your own

For an objective the calibration object does not cover, wrap a run in any optimiser. Read the
simulated counterpart of a bound dataset with `dataset.simulated(sim)` or compare with
`dataset.compare(sim)`:

```python
from scipy.optimize import minimize_scalar

base = skarstrom.examples.Ward2022_Q100ccm.load()
base["layer[1].cells"] = 20
path = "adsorbent[1].isotherm[CarbonDioxide].m2"

def rmse(m2):
    trial = base.copy()
    trial[path] = m2
    if not trial.run().ok:
        return 1.0
    return trial.experimental_data[0].compare(trial)["rmse"]

res = minimize_scalar(rmse, bounds=(5.0, 7.0), method="bounded", options={"maxiter": 8})
```

Search positive scale parameters in log space, check that the objective responds to a parameter
before fitting it, and keep the number of runs small: each one is a full simulation.
