# Parametric Studies and Parameterisation

<!-- doc-setup
import os
import skarstrom
base = skarstrom.examples.Perez2019_A.load()
os.symlink(os.environ["SKARSTROM_DOC_REPO"] + "/core", "core")   # the page reads the repository's measured data
-->

This page describes three types of study on a deck: a **parametric study**, an **optimisation** and a **parameterisation** (a fit to measured data). It gives the Python, command-line and C++ interfaces of the optimiser (`skarstrom.optimisation`, `OptimisationRun`) and of the calibration (`skarstrom.calibrate`). Read [Python and the Command Line](python.md#parameter-paths), [Global Variables](global-variables.md) and [Performance Metrics](performance-metrics.md) first.

| Study | What it does | Interface |
|---|---|---|
| Parametric study | Changes one input in steps and records a KPI | A Python loop around `sim.set(...)` and `sim.run()` |
| Optimisation | Searches the inputs for the best KPI | `skarstrom.optimisation.optimise` and `pareto`, `skarstrom optimise` |
| Parameterisation | Fits deck parameters to measured data | `skarstrom.calibrate`, `sim.calibrate`, `skarstrom calibrate` |

Each settable value of a deck is a parameter with a stable path ([Python and the Command Line](python.md#parameter-paths)). Thus, a study can be an ordinary Python loop. Do you need only isotherm parameters from equilibrium uptake data? Then use [Isotherm Fitting](isotherm-fitting.md). It fits the isotherm directly, without a column simulation, and it is much faster.

Each trial is a full cycle simulation. Start each trial from a copy of the deck (`sim.copy()`), so that all trials start from the same inputs. Keep the number of trials small.

## Choosing parameters

```python
import skarstrom

base = skarstrom.examples.Perez2019_A.load()
for p in base.parameters(tunable_only=True, search="time"):
    print(p.path, p.alias, p.value, p.unit, p.bounds)
```

`tunable_only=True` keeps only the numeric model values that a study can change. Each has suggested search bounds, `p.bounds`. The registry sets them:

- For most parameters, the bounds are a typical range that the registry sets for each parameter. The registry widens the range to include the current value (`WidenBoundsTo` in `core/src/parameters/parameter_registry.cpp`).
- For a global variable `variable[<name>]`, the bounds are 0.1 to 10 times the current value (−1 to 1 for a value of 0).

The values are in SI base units. To use a different unit, give a string (`"2 min"`) or `unit=` (refer to [Units](python.md#units)). A parameter that is a formula is not tunable, because a number would replace the formula. Change the [global variable](global-variables.md) that the formula uses (`variable[<name>]`).

## Parametric study

This example changes the feed-step time of a CO₂ VSA cycle in steps. It records the purity and the recovery at cyclic steady state:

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

`examples/notebooks/parametric_study.ipynb` is the same study, run, with plots. For a screening of uncertain inputs and error bars on the KPIs, refer to [Sensitivity Analysis and Error Bars](sensitivity.md). Independent trials can run in parallel. Use a `concurrent.futures.ProcessPoolExecutor`, with one `Simulation` in each process.

## Optimisation

This example uses SciPy to find the maximum CO₂ recovery with a minimum purity. It changes two inputs. Any optimiser that takes a Python objective function can do the same:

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

The engine optimiser, `skarstrom.optimisation.optimise`, does the same search without your loop:

- It uses dlib's MaxLIPO with a trust region over registry paths.
- It starts each candidate from the cyclic steady state of the nearest earlier candidate (a warm start).
- At the end, it runs the optimum again from the initial conditions of the deck (a cold run).

`skarstrom optimise` is the same search from the command line. For all options, refer to [Python: Optimisation](python.md#optimisation). All of these interfaces use one engine driver, `OptimisationRun` (refer to [Chunked runs](#operating-limits-and-the-optimisation-problem)).

### Derived decision variables

!!! note "New in 0.20"
    Call-level variables and `assign=` in `skarstrom.optimisation.optimise`, log-scale variables (`(lower, upper, "log")` or `opt.bounds(..., scale="log")`), `result.assigned`, and the `skarstrom optimise` command.

Sometimes the quantity that sets the answer is not one deck value but a combination of deck values. Example: in a PSA cycle, the feed that goes into the bed in one cycle is the feed velocity times the adsorption time. This product is frequently the most important variable. A search over the velocity and the time as two separate variables then uses its evaluations along a ridge, where only the product has an effect. A search over the product and one of the two values is better conditioned.

You can search a derived quantity in two ways.

**In the deck.** Write the dependent value as an expression of [global variables](global-variables.md). Then optimise over the variables by their paths `variable[<name>]`. The case-study deck `Perez2019_CaseStudy_Base` already sets the feed time from `variable[t_feed]` and the feed velocity from `variable[feed_velocity]`. Add a variable for the feed per cycle, and write `t_feed` as a formula of it:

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

A variable that is a formula (`t_feed` above) is not a decision variable. The variables that the formula uses are decision variables.

**At the call.** Do not change the deck.

- A key of `variables` that is a bare name (`"feed_per_cycle"`: letters, digits and `_`) is a *call-level variable*. It is not in the deck.
- `assign` maps a registry path to an expression. For each candidate, the optimiser evaluates the expression with the values of the candidate. It writes the result into the copy of the deck of that candidate.
- The expressions can use the call-level variables and the global variables of the deck:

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

Rules for call-level variables and assignments (`CheckOptimization` in `adsim/solver/optimisation.h`):

- The bounds apply to the derived variable. `result.x` and the table give the derived variable.
- `sim` does not change. Each candidate adds the call-level variables to its own copy of the deck.
- An assignment can write any numeric parameter: a step time, a flow, a pressure or a global variable. A global variable then holds the expression as its formula. An assignment cannot write a decision variable.
- A call-level name must not be the name of a global variable of the deck. For a global variable, use `variable[<name>]`. A call-level name must not be a [built-in name](global-variables.md#what-an-expression-can-contain).
- An assignment or an entry of `settings` must use each call-level variable. Thus, a misspelt path is an error and not a silent extra variable.
- Before the first run, `optimise` evaluates each assignment at the middle of the bounds.

**Log scale.** Search a quantity that spans orders of magnitude in its logarithm. Examples are a valve coefficient, a pump power and a rate constant. Give `(lower, upper, "log")` or `opt.bounds(lower, upper, scale="log")`. The two bounds must be positive. The search and the warm-start distances then use log10 of the value. `result.x` and the table stay in the unit of the value.

This is the same search from the command line. The bounds follow the path or the name. `:log` makes a log-scale variable:

<!-- no-run: 35 cycle simulations to cyclic steady state -->
```bash
skarstrom optimise Perez2019_CaseStudy_Base \
    --var feed_per_cycle:4:12 --var "variable[feed_velocity]:0.04:0.12" \
    --var "variable[vacuum_pump_power]:1:30:log" \
    --assign "variable[t_feed]=feed_per_cycle / feed_velocity" \
    --maximise CarbonDioxide.recovery --at-least CarbonDioxide.purity=0.9:10 \
    --evaluations 20 --save optimum.json --out optimum_deck.json
```

| Option | Value |
|---|---|
| `--var PATH[:LO:HI[:log]]` | A decision variable. A registry path, or a bare name for a call-level variable. Without bounds, it uses the suggested bounds of the registry. |
| `--assign PATH=EXPRESSION` | An assignment |
| `--maximise`, `--minimise` | `COMPONENT.KPI[:WEIGHT]` |
| `--at-least`, `--at-most` | `COMPONENT.KPI=TARGET[:PENALTY]` |
| `--evaluations N` | The number of evaluations |
| `--save FILE` | Write the result and each evaluation as JSON |
| `--out FILE` | Write the deck at the optimum |
| `--json` | Print the result and each evaluation |

### Multi-objective optimisation

!!! note "New in 0.20"
    `skarstrom.optimisation.pareto`, seed points (`seeds=` in `optimise` and `pareto`), and `skarstrom optimise --front`, `--seed-point`.

When purity increases, recovery usually decreases. Thus, a design study usually needs the full trade-off (the Pareto front), not one optimum. `opt.pareto` gives the front directly. It takes the same variables, warm starts and assignments as `opt.optimise`:

<!-- long: 30 cycle simulations to cyclic steady state -->
```python
from skarstrom import optimisation as opt

front = opt.pareto(
    base,
    {"step[Feed].time": (60, 150), "step[Evacuation].time": (100, 200)},
    objectives=[opt.maximise("CarbonDioxide", "purity"), opt.maximise("CarbonDioxide", "recovery")],
    constraints=[opt.at_least("CarbonDioxide", "recovery", 0.5)],   # a feasibility rule
    seeds=[{"step[Feed].time": 99, "step[Evacuation].time": 132}],    # e.g. a known good point
    evaluations=30,
)
front.front          # [{index, x, assigned, objectives, kpis, cold}, ...], by the first objective
front.front_table()  # the same as a DataFrame
front.table()        # every evaluation, with on_front and violation
design = base.copy()
front.apply(design, 0)   # set one front point in a deck
```

Each run to cyclic steady state is expensive. Thus, the search is for tens of evaluations, not for the thousands that an evolutionary method needs. The search is ParEGO (Knowles, 2006) on the engine search (`core/src/solver/pareto.cpp`):

1. The seed points run first. Then a Latin hypercube of `init_samples` points runs.
2. Each iteration selects random weights $w_k$ for the objectives. It normalises each objective $f_k$ from the ideal point of the feasible points to the nadir of the current front (the non-dominated feasible points). Where the front does not span an objective, it uses the range of all successful points. (Knowles normalises by the range of all points.)
3. It gives each point the augmented Chebyshev score max<sub>k</sub> w<sub>k</sub> f<sub>k</sub> + 0.05 Σ w<sub>k</sub> f<sub>k</sub>. This score finds the non-convex parts of a front. A weighted sum of the objectives cannot find them.
4. The MaxLIPO and trust-region search of `opt.optimise` takes each point with its score and proposes the next point.

Rules of `opt.pareto`:

- The front does not use the `weight` of an objective.
- A constraint is a feasibility rule, not a penalty. A candidate that does not obey a constraint scores worse than each feasible candidate. It is never on the front.
- A failed run scores worst of all.
- `rerun_cold=True` runs each front point again from the initial conditions of the deck (one run for each point). It reports those values.
- `random_seed` (default 1) fixes the weights and the start design.
- The front is the non-dominated set of the feasible evaluations. Thus, the number of evaluations sets how dense the front is.
- The engine tests examine the search on functions with known fronts (`core/test/unit/test_pareto.cpp`).

**Seed points.** `seeds=` in `opt.optimise` and `opt.pareto` gives points that the search evaluates first, for example a published operating point or an earlier optimum.

- Each point is a mapping `{variable: value}`, or a sequence in the order of `variables`.
- The search uses these points, and they count in `evaluations`.
- From the command line, use `--seed-point "VAR=VALUE,VAR=VALUE"`.
- With `--front`, `skarstrom optimise` gives the front. `--out FILE` then writes `FILE_<n>.json` for each front point.

### Parallel batches

!!! note "New in 0.21"
    `workers=` in `opt.optimise` and `opt.pareto`, and `parallel_batches` and `threads` in `SimulationOptimizerSettings` and in the problem's `options`.

Some candidates of a search do not depend on the results of the other candidates:

- the seed points,
- the start of MaxLIPO: the middle of the bounds, then random points, until the search has max(3, number of variables) evaluations,
- the seed points and the Latin hypercube of `opt.pareto`,
- the cold runs of the front of `opt.pareto`.

`workers=k` runs each such group as one batch on `k` threads of this process. The other candidates still run one at a time, because each one depends on the earlier results. The optimiser does not put lifetime candidates in batches.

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

The batch rule:

1. Each candidate of a batch does a warm start from the cache as it was when the batch started.
2. After the batch, the optimiser adds the final states of the batch to the cache, in evaluation order.

Thus, all values `workers >= 1` give the same candidates and results, bit for bit. The default (`workers=None`) evaluates one candidate at a time, and each candidate does a warm start from all earlier candidates. With `warm_start=True`, the results of batches can be different from the default results at the level of the CSS tolerance. With `warm_start=False`, they are the same.

The speed-up is not more than the size of a batch. Thus, batches help most with a large `init_samples` or a long front. In C++, set `SimulationOptimizerSettings::parallel_batches = true` and `threads`. In the problem JSON, use the options `parallel_batches` and `threads`. A WebAssembly build without threads runs a batch on the calling thread, with the same results.

### Lifetime objectives

!!! note "New in 0.20"
    Lifetime KPIs as objectives and constraints of `opt.optimise` and `opt.pareto` (and of `OptimizeSimulation` in C++), the `lifetime=` options, `result.lifetime`, the replacement interval and threshold as decision variables, and `skarstrom optimise --replacement`.

A sorbent that ages changes the best cycle. A hotter regeneration, or a hotter first contact with air, can make each cycle cheaper. But it can increase the cost over the plant life, because the sorbent loses capacity faster. To optimise for the life, give a lifetime KPI ([Lifetime runs](degradation.md#lifetime-runs)) as an objective or a constraint. Use its key or `life:<key>`. `opt.LIFETIME_KPIS` lists the keys, and so do the metrics of kind `lifetime` in the problem manifest:

| Key | Unit | Better | What it is |
|---|---|---|---|
| `cost_per_kg_life` | currency/kg | lower | Discounted levelised cost over the plant life. |
| `cost_per_kg_life_undiscounted` | currency/kg | lower | Total cost over total product. |
| `net_removed_kg_life` | kg | higher | CO2 captured less the emissions it causes (CO2 only). |
| `net_removal_efficiency_life` | - | higher | Net removal over CO2 captured (CO2 only). |
| `ncrc_life` | currency/kg | lower | Discounted cost over discounted net removal (CO2 only). |
| `ncrc_life_undiscounted` | currency/kg | lower | Total cost over total net removal (CO2 only). |
| `productivity_life` | kg/(kg s) | higher | Product per kg of adsorbent per second of operation. *New in 0.21.* |
| `energy_per_kg_life` | J/kg | lower | Compressor and vacuum-pump work per kg of product. *New in 0.21.* |
| `thermal_per_kg_life` | J/kg | lower | Heat supplied per kg of product. *New in 0.21.* |
| `product_kg` | kg | higher | Product of one column over the plant life. *New in 0.21.* |
| `sorbent_used_kg` | kg | lower | First fill plus the replacements of one column. The same for each component. *New in 0.21.* |

The currency is the currency of the deck. The problem manifest writes the unit of these four KPIs as `£/kg` (the KPI manifest writes `1/kg`). The other values of `LifetimeResult.kpis` are not optimiser KPIs:

- `replacements` is a count. `sorbent_used_kg` gives the same information in kg.
- `operating_years` is the horizon, an input.
- `cycles` is the horizon divided by the cycle time.
- The replacement rule sets `mean_capacity_at_replacement`, so it has no better direction.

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

How the optimiser evaluates a lifetime problem:

- **Each candidate is a lifetime run** (`Simulation.run_lifetime` on the deck of the candidate).
    - The run starts cold. The lifetime driver starts its own CSS solves warm, from one epoch to the next.
    - There is no warm-start cache across candidates, and there is no cold run of the optimum. The value of the search is the reported value (`result.cost == result.search_cost`).
- **Per-cycle terms use the first epoch.** A per-cycle KPI in the same problem (purity, recovery, energy) is the value at the CSS of the first epoch, thus for the fresh sorbent. Step-end pressure terms are not available with a lifetime term.
- **The optimiser keeps the run of the optimum.**
    - `result.lifetime` is the `LifetimeResult` of the optimum (also `evaluations[best_index]["lifetime"]`). The other evaluations release their runs.
    - With `opt.pareto`, each front point keeps its run (`front[i]["lifetime"]`).
    - The `progress` callback gets each evaluation with its run.
- **Undefined KPIs** score as all undefined KPIs: the candidate costs 10¹⁰. With `pareto`, it is never on the front. Example: `ncrc_life` is undefined when an emission factor that the process uses is not set. The NCRC is undefined when the net removal is not positive.
- **Options.** `lifetime=` takes:
    - the run options of `run_lifetime`: `replacement`, `integrator`, `fixed_cycles`, `reuse_lives` and `max_epochs`,
    - the deck settings `max_activity_change`, `capacity_threshold` and `max_epoch_years`. The optimiser writes them as `lifetime.<name>` for each candidate.
    - The `Lifetime` block of the deck applies to the values that you do not give.
    - `cycles=` limits each CSS solve of the run. With `require_css=True`, the optimiser does not accept a candidate when a solve of its run stops before the CSS.
- **Replacement variables.** In a lifetime problem, these can be decision variables:
    - `cost.adsorbent_replacement_years` (the interval rule),
    - `lifetime.capacity_threshold` (the threshold rule, bounds in (0, 1)).
    - A variable that does not agree with the rule of the runs is an error that names the rule. Without a lifetime term, neither is a decision variable.
- **Seeds, call-level variables, assignments, log-scale variables and `opt.pareto`** operate the same with lifetime terms.

**Cost.** A lifetime run is tens of CSS solves. The [Lifetime runs](degradation.md#lifetime-runs) integrator does one epoch for each `max_activity_change` of activity and two solves for each epoch with Heun. With the interval rule, it copies the later lives. Thus, each evaluation costs as much as tens of ordinary runs.

1. Keep `evaluations` small.
2. Start with a coarse `max_activity_change` (0.05 to 0.1) and a short horizon.
3. To stop, push Ctrl-C, or use a `progress` callback that raises an exception.

The candidates run one at a time.

From the command line, a lifetime KPI is an ordinary `COMPONENT.KPI`. `--replacement` replaces the rule of the runs:

<!-- long: lifetime runs of the DAC TVSA deck -->
```bash
skarstrom optimise Illustrative_DAC_TVSA_Degradation --set cost.plant_life_years=2.5 \
    --var "variable[T_cool_end]:313.15:363.15" --minimise CarbonDioxide.cost_per_kg_life \
    --replacement interval --setting lifetime.max_activity_change=0.05 --evaluations 8 --json -q
```

In C++, `OptimizeSimulation` and `OptimizeSimulationFront` use lifetime runs when `IsLifetimeOptimization(cost)` is true. `SimulationOptimizerSettings::lifetime` holds the run options. `SimulationOptimizationResult::lifetime` and `OptimizationEvaluation::lifetime` hold the kept `LifetimeResult`.

### Operating limits and the optimisation problem

!!! note "New in 0.21"
    `opt.limit` and `limits=` of `opt.optimise` and `opt.pareto`, `skarstrom optimise --limit` and `--problem`,
    `opt.optimise_problem` and `opt.problem_manifest`, the `feasible`, `limits` and `run_health` entries of
    an evaluation, `OptimisationRun` and `ParseOptimisationProblem` in C++
    (`adsim/solver/optimisation_driver.h`), the reaction KPIs (`conversion`, `selectivity`,
    `reaction_yield`, `space_time_yield`, `peak_temperature`) as objectives and constraints, and
    `max_pressure_drop_per_metre` in `sim.operating_limits()`.

A cycle can get its purity and recovery and still be a cycle that you cannot operate. For example, the bed lifts, the vacuum pump cannot get to the pressure, or the run does not settle. `limits=` applies such operating limits to each candidate. A limit adds a penalty to the cost, as a constraint does (`opt.limit(kind, target, penalty=)`):

| Limit | Measure (last logged cycle) | Bound | Violation |
|---|---|---|---|
| `fluidisation` | The largest approach to fluidisation over the steps ([Operating-limit warnings](wall-design.md#operating-limit-warnings)) | ≤ target | as it is |
| `min_pressure` | The lowest bed pressure over the steps [Pa] | ≥ target | relative to the target |
| `pressure_drop` | The largest bed pressure drop per metre over the logged times of the steps, \(\lvert P(z_\text{last}) - P(z_\text{first})\rvert / (z_\text{last} - z_\text{first})\) between the end cells of the column [Pa/m] | ≤ target | relative to the target |
| `healthy_css` | 1 when the [run-health checks](run-health.md) passed and the run reached its cyclic steady state, else 0 | ≥ 1 | as it is |
| `dew_point` | The highest dew or frost point of the product gas over the product steps, at the line pressure [K] ([Drying KPIs](performance-metrics.md#drying-kpis)). *New in 0.31.* | ≤ target | in K |
| `water_ppmv` | The highest water content of the product gas over the product steps [ppmv]. *New in 0.31.* | ≤ target | relative to the target |

The pressure limits and `water_ppmv` give the violation as a fraction of the target. Thus, the penalty does not depend on the unit. Example: a run that goes 2 kPa below a 10 kPa minimum has a violation of 0.2. If the measure of a limit is undefined (a failed run), the candidate costs 10¹⁰, as for an undefined KPI. With `opt.pareto`, the limits are part of the feasibility rule.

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

Each evaluation reports these entries, also when the problem has no limits:

- `limits`: the measures `fluidisation`, `min_pressure`, `pressure_drop`, `healthy`, `css`, `dew_point` and `water_ppmv`,
- `run_health`: the codes of its run-health warnings,
- `feasible`: the optimiser accepted the run, and each constraint and limit is satisfied.

Each evaluation reports the KPIs of each tracked component, not only those of the terms. With lifetime objectives, the measures, the run health and the CSS result come from the first CSS solve of the lifetime run (the fresh sorbent). The per-cycle KPIs also come from the first epoch. The optimiser makes no extra run (`LifetimeResult.first_solve_limits` in C++).

**The problem as JSON.** You can give the same problem as one JSON object. Each front end runs it through the same engine driver. Thus, a problem that you set up in the web workspace gives the same result in Python and on the command line:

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

A metric is a KPI key: for example `purity`, `energy_consumption`, `cost_per_kg_life` or `life:cost_per_kg_life`, or `end_pressure_bottom` for a `step[...]` component. Each metric of the manifest gives:

- its `unit`,
- its `kind`: `cycle`, `step` or `lifetime`,
- its `better` direction: `higher`, `lower` or `none` (*new in 0.21*).

The options (`ParseOptimisationProblem` in `core/src/solver/optimisation_driver.cpp`):

| Option | Meaning |
|---|---|
| `method` | `maxlipo`, or `pareto` for a front |
| `evaluations`, `init_samples` | The number of evaluations, and the number of start points |
| `seed` | The seed of the `pareto` method. The MaxLIPO search is deterministic. |
| `warm_start`, `rerun_cold`, `rerun_front_cold` | The warm starts, and the cold runs of the optimum or of the front |
| `parallel_batches`, `threads` | Refer to [Parallel batches](#parallel-batches). *New in 0.21.* |
| `require_css`, `cycles`, `cache_capacity`, `settings` | The run policy, and the size of the warm-start cache |
| `assign`, `seed_points`, `lifetime` | Assignments, seed points and lifetime options |

`skarstrom optimise deck.json --problem problem.json` runs a problem file and prints the result JSON. `--limit KIND=TARGET[:PENALTY]` adds a limit to an ordinary `skarstrom optimise`.

**Chunked runs.** In C++, `OptimisationRun` (`adsim/solver/optimisation_driver.h`) is the one optimisation driver. It runs the optimisation in chunks, as `Simulation::Start`, `Advance` and `Stop` run one simulation. Thus, a host that must yield (for example a browser worker) calls `Advance(ms)` and reads `Evaluations()` between chunks. `OptimizeSimulation`, `OptimizeSimulationFront`, `opt.optimise`, `opt.pareto`, `opt.optimise_problem` and `skarstrom optimise` all run this driver to its end. The candidates, the warm starts and the result do not depend on the chunk length.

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

An evolutionary method needs many more runs. But its runs can go in parallel, and it gives a dense front. `examples/optimise_nsga2.py` uses the NSGA-II of [pymoo](https://pymoo.org) (`pip install pymoo`):

- two decision variables: the feed time and the evacuation pressure of `Perez2019_A`,
- two objectives: the CO₂ purity and recovery at cyclic steady state,
- the candidates of each generation run in parallel processes.

This is the core of it. The script itself uses a smaller population and fewer generations by default (`--pop 12`, `--gen 5`), and its `base_case()` sets the End-of-cycle state CSS check and a cycle limit:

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

Each run uses one thread. Thus, a population uses as many cores as you give it. Put constraints (for example a minimum purity or a power limit) in the `G` output of pymoo. Other optimisers (SciPy, Optuna, BoTorch) can use the same `evaluate` function. Use the End-of-cycle state CSS check, so that the KPIs that a search compares are settled ([Cyclic steady state](cyclic-steady-state.md)).

The single-objective search of the engine is `GlobalSearch` in `adsim/solver/optimisation.h` (dlib's MaxLIPO with a trust region). The deck optimiser that uses it is `OptimisationRun` in `adsim/solver/optimisation_driver.h`. From Python, it is `skarstrom.optimisation.optimise` (above). All Python optimisers can operate as shown.

## Fitting parameters to measured data

To fit deck parameters to measurements, call `sim.calibrate` for one deck or
`skarstrom.calibrate` for several decks. Examples are a saturation capacity fitted to a breakthrough
curve, a dispersion coefficient for each flow rate, or a heat-transfer coefficient fitted to a
thermocouple. Do not write your own optimiser loop. The calibration object does these tasks:

- it applies bounds and log scales,
- it uses several datasets and several experiments,
- it runs the simulations in parallel threads,
- it gives standard errors and correlations.

It fits the measured data that the deck holds ([Experimental data](python.md#experimental-data)).
Each dataset must be bound to the quantity that it measures (`dataset.observable`, refer to
[What a dataset measures](python.md#what-a-dataset-measures)). The bundled decks with data are
already bound.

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

The numbers depend on the grid. A 12-cell bed is too coarse for a real fit. Read the result:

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
estimate, and the residuals below. The fit never changes the deck that you give to `calibrate`.

A parameter is a registry path. `sim.parameters(tunable_only=True)` lists them.

- A bare path, `sim.calibrate(["adsorbent[1].isotherm[CarbonDioxide].m2"])`, uses the suggested
  bounds of the registry.
- `cal.Parameter(path, lower, upper, scale="linear" or "log", shared=True, start=None)` sets them.
- The bounds and the start are in SI units, or they have their own unit, as everywhere in the
  package: `cal.Parameter("step[1].time", "10 min", "1 h")`,
  `cal.Parameter("step[1].time", 10, 60, unit="min")` or a pint quantity.
- The default start is the value in the deck.

### The objective

The objective is a weighted sum of squares over every measured point $k$ of every dataset $d$:

$$
S = \sum_k r_k^2, \qquad r_k = \sqrt{\frac{w_d}{n_d}}\;\frac{y_{sim}(x_k) - y_k}{s_k}
$$

| Symbol | Meaning |
|---|---|
| $S$ | The objective. `result.objective_trace` gives its value at each iteration. |
| $r_k$ | The weighted residual of point $k$ |
| $y_{sim}(x_k)$ | The simulated value, interpolated linearly at the measured $x_k$. A KPI is matched by cycle. |
| $y_k$ | The measured value |
| $s_k$ | The uncertainty of the point when the dataset gives one. If not, the range of the $y$ values of the dataset. Thus, datasets in different units are comparable. |
| $w_d$ | The weight of dataset $d$ |
| $n_d$ | The number of points of dataset $d$. Thus, a densely sampled curve does not have more weight than a sparse curve. |

The fit does not use points that the simulation does not cover, for example points measured after
the end of the simulated cycle. It counts them in `fit.skipped` and adds a note.

For a cyclic process that you measure one time in each cycle, refer to
[`examples/calibrate_cycle_kpis.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/calibrate_cycle_kpis.py).
It binds purity and recovery histories to KPI observables (`sk.Observable("recovery", "CarbonDioxide",
cycle_offset=-1)`, with x the cycle number). Then it fits two parameters of `Perez2019_A` to them.

### Several experiments: shared and per-case parameters

The calibration fits experiments at different conditions (flow rates, feed compositions) together
as *cases*.

- A **shared** parameter has one value for all cases, for example an isotherm capacity.
- A **per-case** parameter has one value for each case, for example a dispersion coefficient, which
  changes with the flow.

This example fits the three Ward 2022 breakthrough runs, with the outlet CO₂ and a thermocouple at
half weight:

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

This fit used 60 simulations (approximately 3 s on four threads).

- A case is a `cal.Case(sim, datasets, weight=, name=, cycles=, require_css=, settings=)`, a
  `(sim, [dataset names], weight)` tuple, or only a Simulation (all bound datasets).
- A per-case parameter can have bounds and a start for each case (`case_bounds=`, `case_start=`).
- `result.apply(i)` writes the values of case `i` into its deck. `result.calibrated()` gives one
  calibrated Simulation for each case.
- The fit does not change the deck. The shipped Ward decks use the values of the paper, with no
  fitted values (refer to [Validation](validation.md#ward-2022)). The example is a demonstration,
  not a recommendation.

[`examples/calibrate_ward_2022.py`](https://github.com/samaffleck/skarstrom/blob/main/examples/calibrate_ward_2022.py)
is a fuller fit of the three runs to the measured curves. It fits a shared q_s,2 and dispersion
factor and one inside heat transfer coefficient for each flow. It uses the digitising errors as
uncertainties. A notebook is `examples/notebooks/calibrate_ward_2022.ipynb`.

### Reading the standard errors and correlations

The standard errors come from the Jacobian $J$ at the estimate:

$$
\mathrm{cov} = \sigma^2 (J^\mathsf{T} J)^{-1}, \qquad \sigma^2 = \frac{S}{N - p}
$$

with $N$ residuals and $p$ estimated values. `result.sigma2` gives $\sigma^2$. When the datasets
give uncertainties, $\sigma^2$ near 1 means that the residuals agree with them. For a log-scale
parameter, the standard error is the value times the standard error of its logarithm.

- A **large relative error** (`est.relative_error`) means that the data almost do not fix the value.
  Fit fewer parameters, or add a dataset that responds to the parameter.
- A **correlation** near ±1 (`result.correlation`) means that two parameters change the fit in the
  same way. The data then fix only a combination of them (usually an isotherm capacity and
  affinity). Their individual standard errors are then large. Fix one of them, or add data at
  other conditions.
- A standard error of **NaN** means that the data do not depend on a parameter, or that
  $N \le p$. `result.notes` gives the cause.
- At a bound (`est.at_bound`), the standard error is only a local value. If the bound is not
  physical, make the bounds wider.

A fitted value also includes the effect of all other causes that move the measured curve, for
example the dead volume, the detector and the bed temperature. Thus, compare it with independent
data. For example, fit one flow rate and compare the result with a different flow rate.

### Bootstrap intervals

The Jacobian standard errors are a linearisation at the estimate. A residual bootstrap examines
them without that assumption (`uncertainty="bootstrap"`):

1. After the fit, the calibration makes `bootstrap_samples` synthetic datasets. Each is the fitted
   curve plus residuals that it draws with replacement from the residuals of the same dataset. It
   centres the residuals and multiplies them by $\sqrt{N/(N-p)}$.
2. It fits the model again to each synthetic dataset.
3. The spread of these values is the bootstrap standard error. Their percentiles give the interval.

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

Each new fit starts at the estimate, with the Jacobian that the fit already made there. It does
not more than `bootstrap_max_iterations` iterations (default 10). It starts warm from the cached
steady states near the estimate. Thus, it costs much less than the fit. But the full bootstrap
still costs approximately `bootstrap_samples` (default 100) short fits. Use it on a coarse grid,
or when you have doubts about the Jacobian errors.

- The draws use `bootstrap_seed` (default 1). The same seed gives the same intervals.
- `interval_level` (default 0.95) sets the interval.
- `result.table()` adds the bootstrap columns. `progress` reports each new fit
  (`info["bootstrap_sample"]`).
- The result always also gives the Jacobian errors and correlations.
- On the command line, use `--bootstrap N`, `--seed` and `--level`. In C++, use
  `Options::uncertainty`.

When the two do not agree, use the bootstrap interval:

- **A parameter at a bound.** The new fits can move only inwards. Thus, the interval is
  one-sided, and the Jacobian standard error is not a standard deviation. `result.notes` tells you.
- **Strongly correlated parameters.** The valley of the objective is curved. Thus, the linear
  ellipse has the wrong shape and size. Compare `result.bootstrap_correlation` with
  `result.correlation`.
- **A model that is far from linear over the interval.** An example is a capacity near the point
  where the breakthrough leaves the measured window.

`result.notes` identifies a parameter whose two standard errors are different by more than a
factor of 2.

Two limits apply to the two methods:

- The residuals of a time series are correlated in time. The residual bootstrap ignores this,
  because it draws points independently. Thus, the two methods give too small an uncertainty for a
  densely sampled curve.
- Neither includes the model error. An interval tells how well the data fix the value in this
  model. It does not tell how correct the model is.

### Choosing the method

| Option | Default | Meaning |
|---|---|---|
| `method="least_squares"` | yes | A bounded Levenberg–Marquardt method with a finite-difference Jacobian. Each Jacobian column is one run for each case that the parameter has an effect on. The columns run in parallel threads. It is the fast method from a satisfactory start, and the only method that gives standard errors during the fit. |
| `method="global"` | | A MaxLIPO search over the bounds, without derivatives. The cases of a candidate run in parallel. Use it when the start is poor or the objective can have several minima. |
| `global_evaluations` | 30 | The number of candidates of `method="global"` |
| `refine` | `False` | With `method="global"`, improve the best point with least squares. This also gives the standard errors. |
| `differences` | `"forward"` | `"central"` doubles the cost of each Jacobian. Use it for strongly correlated parameters: forward differences can stop the fit in the narrow valley of the objective. |
| `threads` | the cores minus one | The number of simulations at the same time |
| `max_simulations` | 500 | The run limit. One run of one case is one simulation. |
| `max_iterations` | 50 | The iteration limit of least squares |
| `ftol`, `xtol` | 1e-6 | Least squares stops when the objective or the values stop changing. |
| `fd_step` | 1e-3 | The finite-difference step, as a fraction of the range between the bounds (in the scale of the parameter) |
| `warm_start` | `True` | Start each run of a cyclic deck from the cyclic steady state of the nearest point already run |

```python
result = sim.calibrate([("adsorbent[1].isotherm[CarbonDioxide].m2", 4, 8)], method="global",
                       global_evaluations=4, threads=2)      # (path, lower, upper) also works
result.stop_reason                              # "global_done"
```

- `progress=f` calls `f(info)` after each iteration (`info["iteration"]`, `["objective"]`,
  `["values"]`, `["simulations"]`). Return `False` to stop.
- Ctrl-C stops the fit and raises `KeyboardInterrupt`.
- A `cal.CancelToken()` given as `cancel=` stops the fit from a different thread. The result is
  then the best point at that time (`result.cancelled`).
- With warm starts on a cyclic deck, make the CSS tolerance tighter in the `settings` of the case.
  Then the CSS tolerance does not add noise to the finite differences.

From a terminal, `skarstrom calibrate` does the same
([Command line](python.md#command-line)):

```bash
skarstrom examples copy Illustrative_Diluted_Bed .
skarstrom calibrate Illustrative_Diluted_Bed.json --set "layer[1].cells=12" \
    --param "adsorbent[1].isotherm[CarbonDioxide].m2:4:8" \
    --dataset "outlet_CO2_mole_fraction[-]_Qin=100[ccm]" \
    --max-simulations 20 --out calibrated.json --json fit.json -q
```

| Option | Meaning |
|---|---|
| `--param PATH[:LO:HI[:log]]` | A parameter (repeatable) |
| `--dataset NAME[:WEIGHT]` | A dataset (repeatable). The default is each bound dataset. |
| `--case OTHER.json` | One more case (repeatable) |
| `--method METHOD`, `--refine` | The method: `least_squares` or `global` |
| `--threads N`, `--max-simulations N`, `--cycles N` | The run policy |
| `--bootstrap N`, `--seed`, `--level` | Bootstrap intervals |
| `--set PATH=VALUE` | Changes the deck before the fit |
| `--out FILE` | Writes the calibrated deck |
| `--json FILE` | Writes the result |

The exit code is 1 if the fit fails.

### Calibration from C++

The engine object is `adsim/solver/calibration.h` (namespace `adsim::calibration`). The Python
API wraps it:

| Object | What it holds |
|---|---|
| `Case` | One experiment: the deck (`Case::FromFile(path)`, `Case::FromData(user_data)`, or the JSON text in `deck_json`), the datasets to fit (`Dataset("name", weight)` or `Dataset(index)`. Empty means each bound dataset.) and a run policy (`sensitivity::RunPolicy`: a cycle cap, whether a run must reach cyclic steady state, registry text sets applied before the parameters). CSS is not required by default. |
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

The deck and dataset names in the C++ example are only examples. The header documents each
option, the points that the simulation does not cover, the warm starts and the determinism. The
engine also has lower-level helpers for the extraction and the RMSE
(`adsim/solver/parameterisation.h`: `SimulatedSeries`, `CompareWithSimulation`,
`ExtractBulkTimeSeries`, `ComputeRMSE`). The front ends use them.

### Rolling your own

For an objective that the calibration object does not cover, put a run in an optimiser of your
choice. To read the simulated values of a bound dataset, use `dataset.simulated(sim)`. To compare,
use `dataset.compare(sim)`:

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

1. Search positive scale parameters in log space.
2. Before you fit a parameter, make sure that the objective responds to it.
3. Keep the number of runs small. Each run is a full simulation.
