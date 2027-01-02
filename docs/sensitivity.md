# Sensitivity Analysis and Error Bars

<!-- doc-setup
import skarstrom
from skarstrom import sensitivity as sa
sim = skarstrom.examples.Perez2019_A.load()
study = sa.Study(sim, [sa.relative("step[1].time", 0.10), sa.uniform("layer[1].bed_void_fraction", 0.39, 0.43)])
-->

This page describes the sensitivity studies of a deck: the inputs and their distributions, the outputs, the Python, command-line and C++ interfaces, and how to read the results. Read [Python and the Command Line](python.md#parameter-paths) for the parameter paths and [Performance Metrics](performance-metrics.md) for the KPIs first.

A sensitivity study answers two questions about a deck:

1. **Which inputs have an effect?** The uncertain inputs are, for example, step times, flows, bed voidage and isotherm constants. Which of them change purity, recovery, productivity and energy? Which of them can you ignore?
2. **How accurate are the KPIs?** Each input is known only within a range. What range must each KPI then have? These ranges are the error bars.

Skarstrom answers the two questions in two stages. This is the method that Saltelli et al. recommend for slow models (*Global Sensitivity Analysis: The Primer*, Wiley 2008, [doi:10.1002/9780470725184](https://doi.org/10.1002/9780470725184)):

| Stage | Method | Runs | Answers |
|---|---|---|---|
| Screening | Morris elementary effects | trajectories × (inputs + 1), for example 10 × 11 = 110 | Which inputs have an effect, and whether each input acts alone |
| Propagation | Monte Carlo with Latin hypercube sampling | 100–400, independent of the number of inputs | The spread of the KPIs: the median, the 90 % band and the share of each input |

The two stages change several inputs together. A classic parametric study changes one input at a time around the nominal design. It looks only along a few straight lines through the design space. Thus, it does not see an input whose effect depends on the other inputs.

## Describing the inputs

Each input is a parameter path (refer to [Python and the Command Line](python.md#parameter-paths)) with a distribution. The values are in the SI unit of the parameter.

| Distribution | Python | CLI `--input PATH=` | Use for |
|---|---|---|---|
| uniform ± fraction | `sa.relative(path, 0.1)` | `10%` | An operating value that you know to ±10 % |
| uniform | `sa.uniform(path, lo, hi)` | `LO:HI` | A value in a range |
| triangular | `sa.triangular(path, lo, mode, hi)` | `triangular:LO:MODE:HI` | A range with a most probable value |
| normal | `sa.normal(path, mean, sd, lower=None, upper=None)` | `normal:MEAN:SD[:LO:HI]` | A measured or fitted value and its standard error. `lower` and `upper` truncate the distribution. In the CLI, leave a bound empty to omit it. |

Rules for the inputs:

- The parameter must be tunable. `skarstrom params deck.json` lists the tunable parameters.
- A value that is a formula of user variables is not tunable. Change the variable instead.
- Example: the blend of a [mixed layer](mixed-layers.md). Write the mass fractions of the layer as `x` and `1 - x` over a deck variable `x`. The input is then `sa.uniform("variable[x]", 0.6, 0.9)` (CLI `--input "variable[x]=0.6:0.9"`). The sum of the fractions stays 1 ([Matching Another Model](model-conventions.md#densities-and-voidages)).
- The study treats the inputs as independent. Isotherm constants that come from one fit are correlated. If each has its own standard error, the study gives a spread that is a little too large. The engine does not have a joint treatment yet.

The ranges set the answer. Record the source of each range. The error bars include only the uncertain inputs. They do not include the model error (refer to [Validation](validation.md)).

## Running a study in Python

<!-- long: 50 + 100..400 cycle simulations -->
```python
import skarstrom
from skarstrom import sensitivity as sa

sim = skarstrom.examples.Perez2019_A.load()
study = sa.Study(sim, [
    sa.relative("step[1].time", 0.10),
    sa.relative("endpoint[1].velocity", 0.05),
    sa.uniform("layer[1].bed_void_fraction", 0.39, 0.43),
    sa.normal("adsorbent[1].isotherm[CarbonDioxide].b1", 3.934e-7, 0.2e-7, lower=0),
], settings={"css.state_tolerance": 5e-6}, workers=4)   # the deck checks CSS by the end-of-cycle state

screen = study.screen(trajectories=10)       # 10 x (4 + 1) = 50 runs
print(screen.table())                        # mu*, its 95 % interval, mu, sigma
keep = screen.important(threshold=0.1)       # inputs with mu* >= 10 % of the largest

spread = study.propagate(inputs=keep)        # 100 runs, then +50 until converged (max 400)
print(spread.table(nominal=True))            # nominal, mean, sd, p05, p50, p95, converged, valid
print(spread.shares())                       # each input's share of each output's spread
spread.save("perez_spread.json")             # study, every run and the results
```

The arguments of `sa.Study(sim, inputs, ...)` (`python/src/skarstrom/sensitivity.py`):

| Argument | Default | Meaning |
|---|---|---|
| `outputs` | refer to [Outputs](#outputs) | `"Component.kpi"` names, or step outputs |
| `settings` | none | Registry paths and values that the study applies to each run, for example a tighter CSS tolerance |
| `require_css` | `True` | Count only the runs that reach cyclic steady state |
| `cycles` | the deck's | The cycle limit of each run |
| `seed` | 1 | The random seed. The same seed gives the same study on all platforms. |
| `workers` | 1 | The number of processes |
| `threads` | `None` | The number of threads for a batch. Refer to [Threads](#threads-repeatable-parallel-runs). |
| `warm_start` | `True` | Start each run from the nearest cyclic steady state that the study has |
| `trajectories`, `levels`, `threshold` | 10, 4, 0.1 | The screening sizes |
| `runs`, `batch`, `max_runs`, `rel_tol` | 100, 50, 400, 0.1 | The propagation sizes |
| `bootstrap` | 1000 | The bootstrap samples of the two analyses |

`spread.table(nominal=True)` also has the columns `p05_low`, `p05_high`, `p95_low`, `p95_high` (the 95 % intervals of the percentiles), `min`, `max`, `missing` and `r2`. `nominal=True` makes one more run, without changes to the inputs. To stop a study, push Ctrl-C.

### Outputs

An output is a `"Component.kpi"` name. `sa.kpi_names()` lists the KPIs.

- **Default outputs.** For each tracked component: `purity`, `recovery`, `productivity_mass` and `energy_consumption`. If a step supplies heat, the study also adds `thermal_energy` (last). A step supplies heat when it has an enabled energy source with positive power, an enabled heating medium or a buffer-tank inlet with its heater on (`sensitivity::DeckSuppliesHeat`, `DefaultOutputs` in `core/src/solver/sensitivity.cpp`). Thus, a PSA deck has four default outputs for each component and a TSA deck has five.
- **Reaction KPIs.** `conversion`, `selectivity`, `reaction_yield`, `space_time_yield` and `peak_temperature` (refer to [Reactions](reactions.md) and [Reaction KPIs](performance-metrics.md#reaction-kpis)). Conversion and peak temperature are defined on the key reactant of the reaction KPI configuration of the deck. Selectivity, yield and space-time yield are defined on each product. The value is NaN on other components and on a deck without reactions.
- **Liquid breakthrough KPIs.** `bed_volumes_treated`, `bv10`, `bv50` and `carbon_use_rate`. The value is `nan` on a gas deck (refer to [Performance metrics](performance-metrics.md#breakthrough-kpis-of-a-liquid-deck)).
- **Drying KPIs.** *New in 0.31.* `product_water_ppmv`, `product_dew_point`, `dew_point_mean` and `dew_point_max`, and the dew points with `_atm`. The value is `nan` without water in the product gas (refer to [Drying KPIs](performance-metrics.md#drying-kpis)).
- **Plant-size KPIs.** *New in 0.32.* `plant_trains` and the other `plant_*` KPIs. The value is `nan` without the `kpi.plant.*` inputs (refer to [Plant size](performance-metrics.md#plant-size)).
- **Step-end pressures.** The output is `"step[<ID or name>].end_pressure_bottom"`, and also `_top`, `_min`, `_mean` and `_max` (`sa.step_output_names()`). Refer to [Step-end pressures](performance-metrics.md#step-end-pressures).

### Threads: repeatable parallel runs

!!! note "New in 0.21"
    `threads=` in `sa.Study`, and `sa::EvaluateSamples` in C++.

`threads=k` runs each group of runs of a study as one batch on `k` threads of this process. A group is the trajectories of the screening, or one batch of the propagation. The batch rule:

1. Each run of a batch does a warm start from the states that the study cached before the batch started.
2. After the batch, the study caches the states of the batch, in run order.

Thus, all values `threads >= 1` give the same samples, bit for bit. The states belong to the study. A new study with the same set-up thus gives the same samples. The default (`threads=None`) makes one run at a time, and each run does a warm start from all earlier runs. With `warm_start=True`, the samples of the two modes can be different at the level of the CSS tolerance.

`workers` and `threads` do different jobs:

- `workers` runs that number of processes. Each process has its own warm-start states, so the starts depend on the scheduling.
- `threads` shares one set of states in one process, with the batch rule above.

Do not use the two together: `sa.Study` refuses it. The study reports progress after each batch. The command line has no `--threads` option.

<!-- long: 50 cycle simulations -->
```python
study = sa.Study(sim, [sa.relative("step[1].time", 0.10), sa.relative("endpoint[1].velocity", 0.05)],
                 settings={"css.state_tolerance": 5e-6}, threads=4)
screen = study.screen(trajectories=10)   # the same table with threads=1 or threads=8
```

## Running a study from the command line

<!-- long: runs a full screening and propagation -->
```bash
skarstrom sensitivity Perez2019_A \
    --input "step[1].time=10%" --input "layer[1].bed_void_fraction=0.39:0.43" \
    --input "adsorbent[1].isotherm[CarbonDioxide].b1=normal:3.934e-7:2e-8:0:" \
    --output CarbonDioxide.purity --output CarbonDioxide.recovery \
    --setting css.state_tolerance=5e-6 --workers 4 --save study.json
```

The options of `skarstrom sensitivity`:

| Option | Meaning |
|---|---|
| `--input PATH=SPEC` | An uncertain input (repeatable). Refer to [Describing the inputs](#describing-the-inputs). |
| `--output COMPONENT.KPI` | An output (repeatable). The default is the [default outputs](#outputs). |
| `--method METHOD` | `screen`, `propagate` or `both`. `both` (the default) screens all inputs. Then it propagates the inputs whose μ\* reaches `--threshold` (default 0.1) of the largest μ\*. `screen` or `propagate` runs one stage. |
| `--trajectories`, `--levels`, `--threshold` | The screening sizes |
| `--runs`, `--batch`, `--max-runs`, `--rel-tol` | The propagation sizes |
| `--setting PATH=VALUE` | Applied to each run and recorded with the study (repeatable) |
| `--set PATH=VALUE` | Changes the deck before the study (repeatable) |
| `--cycles N` | The cycle limit of each run |
| `--no-require-css` | Also count the runs that stop at the cycle limit without CSS |
| `--no-warm-start` | Start each run from the initial conditions of the deck |
| `--seed N` | The random seed (default 1) |
| `--workers N` | The number of processes (default 1) |
| `--save FILE` | Write the study, each run and the results as JSON |
| `--json` | Print the study and the results as JSON |
| `-q` | No progress line |

## Saving a study with the deck

The deck keeps the set-up of a study (`Sensitivity_Study`):

- the inputs and their distributions,
- the outputs,
- the run policy (`require_css`, `cycles`, `settings`),
- the seed,
- the screening sizes (`trajectories`, `levels`, `threshold`),
- the propagation sizes (`runs`, `batch`, `max_runs`, `rel_tol`),
- `bootstrap`.

The deck does not keep the runs and the results. To keep them, use `--save` or `.save()`.

```python
study.save_to(sim)          # into the deck in memory
sim.save("perez_study.json")

study = sa.Study.from_deck(skarstrom.Simulation("perez_study.json"), workers=4)
study = sa.Study.from_deck(sim, seed=2)   # any saved value can be overridden
```

Rules for a saved study:

- `skarstrom sensitivity perez_study.json` without `--input` runs the saved study. An option on the command line replaces the saved value.
- The deck keeps a relative range (`relative(path, 0.1)`, `PATH=10%`) as its bounds. Thus, the range does not move if you change the value in the deck later.
- If the study uses the default outputs, the deck keeps the default. The outputs then follow the tracked components of the deck.
- An input whose parameter is no longer in the deck stays in the saved study. So does an output whose component is no longer tracked. The study check reports them. The study never removes them silently.
- Save the inputs by their registry path (`step[1].time`), not by an alias (`step[Feed].time`). The path stays correct when you change the name of a step.
- A deck that has no saved study loads without a study. `Study.from_deck` then gives a ValueError.

## Reading the results

**Screening.** For each input and output:

| Value | Meaning |
|---|---|
| **μ\*** (mu-star) | The ranking of the inputs, in the unit of the output. It is the usual change of the KPI when the input moves across its full range. You can keep an input with μ\* near zero at its nominal value. |
| **σ** (sigma) | How much that effect changes between different points of the ranges. If σ is small compared with μ\*, the input acts alone and approximately linearly. If σ is approximately equal to μ\* or larger, its effect depends on the other inputs, or it is not linear. |
| **μ** | The signed mean. It gives the direction of the effect, when the direction is always the same. |

**Propagation.** For each output:

| Value | Meaning |
|---|---|
| **p05, p50, p95** | The 5th, 50th and 95th percentiles of the KPI over the runs. Give the KPI as the median with the 90 % band p05–p95. |
| **converged** | Each percentile is known to within `rel_tol` (default 10 %) of the width of the band, from a bootstrap. The study adds runs in batches until each output converges or the study reaches `max_runs`. |
| **shares** | The share of each input in the spread of the output, from a regression on ranks. The sum of the shares is `r2`. If `r2` is much less than 1, the inputs act through interactions, and the shares do not explain all of the spread. |

## Rules that keep the numbers honest

- **Each run must reach cyclic steady state.**
    - A run that stops at the cycle limit is not settled. The difference would look like sensitivity. With `require_css=True` (the default), the study does not accept such runs.
    - Use `settings` to make the CSS tolerance of the CSS method of the deck tighter. The remaining drift must stay much smaller than the effects that you measure ([Cyclic Steady State](cyclic-steady-state.md#state-test)).
    - For End-of-cycle state (the default method), use `css.state_tolerance`. For the deprecated molar profile, use `css.molar_relative_tolerance`.
    - The deprecated mass-balance methods stop on the balance. You cannot make the balance tighter than its floor. Thus, change such a deck to `"css.method": 4`.
    - A deck without a CSS check (`css.method` none) needs one. Use, for example, `settings={"css.method": 4}` (End-of-cycle state). Without a check, `CheckStudy` refuses a study with `require_css=True`.
- **The study reports failed runs. It never removes them silently.** `failed` and `warnings` give the number of runs that the study did not count, and why. Failures usually occur together in one corner of the ranges. The results then describe only the remaining part of the ranges.
- **The runs do a warm start by default.**
    - Each run starts from the cyclic steady state of the nearest earlier run, in the probability coordinates of the inputs. The nominal run is at the median.
    - This saves cycles. Warm and cold runs stop at the same cyclic steady state within the bound of the CSS tolerance, not bit for bit (measured in [Cyclic Steady State](cyclic-steady-state.md#warm-started-optimisation-and-studies)).
    - With `workers > 1`, each process keeps its own states. Thus, the start of each run depends on the scheduling.
    - For runs that you can repeat exactly, use `warm_start=False` (CLI `--no-warm-start`), or use `threads` ([Threads](#threads-repeatable-parallel-runs)).
    - Each sample records `warm`, `cycles_run` and a `note` when the study did not do a warm start.
- **Fixed-cycle screening** (`require_css=False`, `cycles=N`) is satisfactory for a quick ranking when each run has the same number of cycles. Do not use it for error bars.

## The C++ API

The engine plans the runs and analyses the results. The caller does the runs. Thus, the runs can go to any number of processes or web workers. All of the API is in `adsim/solver/sensitivity.h` (namespace `adsim::sensitivity`):

```cpp
#include "adsim/solver/sensitivity.h"
namespace sa = adsim::sensitivity;

std::vector<sa::Input> inputs = {sa::Relative("step[1].time", 99.0, 0.1),
                                 sa::Uniform("layer[1].bed_void_fraction", 0.39, 0.43)};
std::vector<sa::Output> outputs = {sa::ParseOutput("CarbonDioxide.purity")};
sa::CheckStudy(deck_json, inputs, outputs);

sa::Plan plan = sa::MorrisPlan(inputs, 10);        // or sa::MonteCarloPlan(inputs, 100, seed, batch)
std::vector<std::vector<double>> y;
for (const auto& row : plan.values)
  y.push_back(sa::EvaluateSample(deck_json, inputs, row, outputs).outputs);
sa::MorrisResult m = sa::AnalyseMorris(plan, {"CarbonDioxide.purity"}, y);
```

| Function | What it does |
|---|---|
| `CheckStudy(deck_json, inputs, outputs, policy)` | Throws `std::invalid_argument` before any run when an input is not valid or not tunable, an output is unknown or its component is not tracked, or the policy requires CSS and the deck has no CSS check |
| `MorrisPlan`, `MonteCarloPlan` | The rows of a study (`Plan::values`) and their probability coordinates (`Plan::u`) |
| `EvaluateSample(deck_json, inputs, row, outputs, policy, cancel)` | One run on a new copy of the deck. It does not throw for a failed run: the failure is in the outcome. |
| `EvaluateSamples(deck_json, inputs, rows, outputs, policy, cancel, &cache, keys, threads)` | A list of rows as one batch on `threads` threads, with the batch rule of [Threads](#threads-repeatable-parallel-runs). It throws for the first row, in order, that it cannot set up. `cancel` is polled from several threads, so it must be thread-safe. A parameter sweep or a grid study uses the same call: the rows are the grid points. *New in 0.21.* |
| `AnalyseMorris(plan, names, y)` | The screening analysis |
| `AnalyseMonteCarlo(inputs, values, names, y, seed, bootstrap, rel_tol)` | The propagation analysis. It takes the runs of all batches, stacked. |
| `StudyOutputs(study, data)` | The outputs of a saved study, or the default outputs of the deck when the study names none |
| `CheckStudy(deck_json, study)` | Checks a saved study |

To do a warm start, keep one `CycleStateCache` (made without bounds, in `adsim/solver/state_cache.h`) for each worker. Give it to the run with the probability coordinates of the run: `sa::EvaluateSample(deck_json, inputs, plan.values[r], outputs, policy, {}, &cache, plan.u[r])`. The run starts from the cached state nearest to `plan.u[r]`, and the cache keeps the final state of the run under `plan.u[r]`.

The study that a deck keeps is `UserData::sensitivity_study` (`sa::Study`, in `adsim/solver/sensitivity_study.h`). The plans use `std::mt19937_64`, and the engine makes each random draw. Thus, a seed gives the same runs in native code, in the Python wheels and in WebAssembly.
