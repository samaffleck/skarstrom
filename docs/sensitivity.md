# Sensitivity Analysis and Error Bars

<!-- doc-setup
import skarstrom
from skarstrom import sensitivity as sa
sim = skarstrom.examples.Perez2019_A.load()
study = sa.Study(sim, [sa.relative("step[1].time", 0.10), sa.uniform("layer[1].bed_void_fraction", 0.39, 0.43)])
-->

A sensitivity study answers two questions about a deck:

1. **Which inputs matter?** Of the uncertain inputs (step times, flows, bed voidage, isotherm constants...), which ones move purity, recovery, productivity and energy, and which can be left alone?
2. **How sure are the KPIs?** If each input is only known within some range, what range should each KPI be quoted with? These are the error bars.

Skarstrom answers them in two stages, the approach recommended for slow models (Saltelli et al., *Global Sensitivity Analysis: The Primer*, Wiley 2008, [doi:10.1002/9780470725184](https://doi.org/10.1002/9780470725184)):

| Stage | Method | Runs | Answers |
|---|---|---|---|
| Screening | Morris elementary effects | trajectories × (inputs + 1), e.g. 10 × 11 = 110 | which inputs matter, and whether they act alone |
| Propagation | Monte Carlo with Latin hypercube sampling | 100–400, independent of the number of inputs | the KPIs' spread: median, 90 % band, each input's share |

Both vary several inputs together. Changing one input at a time around the nominal design (a classic parametric study) only looks along a few straight lines through the design space and misses inputs whose effect depends on the others.

## Describing the inputs

Each input is a parameter path (see [Python and the Command Line](python.md#parameter-paths)) with a distribution, in the parameter's SI unit:

| Distribution | Python | CLI `--input PATH=` | Use for |
|---|---|---|---|
| uniform ± fraction | `sa.relative(path, 0.1)` | `10%` | an operating value known to ±10 % |
| uniform | `sa.uniform(path, lo, hi)` | `LO:HI` | a value somewhere in a range |
| triangular | `sa.triangular(path, lo, mode, hi)` | `triangular:LO:MODE:HI` | a range with a most likely value |
| normal | `sa.normal(path, mean, sd, lower=None, upper=None)` | `normal:MEAN:SD[:LO:HI]` | a measured or fitted value and its standard error |

The parameter must be tunable (`skarstrom params deck.json` lists those). A value written as a formula of user variables is not: vary the variable instead. This is how a study varies the blend of a mixed layer: with the layer's mass fractions written as `x` and `1 - x` over a deck variable `x`, the input is `sa.uniform("variable[x]", 0.6, 0.9)` (CLI `--input "variable[x]=0.6:0.9"`) and the fractions keep summing to 1 ([Matching Another Model](model-conventions.md#densities-and-voidages)). Inputs are independent. Isotherm constants fitted together are correlated, so giving each its own standard error overstates the spread a little; a joint treatment is planned.

The ranges decide the answer. Record where each came from, and remember that the error bars cover uncertain inputs only, not model error (see [Validation](validation.md)).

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

`outputs` (default: purity, recovery, mass productivity and specific energy of every tracked component, plus `thermal_energy` when a step supplies heat) are `"Component.kpi"` names; `sa.kpi_names()` lists the KPIs. The reaction KPIs `conversion`, `selectivity`, `reaction_yield`, `space_time_yield` and `peak_temperature` (see [Reactions](reactions.md)) are outputs too, and so are the liquid breakthrough KPIs `bed_volumes_treated`, `bv10`, `bv50` and `carbon_use_rate` (*New in 0.19*; `nan` on a gas deck, see [Performance metrics](performance-metrics.md#breakthrough-kpis-of-a-liquid-deck)). Each reaction KPI is defined on the key reactant (conversion, peak temperature) or on a product (selectivity, yield, space-time yield) of the deck's reaction KPI configuration, and is NaN on other components and on a deck without reactions. *New in NEXT.* A step supplies heat when it has an enabled energy source with positive power or an enabled heating medium; a PSA deck keeps four default outputs and a TSA deck gets five. *New in NEXT.* A step-end pressure is the output `"step[<ID or name>].end_pressure_bottom"` (`_top`, `_min`, `_mean`, `_max`; `sa.step_output_names()`; *New in 0.9*, see [Step-end pressures](performance-metrics.md#step-end-pressures)). `workers` runs that many processes. `seed` (default 1) makes a study repeatable on any platform. Ctrl-C stops a study.

### Threads: repeatable parallel runs

!!! note "New in 0.21"
    `threads=` in `sa.Study`; `sa::EvaluateSamples` in C++.

`threads=k` runs each group of runs of a study (the screening's trajectories, each propagation batch) as one batch on `k` threads of this process. Every run of a batch warm-starts from the states cached before the batch began, and the batch's states are cached after it, in run order. Thus any `threads >= 1` gives the same samples, bit for bit. The states belong to the study, so a new study with the same set-up repeats them. With `warm_start=True` the samples can differ from those of the default (one run at a time, each warm-started from every earlier run) at the level of the CSS tolerance.

`workers` and `threads` do different jobs. `workers` runs that many processes, each with its own warm-start states, so the starts depend on scheduling. `threads` shares one set of states in one process, with the batch rule above. Do not combine them. Progress is reported after each batch.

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

`--method both` (the default) screens all inputs, then propagates those whose μ\* reaches `--threshold` (0.1) of the largest; `screen` or `propagate` runs one stage. `--json` prints everything as JSON.

## Saving a study with the deck

A study's set-up is saved in the deck (`Sensitivity_Study`): its inputs and their distributions, the outputs, the run policy (`require_css`, `cycles`, `settings`), the seed and the sizes of both stages (`trajectories`, `levels`, `threshold`; `runs`, `batch`, `max_runs`, `rel_tol`; `bootstrap`). Its runs and results are not: save those with `--save` or `.save()`.

```python
study.save_to(sim)          # into the deck in memory
sim.save("perez_study.json")

study = sa.Study.from_deck(skarstrom.Simulation("perez_study.json"), workers=4)
study = sa.Study.from_deck(sim, seed=2)   # any saved value can be overridden
```

`skarstrom sensitivity perez_study.json` with no `--input` runs the saved study, and any option given on the command line overrides the saved value. A relative range (`relative(path, 0.1)`, `PATH=10%`) is saved as its bounds, so it does not move if the deck's value is changed later. Outputs left to the default are saved as the default and follow the deck's tracked components. An input whose parameter was later removed from the deck, or an output whose component is no longer tracked, stays in the saved study and is reported when the study is checked; it is never dropped silently. Save inputs by their registry path (`step[1].time`), which survives renaming a step, rather than by an alias (`step[Feed].time`). Decks saved before this existed load with no study.

## Reading the results

**Screening.** For each input and output:

- **μ\*** (mu-star) ranks the inputs. It is in the output's units: the typical change of the KPI when the input moves across its whole range. An input with a μ\* near zero can be fixed at its nominal value.
- **σ** (sigma) is how much that effect changes from one point of the ranges to another. σ small next to μ\*: the input acts alone and roughly linearly. σ comparable to or larger than μ\*: its effect depends on the other inputs, or is curved.
- **μ** is the signed mean: the direction of the effect, when it is consistent.

**Propagation.** For each output:

- **p05, p50, p95**: the 5th, 50th and 95th percentiles of the KPI over the runs. Quote the KPI as the median with the 90 % band p05–p95.
- **converged**: each percentile is known to within `rel_tol` (10 %) of the band's width (from a bootstrap). Runs are added in batches until every output converges or `max_runs` is reached.
- **shares**: each input's share of the output's spread, from a regression on ranks; they add up to `r2`. An `r2` well below 1 means the inputs act through interactions, and the shares are only part of the story.

## Rules that keep the numbers honest

- **Every run must reach cyclic steady state.** A run that stops at the cycle limit is not settled, and the difference would read as sensitivity. Such runs are counted as not accepted (`require_css=True`, the default). Tighten the CSS tolerance of the deck's CSS method for a study with `settings` (`css.state_tolerance` for End-of-cycle state, the default; `css.molar_relative_tolerance` for the deprecated molar profile; the deprecated mass-balance methods stop on the balance, which cannot be tightened past its floor, so switch such a deck to `"css.method": 4`), so that the remaining drift stays well below the effects being measured ([Cyclic Steady State](cyclic-steady-state.md#state-test)). A deck with no CSS check (`css.method` none) needs one switched on, e.g. `settings={"css.method": 4}` (End-of-cycle state).
- **Failed runs are reported, never dropped silently.** `failed` and `warnings` say how many runs did not count and why. Failures tend to cluster in one corner of the ranges, so the results then describe the rest of it.
- **Runs are warm-started by default.** Each run starts from the cyclic steady state of the nearest run made so far, in the inputs' probability coordinates (the nominal run sits at the median). This saves cycles; warm and cold runs stop at the same cyclic steady state to within the CSS tolerance's bound, not bit for bit (measured in [Cyclic Steady State](cyclic-steady-state.md#warm-started-optimisation-and-studies)). With `workers > 1` each process keeps its own states, so which run starts from which depends on scheduling. For runs that are exactly repeatable, pass `warm_start=False` (CLI `--no-warm-start`), or use `threads` (below). Each sample records `warm`, `cycles_run` and a `note` when a warm start was skipped.
- **Fixed-cycle screening** (`require_css=False`, `cycles=N`) is fine for a quick ranking when every run gets the same number of cycles. Do not use it for error bars.

## The C++ API

The engine plans the runs and analyses the results; the caller executes them, so runs can go to any number of processes or web workers. Everything is in `adsim/solver/sensitivity.h`:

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

`sa::EvaluateSamples(deck_json, inputs, rows, outputs, policy, cancel, &cache, keys, threads)` runs a list of rows as one batch on `threads` threads, with the batch rule of [Threads](#threads-repeatable-parallel-runs). It throws for the first row, in order, that cannot be set up. `cancel` is polled from several threads, so it must be thread-safe. A parameter sweep or grid study is the same call: the rows are the grid points (*new in 0.21*).

To warm-start the runs, keep a `CycleStateCache` (made without bounds; `adsim/solver/state_cache.h`) per worker and pass it with the run's probability coordinates: `sa::EvaluateSample(deck_json, inputs, plan.values[r], outputs, policy, {}, &cache, plan.u[r])`. The run starts from the cached state nearest to `plan.u[r]` and its own state is cached under it.

`AnalyseMonteCarlo(inputs, values, names, y)` takes the runs of every batch stacked. The study saved with a deck is `UserData::sensitivity_study` (`sa::Study`, in `adsim/solver/sensitivity_study.h`); `sa::CheckStudy(deck_json, study)` checks it, and `sa::StudyOutputs(study, data)` gives its outputs (the deck's defaults when it names none). Plans use `std::mt19937_64` with every draw done by the engine, so a seed gives the same runs natively, in the Python wheels and in WebAssembly.
