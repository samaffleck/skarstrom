# Cycles and Initial Conditions

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
-->

This page describes the cycle of a deck: its steps, the number of cycles and the step times. It also describes steps that end on a pressure, and the initial conditions of the bed. Read [Boundary Conditions](boundary-conditions.md) next for the two ends of each step. Read [Connecting Beds](connecting-beds.md) for multi-bed processes and [Cyclic Steady State](cyclic-steady-state.md) for the stop test.

A **cycle** is the sequence of operating steps that a bed repeats, for example feed, blowdown, purge and pressurisation. In the engine, a cycle is a list of **steps**. Each step has a duration and two [boundary conditions](boundary-conditions.md). The solver runs the steps in order, then starts the list again. The cycle of a deck also holds the [connections between steps](connecting-beds.md) and the KPI configuration of the [performance metrics](performance-metrics.md).

**Source files.**

| Item | File and function |
|---|---|
| Cycle, step list, step time mode, checks | `core/include/adsim/solver/cycle.h` (`Cycle`, `StepTimeMode`), `core/src/solver/cycle.cpp` (`Cycle::PerformChecks`) |
| Step, end condition, heating medium, isotherm branch | `core/include/adsim/boundary_conditions/step.h` (`Step`, `StepEndCondition`, `HeatingMedium`, `IsothermBranch`) |
| Step-end pressures and measured step lengths | `core/include/adsim/solver/step_end_pressure.h` (`StepEndPressure`) |
| Initial conditions | `core/include/adsim/solver/initial_conditions.h` (`InitialConditions`), `core/src/solver/initial_conditions.cpp` |
| Initial loading of the solid | `core/src/equations/equation.cpp` (`Equations::SetAdsorbedPhaseInitialConditions`) |
| Parameter paths | `core/src/parameters/parameter_registry.cpp` (`AddCycle`, `AddStep`, `AddEndCondition`, `AddInitialConditions`) |

### Symbols

| Symbol | Description | Unit |
|--------|-------------|------|
| $z$ | Axial position in the column | m |
| $L$ | Length of the column | m |
| $t$ | Time from the start of the run | s |
| $t_k$ | Time of step $k$ (`step[ID].time`) | s |
| $f_k$ | Fraction of the cycle time for step $k$ (`step[ID].fraction`) | - |
| $t_\text{cycle}$ | Cycle time | s |

!!! tip "Start from a template"
    `data/cycles/` holds ready-made cycles: `breakthrough.json`, `4_step_vpsa.json`, `4_step_vpsa_lpp.json` (with light-product pressurisation), `skarstrom_cycle.json` and `6_step_vpsa_rinse.json`. The test `core/test/unit/test_cycle_designs.cpp` writes these files. This test is also the clearest example of how to build a cycle in C++. To load a template, call `adsim::LoadCycleFromJSON` (`cycle.h`). The [example decks](examples.md) are complete processes that you can change.

---

## Steps

Each step has a **name**, a stable **ID** and two boundary conditions:

- The **Top** boundary is at $z = L$ (the far end of the column).
- The **Bottom** boundary is at $z = 0$ (the near end).

A step can also have these items:

- An [energy source](energy-balance.md) on a layer, for heating or cooling (`step[ID].energy[LAYER].enabled`, `.power` in W).
- A [heating medium](wall-energy-balance.md#heating-medium-jacket) on the outer face of the wall (`step[ID].medium.*`).
- An isotherm branch for [isotherm hysteresis](isotherms.md) (`step[ID].isotherm_branch`: `adsorption`, the default, or `desorption`).
- An [end condition](#ending-a-step-on-a-pressure) on a pressure (`step[ID].end_condition.*`).

In C++, edit a cycle with `Cycle::AddStep`, `Cycle::GetStep`, `Cycle::DuplicateStep` and the boundary-condition factories. `DuplicateStep` copies a step with its settings, names the copy `"<name> (copy)"` and clears the connections of the copy. In Python, the values of the steps are parameters:

```python
sim.steps                          # ['Feed', 'Blowdown', 'Evacuation', 'Pressurisation']
sim["step[Feed].time"] = 60.0      # by name (alias) ...
sim["step[1].time"] = 60.0         # ... or by the step's stable ID
```

`Cycle::PerformChecks` examines the cycle before a run. The run stops with a message if one of these rules is not true:

1. The cycle has at least one step.
2. The time of each step is more than zero.
3. Each step name is unique.
4. Each step has a top and a bottom boundary condition.
5. The two boundaries of a step are not both **inlets**. One boundary must be an outlet or a closed end.
6. The top and bottom boundaries of a step are at different ends of the column.
7. In `fraction` mode, the step fractions sum to 1 (tolerance $10^{-6}$).
8. Two connected steps have the same step time (see [Connecting Beds](connecting-beds.md)).
9. A step that [ends on a pressure](#ending-a-step-on-a-pressure) has a positive end pressure and no connected stream, and the cycle is not in `fraction` mode.

## Number of cycles

A PSA or TSA process must run many cycles before it settles into a repeated pattern. The **number of cycles** of the deck (`cycle.number_of_cycles`, integer, default 1) is the number of times that the solver runs the full step sequence. The total simulated time is the cycle time multiplied by the number of cycles.

`sim.run(cycles=N)` and `skarstrom run --cycles N` replace the number of cycles for that run only. The run does not write $N$ into the deck.

Do not guess the number of cycles. Let the solver stop when the bed does not change from one cycle to the next (see [Cyclic Steady State](cyclic-steady-state.md)). The number of cycles is then an upper limit.

## Step timing

The **step time mode** (`cycle.step_time_mode`) sets how the deck gives the step durations:

| Mode | Value | Parameters | Cycle time |
|---|---|---|---|
| Absolute (default) | `time` | `step[ID].time` [s] for each step | $t_\text{cycle} = \sum_k t_k$ |
| Fraction | `fraction` | `cycle.total_time` [s] (default 100 s) and `step[ID].fraction` [-] for each step | $t_\text{cycle}$ = `cycle.total_time`, and $t_k = f_k \, t_\text{cycle}$ |

- In `fraction` mode the fractions must sum to 1. To scale the full cycle, change one number: `cycle.total_time`.
- The registry lists `step[ID].time` only in `time` mode, and `step[ID].fraction` and `cycle.total_time` only in `fraction` mode.
- The default step time is 100 s.

Step times are expressions. Thus two steps can share a [user variable](global-variables.md): `sim["step[Rinse].time"] = "t_feed"`.

## Ending a step on a pressure

Many lab and plant cycles end a blowdown, an evacuation or a pressurisation when the column reaches a set pressure, not after a set time. A step in the engine can do the same. The step ends when the pressure at a bed end reaches its **end pressure**. The step time is then the **maximum time** of the step. If the step does not reach the end pressure, it ends at its maximum time.

```python
evac = sim.steps["Evacuation"]
evac.end_on_pressure(5e3, location="bottom", max_time=300)   # falls to 5 kPa, at most 300 s
sim.steps["Pressurisation"].end_on_pressure(0.95e5, location="top", direction="rising", max_time=60)
```

The end condition has these settings:

| Setting | Python argument | Parameter path | Values | Default |
|---|---|---|---|---|
| Enabled | (set by `end_on_pressure`) | `step[ID].end_condition.enabled` | `true`, `false` | `false` |
| Bed end | `location` | `step[ID].end_condition.bed_end` | `bottom`, `top` | `bottom` |
| Direction | `direction` | `step[ID].end_condition.direction` | `auto`, `rising`, `falling` | `auto` |
| End pressure | `pressure` (first argument) | `step[ID].end_condition.pressure` | Pa (suggested bounds 10³ to 10⁷) | 10⁵ Pa |
| Point | `point` | `step[ID].end_condition.point` | `face`, `end_cell` | `face` |
| Maximum time | `max_time` | `step[ID].time` | s | the step time |

- **Pressure.** With `point="face"`, the step watches the face pressure at the bed end. This is the value that `sim.series("pressure", location=...)` gives. With `point="end_cell"`, the step watches the pressure of the packed cell at that end (not a void cell). This cell is the first cell of the `bed_min`, `bed_mean` and `bed_max` [step-end pressures](performance-metrics.md#step-end-pressures). *New in 0.20.*
- **Direction.** With `auto`, the direction is `rising` if the step starts below the end pressure, and `falling` if not. With an explicit direction, a step can start past the end pressure. It then runs until the pressure crosses the end pressure in that direction, or until its maximum time.
- **Exact end.** The solver finds the crossing with the root finder of the integrator. Thus the step ends at the crossing to the tolerance of the integrator, not at the next logged point.
- **CLI and sweeps.** A sweep or the CLI can set each path, for example `--set "step[Evacuation].end_condition.enabled=true"`.

```python
sim.steps["Evacuation"].end_on_pressure(5e3, location="bottom", point="end_cell", max_time=300)
```

**Select the point.** The face pressure is the value that a pressure gauge at the column end reads, and the value that the boundary condition sets. The end cell is the first packed cell. Its pressure changes after the face pressure when the end changes quickly. For example, in a blowdown on a set boundary pressure, the face reaches the end pressure first. Select the point that your reference measures. An optimiser or a study that sets bounds on `end_pressure_bottom` of the same step reads the face value.

**Results.** The step lengths and the cycle time are results. `sim.step_end_pressures(cycle)` gives these values for each step:

- `duration` [s]: the length of the step.
- `triggered`: `True` if the end pressure stopped the step.
- `time` [s]: the end of the step, from the start of the cycle. The value of the last step is the cycle time.

The productivity and the production rate use this measured cycle time. A deck without an end condition runs and saves as before.

```python
sim.run(cycles=1)
for r in sim.step_end_pressures():
    print(r.step_name, round(r.duration, 1), r.triggered)
```

**Limits.**

- A step that ends on a pressure cannot have a [connected stream](connecting-beds.md). A connection replays its partner step over the same step time.
- A cycle in `fraction` mode (`cycle.step_time_mode` = `fraction`) cannot have a step that ends on a pressure. The checks stop the run with a message. Use `time` mode.
- The forward cycle-sensitivity prototype (`adsim/solver/cycle_sensitivity.h`) does not accept a deck with an end condition.

**An end pressure that the step does not reach.** The step then runs to its maximum time. Its length, the cycle time and the KPIs then follow from the maximum time, not from the end pressure. The run status does not change. The run gives the [run-health warning](run-health.md) `END_PRESSURE_NOT_REACHED`. The warning gives the step and the pressure at the end of the step. It also gives the cycle: the last cycle that did not reach the end pressure. *New in 0.20.*

```python
result = sim.run(cycles=1)
for w in result.warnings:
    if w.code == "END_PRESSURE_NOT_REACHED":
        print(w.step_name, w.cycle, w.value, w.threshold)   # pressure at the end, end pressure [Pa]
```

**Cyclic steady state.** The step lengths are part of the [CSS test](cyclic-steady-state.md#steps-that-end-on-a-pressure). A run stops only when the step lengths are also steady. *New in 0.20.*

**Warm starts, studies, optimisation and calibration** accept a deck with an end condition. A warm start starts from the bed state of a cached cyclic steady state. The step lengths then follow from that state.

---

## Initial conditions

The initial conditions set the state of the bed at all positions at $t = 0$, before the first step starts:

| Item | Parameter path | Unit | Default | Note |
|---|---|---|---|---|
| Pressure | `initial.pressure` | Pa | 101325 | |
| Bed temperature | `initial.temperature` | K | 293 | The initial gas and solid temperature |
| Wall temperature | `initial.wall_temperature` | K | 293 | |
| Velocity | `initial.velocity` | m/s | 0 | Superficial velocity |
| Mole fraction of each component | `initial.y[Component]` | - | - | The fractions of the deck components must sum to 1 (tolerance $10^{-6}$) |
| Liquid film on the inner wall | `initial.wall_liquid_film` | mol/m² | 0 | Used only when a component [condenses on the wall](mass-balance.md#condensation-on-the-wall). Must not be negative |
| Liquid hold-up on the solid | `initial.liquid_holdup` | mol/m³ of bed | 0 | Used only when a component [condenses on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up). Must not be negative |

The registry does not have a path for the initial loading of the solid. At the start of the run, the solver sets the loading of each adsorbent to its equilibrium loading at the initial gas state. The function is `Equations::SetAdsorbedPhaseInitialConditions`. The loading of a component with the `inert` isotherm kind is zero.

Select initial conditions that agree with the boundary conditions of the first step. For example, if the first step feeds gas at high pressure into an evacuated bed, start from a low pressure. A bad initial state can make the first solve converge slowly or fail. If the model reaches [cyclic steady state](cyclic-steady-state.md), the initial conditions change only the number of cycles to CSS, not the final result.

---

Next: set the conditions at each end of the column in [Boundary Conditions](boundary-conditions.md).
