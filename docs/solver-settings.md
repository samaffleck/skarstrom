# Solver Settings

This page describes how to run a deck, the integrator settings of the deck (`settings.*`), the advisory warnings and what to do when a run does not converge. Read [Cycles](cycles.md) and [Boundary Conditions](boundary-conditions.md) first. [Numerics](numerics.md) tells what each setting does inside the integrator. [Run Health](run-health.md) describes the checks that the solver makes after each cycle.

Skarstrom integrates the coupled [governing equations](equations.md) in time as a system of differential-algebraic equations (DAEs). It uses a variable-order, variable-step implicit method (SUNDIALS IDA) and takes the bed through each step of each cycle.

## Running, stopping and monitoring

- **Run.** `sim.run()` (Python), `skarstrom run deck.json` (CLI) or `adsim::Simulation::Run` (C++) compiles a copy of the deck, evaluates each expression, runs the deck checks and integrates all cycles. The run does not write the deck (refer to [A run does not write the deck](cpp-library.md#a-run-does-not-write-the-deck)). If the checks fail, the run returns the status `failed` with the reason in `message`, and integrates nothing.
- **Number of cycles.** The run stops at cyclic steady state ([CSS](cyclic-steady-state.md)) or after `cycle.number_of_cycles` cycles. `sim.run(cycles=N)` and `skarstrom run --cycles N` set a different limit for one run.
- **Progress and cancel.** `sim.run(progress=f)` calls `f(info)` after each step with the cycle, the step and the completed fraction. If `f` returns `False`, the run stops. Ctrl-C stops a Python run cleanly and raises `KeyboardInterrupt`.
- **Status.** The status is one of `completed` (all cycles ran, CSS not reached), `reached_css` (the run reached CSS before the cycle limit), `failed` or `cancelled`.
- **Solver log.** `sim.run(log_level="medium", on_message=f)` sends the solver messages to `f(level, text)`. `skarstrom run --log medium` prints them. The levels are:
    - `low`: the essential milestones and the warnings.
    - `medium`: also the progress of each cycle and step, and the CSS checks.
    - `high`: also the diagnostics.
- **Statistics.** The run result has the wall time and the integrator statistics (`stats`: steps taken, residual evaluations, nonlinear iterations, error-test and convergence failures, Jacobian evaluations).

## Solver settings

The solver settings are in the deck. Each one is an entry of the parameter registry (`settings.*`). `skarstrom params deck.json --all` lists them with their values. The defaults are correct for typical PSA and TSA problems. Change them only when a run does not converge, or when you must have more accuracy.

| Setting | Parameter | Default | Meaning |
|---------|-----------|---------|---------|
| **Maximum Time Step** | `settings.max_step` | 0 (no limit) | The largest internal step [s]. 0 lets the error control of IDA set the step size. A lower value can make stiff steps with fast transients more stable. The log takes its results from the interpolant of IDA, so the logged trajectory does not depend on this value. Decks saved with the old default of 2 s load with no limit. |
| **Minimum Time Step** | `settings.min_step` | 1×10⁻¹⁵ s | The smallest permitted step. |
| **Initial Step Size** | `settings.init_step` | 1×10⁻¹⁰ s | The first step that IDA tries. |
| **Relative Tolerance** | `settings.reltol` | 1×10⁻⁶ | The relative accuracy target for each variable. A smaller value gives more accuracy. A larger value makes a difficult run faster. |
| **Trace Tolerance Factor** | `settings.trace_tolerance_factor` | 1×10⁻⁴ | Liquid decks only: the factor $s$ of the absolute tolerances of trace components (refer to [User components, trace solutes and mass units](equation-of-state.md#user-components-trace-solutes-and-mass-units)). A gas deck does not read it. |
| **Maximum BDF Order** | `settings.max_order` | 5 | The highest order of the backward-differentiation formula (1–5). |
| **Maximum Nonlinear Iterations Per Step** | `settings.max_nonlin_iters` | 15 | The Newton iterations permitted in one step. After them, IDA tries the step again with a smaller size. |
| **Nonlinear Convergence Coefficient** | `settings.nonlin_conv_coef` | 0.1 | The safety factor of the Newton convergence test, in (0, 1]. 0 uses the SUNDIALS default. |
| **Maximum Convergence Failures** | `settings.max_conv_fails` | 200 | The nonlinear-solver failures that IDA accepts in one step before the run fails. |
| **Maximum Error Test Failures** | `settings.max_err_test_fails` | 40 | The local error-test failures that IDA accepts in one step before the run fails. |
| **Maximum Number of Steps** | `settings.max_num_steps` | 100000 | The maximum number of internal steps that IDA takes in one call (`IDASetMaxNumSteps`). 0 or less keeps the SUNDIALS default. |
| **Maximum Iterations Per Step** | `settings.max_iters_per_step` | 50000 | The maximum number of internal steps in one cycle step. It stops a loop in which IDA makes the step smaller and smaller (for example near a singular Jacobian). 0 removes the limit. |
| **Advection Scheme** | `settings.advection_scheme` | `weno_scaled` | The face reconstruction of the mole fractions and of the convective face temperature of the energy balance: `weno_scaled` (WENO with an $\varepsilon$ relative to the scale of the profile), `weno` (plain third-order WENO, the default up to engine 0.27), `van_leer` (limited second order) or `upwind` (first order, the default up to engine 0.4). *Changed in 0.28:* the default was `weno`. Each WENO scheme gets a grid-converged result on 4 to 10 times fewer cells than upwind. Refer to [Numerics](numerics.md#advection-schemes). |
| **Valve Bed-Side Pressure** | `settings.valve_bed_pressure` | `face` | The bed-side pressure of the linear law of each valve stream: `face` (the bed-end face) or `end_cell` (the centre of the last packed cell). Use `end_cell` only to compare with a model of well-mixed cells. Refer to [Boundary Conditions](boundary-conditions.md). |
| **CSS Acceleration Method** | `settings.acceleration_method` | `none` | `none`, `aitken`, `anderson`, `newton_krylov` or `newton`. Refer to [Accelerating the approach to CSS](cyclic-steady-state.md#accelerating-the-approach-to-css). |
| **Maximum Logged Points Per Step** | `settings.max_log_points_per_step` | 200 | The minimum number of rows that the log keeps in each step (the solver adds interpolated rows inside a long solver step), and the number of rows that the profile CSV files write for each step. 0 or less writes each row and adds no rows. |
| **Thin the Result Log** | `settings.thin_log` | off | Keep approximately 200 to 400 rows in each step of the profile data (one to two times `settings.max_log_points_per_step`), plus the transient at the start of each step, instead of each solver step. Refer to [Thinning the result log](#thinning-the-result-log). *New in 0.20.* |
| **Maximum Number of Cycles to Log** | `settings.max_cycles_to_keep` | 1 | The number of recent cycles of full profile data that the log keeps for plots. The log keeps each solver step of each kept cycle, so this setting controls most of the memory of a run (on a fine grid, hundreds of MB for each cycle). The log keeps the KPIs and the CSS history of all cycles, whatever this value is (much less than 1 MB for 2000 cycles). With a [CSS method](cyclic-steady-state.md#consecutive-cycles) on, the log keeps at minimum the cycles that the CSS check reads (`css.consecutive_cycles` + 1: 4 with the default of three consecutive cycles). |

The integrator settings are in `adsim::IDASettings` (`core/include/adsim/solver/ida_settings.h`). Their registry entries are in `core/src/parameters/parameter_registry.cpp`.

!!! note "Absolute tolerances"
    The engine sets the absolute tolerances for each variable. They are not settings. The values are
    10⁻⁸ for concentrations, mole fractions and loadings, 10⁻⁶ for pressure, velocity, the liquid
    hold-up and the wall liquid film, and 10⁻⁴ K for temperatures (`core/include/adsim/equations/equation.h`).
    On a liquid deck, the engine scales the tolerances of trace components with
    `settings.trace_tolerance_factor`. Refer to [Numerics](numerics.md#time-integration-sundials-ida).

## Thinning the result log

!!! note "New in 0.20"
    The setting `settings.thin_log`.

The result log keeps the full bed state (each variable in each cell) at each accepted solver step. It also adds interpolated rows, so that a step has at minimum `settings.max_log_points_per_step` (200) rows. A long or stiff step can have thousands of solver steps. The longest step of a bundled deck keeps 444 to 4,278 rows. The largest is 272 MB for one step of `Casas2012_Fig4_50_50_15bar_25C`.

With `settings.thin_log` on, the log keeps a row when one of these conditions is true:

1. The time since the last kept row is half of `step_time / max_log_points_per_step` or more.
2. The time since the last kept row is one tenth of the time of that row since the step start or more, if this interval is shorter.

The log always keeps the first row and the newest row of the step. Thus a step keeps one to two times `max_log_points_per_step` rows, plus rows with geometric spacing over the transient at its start, however many solver steps it takes.

These results do not change:

- the [CSS check](cyclic-steady-state.md): the log adds its face-flux integrals at each logged point as it writes the log, and the state test reads the end of the cycle, which the log always keeps.
- the KPIs, which use the solver quadratures and the stream logs (the stream logs are not thinned).
- the step integrals of the duty of the heating medium and of the generation of the reactions.
- the state at the start and at the end of each step.

These results have coarser samples:

- the series and profiles (`sim.series`, `sim.profile`, the CSV files), between the kept rows.
- the peaks that the engine reads from the rows: the [operating limits](wall-design.md#operating-limit-warnings) and the run-health peaks (supersaturation, liquid hold-up). These can be slightly lower than with each row.
- the bed-end series at an open end: the engine reads it from the stream log by time, not row by row.

On the bundled decks, the largest step of a cycle has these numbers of rows:

| Deck | Rows without thinning | Rows with thinning | Memory without | Memory with |
|---|---|---|---|---|
| `Perez2019_A` | 965 | 359 | 25.9 MB | 9.6 MB |
| `Ward2024` | 1,284 | 434 | 42.9 MB | 14.5 MB |
| `Casas2012_Fig4_50_50_15bar_25C` | 4,278 | 382 | 271.6 MB | 24.2 MB |

The CSS history and the KPIs are the same to the last bit.

Use the thinned log for long runs, fine grids or the web solver, where memory is the limit. Do not use it when you compare series with fast transients in the middle of a step, or when you must have the exact peaks.

## Warnings

A run reports advisory warnings in the solver log. No warning stops a run. You can switch off each warning in the deck. In the web workspace, use the **Warnings** tab of the Solver window, or **Turn off** on a warning in the Solver Log. The run does not log a switched-off warning, and `sim.operating_limits()` does not list it. The extremes of each step in `sim.operating_limits()` stay complete. `skarstrom.warning_manifest()` lists the warnings with their switches.

| Warning | Parameter | When |
|---------|-----------|------|
| **Pressure step change** | `settings.warn_pressure_step_change` | Start of a run: the constant pressure boundary of a step is more than 25 % from the pressure of the bed at the start of the step. A ramp prevents the instantaneous change. |
| **Wall thickness** | `settings.warn_wall_thickness` | Start of a run: the wall is thinner than its [pressure design](wall-design.md) requires. |
| **Design pressure** | `settings.warn_design_pressure` | End of a run: the pressure of the last cycle goes above the design pressure of the wall. |
| **Vacuum** | `settings.warn_vacuum` | End of a run: the last cycle goes below atmospheric pressure, and the wall is not in vacuum service. |
| **Design temperature** | `settings.warn_design_temperature` | End of a run: the wall temperature goes above the design temperature. |
| **Fluidisation** | `settings.warn_fluidisation` | End of a run: the approach to fluidisation goes above 1. Switch it off for a bed that is held down. |
| **Channel Reynolds number** | `settings.warn_channel_reynolds` | End of a run: the channel Reynolds number of a structured (monolith or laminate) layer goes above 2000. The laminar closures are then not correct. |
| **Outlet backflow** | `settings.warn_outlet_backflow` | End of a run: in the last cycle, gas flows back into the bed through an outlet that has no connection to another step (more than 0.1 % of the cycle feed in one step). The [check valve](boundary-conditions.md#check-valve) of a valve stops it. *New in 0.9.* |
| **Connection pressure** | `settings.warn_connection_pressure` | End of a run: in the last cycle, gas goes into a bed through a [connection](connecting-beds.md#pressure-order-through-a-connection) while that bed has the higher pressure by more than 1 kPa (more than 0.1 % of the cycle feed in one step). It is a diagnostic: the connection does not prevent this flow. *New in 0.9.* |
| **Pump stall** | `settings.warn_pump_stall` | End of a run: in the last cycle, the power of a [pump stream](boundary-conditions.md#pumps-compressors-and-vacuum-pumps) at the bed-end pressure is zero or less for more than 5 % of its step, so the pump moves no gas then. *New in 0.19.* |

All warnings are on by default. [Wall Design and Operating Limits](wall-design.md#operating-limit-warnings) describes the end-of-run checks. The thresholds are in `core/include/adsim/solver/operating_limits.h` and `core/include/adsim/solver/deck_warnings.h`.

The [run-health checks](run-health.md) have their own switches, `settings.warn_<code in lower case>`. One of them is `settings.warn_end_pressure_not_reached` (*New in 0.20*). It warns when a step that [ends on a pressure](cycles.md#ending-a-step-on-a-pressure) runs to its maximum time.

## Troubleshooting convergence

- **The run fails early with a message about consistent initial conditions.** The solver cannot make the [initial conditions](cycles.md#initial-conditions) agree with the [boundary conditions](boundary-conditions.md) of the first step. Make the initial pressure, temperature and composition agree with the values that the first step sets.
- **The run stops, or reports many convergence failures or error-test failures.** Decrease `settings.max_step`, or increase `settings.reltol` slightly. Look for very stiff inputs, for example a very large mass-transfer coefficient or a pressure ramp that is almost instantaneous. When you increase the number of cells of a layer, increase it in small increments, not in one large increment. For a deck with a fast reaction that stores `weno` or `van_leer`, set `settings.advection_scheme = "weno_scaled"` (the default). The [run-health](run-health.md) warnings `STEP_RETRIES` and `REACTION_STIFF` tell which part of the deck to examine.
- **The results do not have sufficient resolution.** Increase the number of cells of the layer and run again. Make sure that the results stop changing. With the default scheme (`weno_scaled`), approximately 80 cells resolve a 0.3 m VSA column. Upwind needs several times more cells ([Numerics](numerics.md#advection-schemes)).

The engine keeps the KPIs and the CSS history of each cycle, whatever the value of `settings.max_cycles_to_keep`. Thus the approach to [cyclic steady state](cyclic-steady-state.md) and the [performance metrics](performance-metrics.md) need only the default of 1. Increase it only to plot the series or profiles of earlier cycles. The web solver has a maximum of 2 GB.
