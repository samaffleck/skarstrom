# Cyclic Steady State

This page describes how the engine finds the cyclic steady state (CSS) of a cycle run. It also describes how the engine makes the approach to CSS faster, and how a run starts from a stored cycle state (warm starts). It also gives the measurements behind the defaults. Read [Cycles and Initial Conditions](cycles.md) first. The numerical method of the acceleration is on [Numerics](numerics.md#cyclic-steady-state-detection-and-acceleration).

A PSA, VSA or TSA process does not reach a steady state in the usual sense. It settles into a **cyclic steady state (CSS)**: each cycle is the same as the cycle before it. Purity, recovery and the other KPIs have a meaning only at CSS. The first cycles still carry the memory of the [initial conditions](cycles.md#initial-conditions), which you select arbitrarily.

The engine can find CSS automatically and stop the run early. Thus you do not have to guess how many cycles the run needs. The **CSS method** (`css.method`) and the settings below (`css.min_cycles`, `css.consecutive_cycles`, the tolerances) control the test. The [**Number of Cycles**](cycles.md#number-of-cycles) (`cycle.number_of_cycles`) stays the upper limit. When the test passes, the run stops before that limit and the run status is `reached_css` (**Cyclic Steady State** in the solver log).

**Source files.**

| Item | File and function |
|---|---|
| CSS methods, settings, defaults, the state test, the distance estimate | `core/include/adsim/solver/cyclic_steady_state.h` (`CSSMethod`, `CyclicSteadyState`, `CSSResult`), `core/src/solver/cyclic_steady_state.cpp` (`CheckCSS`, `EndOfCycleStateChange`, `EstimateDistance`) |
| Acceleration (Aitken, Anderson, Newton–Krylov) | `core/include/adsim/solver/cyclic_steady_state.h` (`AccelerationMethod`, `AccelerateCyclicSteadyState`, `CSSAccelerator`), `core/include/adsim/solver/newton_krylov.h` (`SolveFixedPointNewtonKrylov`) |
| CSS log lines, the far-from-CSS warning | `core/src/solver/coupled_solver.cpp` |
| Per-cycle record for callers | `core/include/adsim/simulation.h` (`CSSRecord`, `Simulation::CSSHistory`, `NewtonKrylovRecords`) |
| Cycle state, warm starts, grid remap | `core/include/adsim/solver/cycle_state.h` (`CycleState`, `RemapCycleState`, `PrepareCycleState`), `Simulation::FinalState`, `SetInitialState`, `RunCycle`, `CheckState`, `PrepareState`, `RemapState` |
| State cache for optimisation and studies | `core/include/adsim/solver/state_cache.h` (`CycleStateCache`, `RunWithStateCache`) |
| Parameter paths | `core/src/parameters/parameter_registry.cpp` (`css.*`, `settings.acceleration_method`) |

**Parameters.**

| Path | Meaning | Default | Values |
|---|---|---|---|
| `css.method` | CSS method | `end_of_cycle_state` (4) | `none` (0), `molar_profile` (1), `mass_balance_total` (2), `mass_balance_component` (3), `end_of_cycle_state` (4) |
| `css.state_tolerance` | State change tolerance $\varepsilon_{\text{state}}$ | 2×10⁻⁵ | > 0 for End-of-cycle state (dimensionless) |
| `css.consecutive_cycles` | Cycles in a row on which the test must pass | 3 | integer, values below 1 count as 1 |
| `css.min_cycles` | Cycles that must run before any stop | 5 | integer |
| `css.molar_absolute_tolerance` | Molar Profile $\varepsilon_{abs}$ | 1×10⁻⁴ | (deprecated method) |
| `css.molar_relative_tolerance` | Molar Profile $\varepsilon_{rel}$ | 1×10⁻⁴ | (deprecated method) |
| `css.mass_balance_tolerance` | Mass Balance $\varepsilon_{mb}$ | 0.005 (0.5 %) | (deprecated methods) |
| `settings.acceleration_method` | CSS acceleration method | `none` (0) | `none` (0), `aitken` (1), `anderson` (2), `newton_krylov` (3), `newton` (4) |

The tolerances are expressions. Thus a tolerance can refer to a user variable.

### Symbols

| Symbol | Description | Unit |
|--------|-------------|------|
| $c$ | Cycle index (0-based) | - |
| $x_f^{\,c}$ | Field $f$ of the bed state, in each cell, at the end of the last step of cycle $c$ | field unit |
| $s_f$ | Scale of field $f$ in the state test | field unit |
| $\Delta_{\text{state}}$ | State change: relative cycle-to-cycle change of the end-of-cycle bed state | - |
| $\varepsilon_{\text{state}}$ | State change tolerance (`css.state_tolerance`) | - |
| $x_{\text{ref},i}$ | Reference mole fraction of trace component $i$ of a liquid deck | - |
| $q^*(x_{\text{ref},i})$ | Loading in equilibrium with $x_{\text{ref},i}$ | mol kg⁻¹ |
| $\mathbf{c}$ | Total gas concentration in each cell at the end of step 1 (Molar Profile) | mol m⁻³ |
| $n_{\text{in}}, n_{\text{out}}$ | Moles that enter and leave the bed over a cycle | mol |
| $G_i$ | Net moles of component $i$ that the reactions make in the bed over a cycle | mol |
| $\Delta N$ | Inventory that the bed gains over a cycle | mol |
| $d_k$ | Duration of step $k$ | s |
| $\rho$ | Geometric rate of the approach to CSS (fraction of the gap that stays after one cycle) | - |
| $d$ | Estimated distance to CSS, in the norm of $\Delta_{\text{state}}$ | - |
| $\varepsilon$ | State tolerance of a stop, in the verification tables (2×10⁻⁵) | - |
| $G(x)$ | Cycle map: the state one cycle after the start state $x$ | - |
| $F(x) = G(x) - x$ | Cycle residual | - |
| $J = \partial G/\partial x$ | Jacobian of the cycle map | - |
| $\mu$ | Floquet multiplier (eigenvalue of $J$) | - |

## Convergence methods

!!! note "New in 0.21"
    The method **End-of-cycle state** (`css.method` `end_of_cycle_state`, number 4) and the CSS record field `balance_error`. End-of-cycle state is the default for new decks. **Molar Profile** and the two **Mass Balance** methods are deprecated. The mass-balance methods are balance-only. A deck that paired a mass-balance method with the state test loads as End-of-cycle state. It stops on the same cycle (see [Decks saved before End-of-cycle state](#decks-saved-before-end-of-cycle-state)).

| `css.method` | Number | Stops when | Status |
|---|---|---|---|
| `none` | 0 | never (the run does every cycle) | |
| `end_of_cycle_state` | 4 | the end-of-cycle bed state stops changing | default |
| `molar_profile` | 1 | the total gas concentration at the end of step 1 stops changing | deprecated |
| `mass_balance_total` | 2 | the total cycle mole balance closes | deprecated |
| `mass_balance_component` | 3 | the cycle mole balance of each component closes | deprecated |

A deck stores the number. The registry also accepts the name. A run whose deck uses a deprecated method logs one warning at its start. The warning gives the reason and names End-of-cycle state. Each method except None also records two diagnostics at each CSS check: the state change and the per-component balance of the cycle (`state_change` and `balance_error` in `sim.css_history()`).

### None

The run does no CSS test. It runs the full **Number of Cycles**. Use this method when you want a fixed number of cycles.

### End-of-cycle state

This is the default method. The run stops when all of these conditions are true:

1. The relative change of the **end-of-cycle bed state** since the previous cycle (the [state test](#state-test) below) is at most `css.state_tolerance`.
2. Condition 1 is true on `css.consecutive_cycles` cycles in a row.
3. The state change does not rise inside that window (see [Consecutive cycles](#consecutive-cycles)).
4. At least `css.min_cycles` cycles ran.

This method does not use the cycle mole balance. The run records the balance at each cycle as a diagnostic. The [run-health check](run-health.md) `MASS_BALANCE_STUCK` gives a warning when the balance stays open as the run settles.

#### State test

At the end of the last step of each cycle, the solver compares the slow fields with the fields of the previous cycle:

$$
\Delta_{\text{state}} = \max_f \frac{\operatorname{RMS}\left(x_f^{\,c} - x_f^{\,c-1}\right)}{s_f} \thickspace \le\thickspace \varepsilon_{\text{state}}
$$

The RMS is over the cells. The fields $f$ and their scales $s_f$ are:

| Field | Scale $s_f$ |
|---|---|
| Adsorbed loading of each component | RMS of the total loading, at least 10⁻⁸ mol/kg |
| Slow-site loading of a dual-rate LDF component | as the loading |
| Gas mole fraction of each component | 1 |
| Fluid, solid and wall temperature | RMS of the field |
| Liquid film on the wall (only when a component condenses on the wall) | RMS of the field, at least 10⁻⁶ mol/m² (see below) |
| Liquid hold-up on the solid (only when a component condenses on the solid) | RMS of the field, at least 10⁻⁶ mol/m³ (see below) |

For the two liquid fields, only the change above the absolute tolerance $a$ of the solver counts ($a$ = 10⁻⁶ mol/m² for the film, 10⁻⁶ mol/m³ for the hold-up). *Changed in 0.29.* The term is (`CyclicSteadyState::CondensateChange`):

$$
\frac{\max\left(\operatorname{RMS}\left(x^{\,c} - x^{\,c-1}\right) - a,\thickspace 0\right)}{\max\left(\operatorname{RMS}(x^{\,c}),\thickspace a\right)}
$$

A bed or a wall that is dry at the end of the cycle holds only integrator noise, up to approximately $a$. Without the subtraction, the test asked this noise to repeat to $\varepsilon_{\text{state}}\,a$ (2×10⁻¹¹ at the default), and a deck could fail to reach CSS although its KPIs were constant. For a wet field with an RMS of 1, the subtraction is 10⁻⁶.

The total loading is the scale of each loading. Thus the round-off of a trace component cannot control the test. The floor of 10⁻⁸ mol/kg is the absolute tolerance of the solver on the loadings. Thus the round-off loadings of an inert packing do not control the test either. The loadings hold almost all of the inventory of a component. Thus the state test measures the drift that the balance can hide. The state test does not include the pressure or the total gas concentration.

On a **liquid deck**, each component with a [trace-solute tolerance](equation-of-state.md) has its own scale:

- Its mole fraction has the scale $x_{\text{ref},i}$, its largest inlet or initial mole fraction.
- Its loadings have the scale $q^*(x_{\text{ref},i})$, the loading in equilibrium with $x_{\text{ref},i}$ (the largest over the solids).

Thus a 1 ng/L solute ($x \approx 4\times10^{-17}$) must settle to $\varepsilon_{\text{state}}$ of its own size, as a 1 mg/L solute does. The two stop at about the same cycle. With the gas scales, the 1 ng/L solute passes immediately, because its change is far below 1 and below the total loading. The Newton–Krylov acceleration weights its unknowns with the same scales. These components keep the gas scales:

- each component of a gas deck,
- a component of a liquid deck that the deck does not scale (`settings.trace_tolerance_factor` 0 and no `fluid.component_abstol`).

You set the **State change tolerance** $\varepsilon_{\text{state}}$ (`css.state_tolerance`, default 2×10⁻⁵). It must be positive. End-of-cycle state never stops with a tolerance of 0. The state test does not need the balance to close exactly. Thus a constant offset in the balance does not delay the stop.

#### Why not the balance

A balance that closes is not a safe sign of CSS. The balance error of a cycle is $\lvert\Delta N\rvert / n_{\text{in}}$. $\Delta N$ changes sign when slow parts of the state move the inventory in opposite directions. Thus the balance swings through zero, and a cycle near a zero crossing can pass a 0.5 % band by accident. The state change is a norm, so it does not cross zero.

Measurements with the 0.9.1 wheel on two cycles: the Yancy-Caballero et al. (2020) C1 cycle (five steps, CO₂/N₂ on 13X, adiabatic, WENO), and `Perez2019_A`. Each run did 120 to 150 cycles with the stop off. It recorded the CSS test values, the purity and the recovery of each cycle. Each rule used the defaults (3 consecutive cycles, at least 5 cycles). The table gives the stop cycle (0-based) and the distance of the CO₂ purity / recovery from the last cycle, in percentage points:

| Rule | Yancy C1, 10 cells | Yancy C1, 100 cells | `Perez2019_A`, 80 cells | `Perez2019_A`, 100 cells |
|---|---|---|---|---|
| Balance only (0.5 %) | 7: +0.63 / **+1.53** | 8: +0.39 / **+1.50** | 23: +0.003 / +0.110 | 23: +0.003 / +0.110 |
| Balance and state (the default before 0.21) | 53: 0.000 / 0.000 | 46: 0.000 / 0.000 | 47: 0.000 / +0.003 | 47: 0.000 / +0.003 |
| Molar Profile (abs = rel = 10⁻⁴) | 38: −0.001 / −0.001 | 32: +0.002 / +0.009 | 27: +0.001 / +0.059 | 27: +0.001 / +0.060 |

- **The balance alone stops much too early.** On Yancy C1 the bed becomes warmer over the first 7 cycles, and its CO₂ loading decreases (mean 1.97 → 1.83 mol/kg at 100 cells). Then a warm zone leaves the bed (peak temperature 328 K at cycle 16), and the loading increases again. The balance error decreases to 8×10⁻⁴ at the sign change (cycle 8) and passes. Then it increases again to 1.4×10⁻². This occurs at 10 cells and at 100 cells.
- **The balance has a floor, so a tighter balance tolerance is not a solution.** The balance error becomes constant at approximately 10⁻⁵ (Yancy) and 4×10⁻⁶ (Perez). The floor comes from the reconstruction of the boundary fluxes and their trapezoid integration. The state change continues to decrease to approximately 10⁻⁷. At 100 cells the Yancy balance error also decreases to 5×10⁻⁷ at cycle 44. There the real accumulation (still positive) cancels the offset. Thus the offset can also let the balance pass by accident.
- **With the balance and the state together, the state test always decided.** At the stop, the balance was far inside its band: 1.6×10⁻⁵ (Yancy, 10 cells) and 1.1×10⁻⁴ (Perez), against 5×10⁻³. The balance controls the stop only if a periodic state still has a balance error above 0.5 %. That is a leak or a model error, not slow convergence, and run health reports it (`MASS_BALANCE_STUCK`). For this reason, End-of-cycle state uses the state test alone.
- **Molar Profile is not a replacement.** It compares the total gas concentration in each cell (approximately $P/RT$) at the end of step 1. It does not see the loadings, the gas composition or the solid and wall temperatures. It gives good results on Yancy, where the drift is mostly thermal. On Perez it stops with 20 times the recovery error of the state test (0.06 against 0.003 points).

### Molar Profile (deprecated)

!!! warning "Deprecated in 0.21"
    Use [End-of-cycle state](#end-of-cycle-state). The engine keeps Molar Profile unchanged. Thus old decks run as before, and the method shows the result of a weaker test ([Why not the balance](#why-not-the-balance)). A run with this method logs a warning.

This method uses the **total molar concentration profile** over all cells at the end of the **first step**. It compares the profile of the current cycle with that of the previous cycle. The test passes when

$$
\lVert \mathbf{c}_{\text{curr}} - \mathbf{c}_{\text{prev}} \rVert_2 \thickspace \le\thickspace \varepsilon_{abs} + \varepsilon_{rel}\thinspace \lVert \mathbf{c}_{\text{curr}} \rVert_2
$$

The norm is the Euclidean norm over all cells (not an RMS). Thus the absolute part of the test becomes stricter as the cell count increases. You set the **Molar profile absolute tolerance** $\varepsilon_{abs}$ (`css.molar_absolute_tolerance`, default 1×10⁻⁴) and the **Molar profile relative tolerance** $\varepsilon_{rel}$ (`css.molar_relative_tolerance`, default 1×10⁻⁴). The total concentration is approximately $P/RT$. Thus the test does not see the loadings, the gas composition or the solid and wall temperatures.

### Mass Balance (Total) (deprecated)

!!! warning "Deprecated in 0.21"
    Use [End-of-cycle state](#end-of-cycle-state). The engine keeps the mass-balance methods to show that the balance alone stops too early ([Why not the balance](#why-not-the-balance)). A run with one of these methods logs a warning.

!!! note "Changed in 0.21"
    The mass-balance methods are balance-only. They do not also require the state test, and `css.state_tolerance` does not change when they stop. A deck saved before 0.21 that paired them with the state test loads as End-of-cycle state.

This method checks the mole balance of a full cycle. The moles that enter the bed plus the moles that the reactions make must be equal to the moles that leave the bed:

$$
\frac{\lvert n_{\text{in}} + G - n_{\text{out}} \rvert}{n_{\text{in}}} \thickspace \le\thickspace \varepsilon_{mb}
$$

The sums are over all steps and both bed faces. $G = \sum_i G_i$ is the net moles that the reactions make in the bed over the cycle (0 without reactions). You set the **Mass balance tolerance** $\varepsilon_{mb}$ (`css.mass_balance_tolerance`, default 0.005, that is 0.5 %). A cycle that feeds less than 10⁻³⁰ mol does not pass.

### Mass Balance (Per-Component) (deprecated)

!!! warning "Deprecated in 0.21"
    Use [End-of-cycle state](#end-of-cycle-state). See Mass Balance (Total) above.

This method is the same as Mass Balance (Total), but it calculates the balance **for each component** and uses the worst component:

$$
\max_i \frac{\lvert n_{\text{in},i} + G_i - n_{\text{out},i} \rvert}{n_{\text{in},i} + \max(G_i, 0)} \thickspace \le\thickspace \varepsilon_{mb}
$$

$G_i$ is the net amount of component $i$ that the reactions make in the bed over the cycle (0 without reactions, negative for a reactant). The scale is the supply of the component in the cycle: its inflow plus what the reactions make. Thus the test measures a reaction product that enters only as a trace (for example a 1 ppm seed in the feed) against its production, not against the trace. This per-component balance is also the `balance_error` that each method records.

The test skips a component that the cycle does not feed and the reactions do not make. A component counts as not fed when its inflow plus its production over the cycle is below one of these limits:

- 10⁻⁹ times the moles of all components that the cycle feeds,
- 10⁻³⁰ mol.

The limit is relative because the numerical noise of a flow scales with the cycle. A lab column and a plant have different noise. A component that is fed at 1 part per million is a factor of 1000 above the limit. The limit is important mainly with the IAST [mixing rule](isotherms.md#mixture-loadings-the-mixing-rule-and-iast). A component that is in the deck, but has mole fraction 0 everywhere, gets very small loadings. Its flows are then numerical noise (up to 4 × 10⁻¹¹ of the feed in a test deck), not exactly zero, and their relative error is of order 1. Without the limit, that error makes the test fail at random, and the run reaches CSS only by chance. The solver logs each skipped component one time in each run, at the Low level: *CSS: component Water: negligible throughput, mass balance not tested*. The limit does not change the Mass Balance (Total) test or the state test.

On a **liquid deck**, a component can have a trace reference mole fraction $x_{\text{ref},i}$ (its largest inlet or initial mole fraction, see the state test above). Such a component has a lower limit, if that value is smaller: $10^{-6}\,x_{\text{ref},i}$ times the moles of all components fed in the cycle. This is the round-off floor of the [run-health cycle balance](run-health.md), so the two checks agree. A 1 ng/L solute ($x \approx 4\times10^{-17}$) supplies much less than $10^{-9}$ of the feed, but the solver solves it to its own scale. Thus the test includes its balance, and the run reaches CSS only when that balance closes too. Gas decks, and liquid decks with trace scaling off (`settings.trace_tolerance_factor` 0 and no `fluid.component_abstol`), keep the limits of the list above.

Both balance tests integrate the flux through the two bed faces (the face flux of the species balance). They use the trapezoid rule over each logged point: each accepted solver step and each fill-in point. The solver adds to the integral as it writes the log. Thus the integral does not depend on which rows the log keeps. The balance tests do not use the KPI integrals. The reported KPIs and their `mass_balance_error` use the quadratures that the solver integrates together with the solution, with the trapezoid rule as a fallback ([Performance Metrics](performance-metrics.md#how-the-kpis-are-integrated-and-the-mole-balance)). The quadratures start again from zero at each step of each cycle.

### Steps that end on a pressure

!!! note "New in 0.20"
    The step durations are part of the CSS test on a deck with a step that ends on a pressure.

The length of a step that [ends on a pressure](cycles.md#ending-a-step-on-a-pressure) is a result of the bed state. Thus the cycle is at CSS only when the step lengths are also constant. On such a deck the state change also includes the largest relative change of a step duration since the previous cycle:

$$
\Delta_{\text{state}} \leftarrow \max\left(\Delta_{\text{state}},\thickspace \max_k \frac{\lvert d_k^{\,c} - d_k^{\,c-1}\rvert}{d_k^{\,c-1}}\right)
$$

$d_k$ is the duration of step $k$, from its first to its last logged time. A step without an end condition keeps its length and adds 0. The tests use the duration change as follows:

| Method | Test of the duration change |
|---|---|
| End-of-cycle state | against $\varepsilon_{\text{state}}$, as part of $\Delta_{\text{state}}$ |
| Molar Profile | against $\varepsilon_{\text{state}}$, or against $\varepsilon_{rel}$ when $\varepsilon_{\text{state}}$ is 0 |
| Mass Balance (Total), Mass Balance (Per-Component) | not tested |

The CSS record of each cycle holds the value (`CSSResult::duration_change` in C++, not in the Python record). The value is NaN on a deck without an end condition. The test of such a deck does not change.

The acceleration methods move the bed state, and the step lengths follow from the state. Aitken, Anderson and Newton–Krylov reach the same CSS on such a deck as the plain run. The crossing time is a non-smooth function of the state where a step switches between its end pressure and its maximum time. Near the CSS it is smooth.

### Consecutive cycles

For each method, the single-cycle test must pass on **Consecutive cycles** cycles in a row (`css.consecutive_cycles`, default 3) before the run stops. Thus one quiet cycle cannot stop the run. A value below 1 counts as 1. The check reads one cycle more than this number. The solver keeps at least that many cycles in its log, also when **Maximum Number of Cycles to Log** (`settings.max_cycles_to_keep`) is smaller.

With End-of-cycle state, a cycle in that window does not count as a pass when its state change **rose** from the cycle before it. This rule applies also when the change is within $\varepsilon_{\text{state}}$, because the state then moves away again and does not settle. A change counts as a rise when both of these conditions are true:

1. The change is more than 1.5 times the previous change.
2. The change is above the noise floor $\max(10^{-6}, \varepsilon_{\text{state}}/4)$.

Below the floor the changes are integrator noise, which goes up and down. The check does not compare the oldest cycle of the window with the cycle before the window. Thus the check reads no more cycles than before. The other methods do not use this rule.

The rule is important when the bed starts near a quasi-stationary state. An example is the isothermal 13X Kr/Xe cycle of Luberti & Wright (2026), Run 26 (`core/test/papers/luberti_2026/`). The bed starts with pure Kr. The state change decreases to 6.6×10⁻⁶ on cycle 5. It then increases to 1.28×10⁻⁵ on cycle 6, as the Xe front moves in. All three changes are inside the tolerance. Without the rule, the run stopped at cycle 6 with 57.0 % Kr recovery. The recovery then decreases to its CSS value, 50.8 %. With the rule, the run continues until the changes decrease again. A run whose state change decreases through the window stops at the same cycle as without the rule.

### Minimum cycles

For each method, the run does not stop before **Minimum cycles** cycles ran (`css.min_cycles`, default 5). Increase it if an early cycle can pass the test by accident. Decrease it to let a converged run stop sooner.

### What the defaults deliver

The table gives the stop cycle (0-based) and the largest distance of the tracked purity and recovery from their converged values. The converged values come from the last cycle of a run with the CSS check off. That run is at least two times as long as the default stop (150 to 2100 cycles). Its KPIs move by less than 10⁻⁶ over its last quarter.

- *Default rule*: End-of-cycle state with the settings of the deck.
- *Old rule*: the single-cycle balance test from before the state test (Mass Balance (Per-Component) with one consecutive cycle).

Measured 2026-12-12 on the shipped decks and grids, with the rule that a cycle whose state change rises does not pass. The Perez2019 decks start from the N₂-saturated bed of the experiments. The other Perez2019 measurements on this page, and the slow-tier tests behind them, use the earlier feed-loaded decks (the feed gas, with the loadings in equilibrium with it). The repository keeps these decks as `core/test/fixtures/legacy/Perez2019_*_feed_loaded.json`. The validation README of each paper deck gives its stop cycles.

| Deck | Old rule | Error | Default rule | Error |
|---|---|---|---|---|
| `Perez2019_A` | 43 | 9.8×10⁻⁴ | 67 | 2.8×10⁻⁵ |
| `Perez2019_B` | 54 | 3.2×10⁻⁴ | 80 | 1.1×10⁻⁵ |
| `Perez2019_C1` | 72 | 1.7×10⁻⁴ | 98 | 9.7×10⁻⁶ |
| `Perez2019_D1` | 160 | 5.1×10⁻⁴ | 196 | 3.5×10⁻⁵ |
| `Perez2019_E` | 385 | 5.5×10⁻⁴ | 461 | 4.8×10⁻⁵ |
| `Perez2019_F` | 838 | 1.8×10⁻³ | 1015 | 1.6×10⁻⁴ |
| `Nguyen2023_Exp_I` | 14 | 7.4×10⁻⁴ | 35 | 6.0×10⁻⁶ |
| `Nguyen2023_Exp_V` | 25 | 3.4×10⁻⁴ | 49 | 5.0×10⁻⁶ |
| `Ward2024` | 61 | 5.8×10⁻⁴ | 159 | 1.1×10⁻⁵ |
| `Illustrative_TSA_13X` | 13 | 1.2×10⁻³ | 23 | 1.2×10⁻⁶ |
| `Ferre2026_NaYF` (no KPI configured) | 41 | — | 159 | — |
| `Vysyaraju2024_PSA_exp1` (no KPI configured) | 59 | — | 72 | — |

The old rule stops 10 to 180 cycles too early on each deck. It leaves 10 to 1000 times the error of the default rule. An earlier measurement (engine 0.4, upwind advection on 30 cells) also included the five-step 13X cycle of Yancy-Caballero 2020, rebuilt in Skarstrom (cases C1 and C2, 10 cells). There the old rule stopped at cycle 4, at 1.3×10⁻² and 4.1×10⁻³ from the converged KPIs. The default rule stopped at cycles 59 and 100, at 1.3×10⁻⁶ and 1.4×10⁻⁵ from them. That cycle is not a bundled deck, so it was not measured again. `Nguyen2023_Exp_X` has the slowest approach to CSS of all decks. The default rule stops it at cycle 912 (see [Accelerating the approach to CSS](#accelerating-the-approach-to-css)).

The error that stays at the stop increases when the approach to CSS is slow. Assume that each cycle closes a fraction $1-\rho$ of the remaining gap. When the change in one cycle reaches the tolerance, the remaining error is proportional to $1/(1-\rho)$. `Perez2019_F` closes only approximately 1.5 % of its gap in each cycle, so it ends furthest away. Decrease `css.state_tolerance` for such a deck.

Keep the tolerance well above the noise of the state change. The integrator tolerance sets that noise: approximately 10⁻⁶ at the default `settings.reltol` of 10⁻⁶, and up to 1.3×10⁻⁵ at 10⁻⁴ (both measured on the Yancy cycle). A tolerance below that floor stops the run only by chance. The verification suite checks this relation on a cycle with $\rho = 0.966$. The error at the default stop agreed with the geometric prediction to within 2 % ([Numerics](numerics.md#convergence-of-the-results)).

### Estimated distance to CSS

The stop rule limits the size of the last cycle-to-cycle change. It does not limit the distance that stays. With a geometric approach at rate $\rho$, a run whose last change is $\Delta$ is still approximately

$$
d \approx \Delta\,\frac{\rho}{1-\rho}
$$

from the cyclic steady state. Thus a deck with $\rho$ near 1 stops several tolerances away. For this reason, each CSS check reports an estimate of $d$, in the norm of the [state test](#state-test), and $d/\varepsilon_{\text{state}}$. The estimate is only a diagnostic. It never changes when a run stops, and it changes no result.

The estimate uses the state changes $\Delta$ of the last cycles:

- **Window.** The longest series of strictly decreasing, positive changes that ends at the cycle that the check examines. The series has a maximum of 5 changes. The window does not include the cycle that starts from an [accelerated](#accelerating-the-approach-to-css) state, or a cycle before it, because a jump is not a step of the natural cycle. The window also does not include cycles that are no longer in the log.
- **Rate.** $\rho = (\Delta_\text{last}/\Delta_\text{first})^{1/(n-1)}$ over the $n$ changes of the window (the geometric mean of their ratios), clipped to $[0, 0.999]$.
- **Not estimated** when the window has fewer than 3 changes. The note gives the reason:
    - *history too short*: fewer than 3 changes in the log.
    - *too few cycles since the last acceleration jump*.
    - *not a monotone decay*: for example just after a jump, or when the changes reached the noise floor of the integrator (approximately 10⁻⁶ at the default `settings.reltol`). At the floor the changes go up and down and do not decrease.

The run reports $d/\varepsilon_{\text{state}}$ for each method while `css.state_tolerance` is positive. The distance is always in the state change norm, for each method.

The estimate is in these outputs:

- **Solver log.** Each CSS check line ends with, for example, `est. distance to CSS 5.44e-04 (27.2 x tolerance, rate 0.967)` (`Perez2019_E` at its stop). At the stop, a run whose estimate is more than **100 tolerances** (`CyclicSteadyState::kDistanceWarningRatio`) also logs a warning, at the Low level (always shown). If the state is important, decrease `css.state_tolerance` for such a deck. Keep it above the noise floor.
- **Python.** The `sim.css_history()` records have `distance_estimated`, `convergence_rate`, `distance`, `distance_ratio` (NaN when not estimated) and `distance_note`.
- **CLI.** The `css` entries of `skarstrom run --json` have the same fields (`null` when not estimated). `css.csv` has the numbers. The text summary prints the estimate at the stop.

The table compares the estimate at the plain stop with the measured distance of that stop from the reference, on the decks of the [long-reference verification](#verification-against-a-long-reference). Both are in multiples of $\varepsilon$ (state). Measured 2026-12-12 on the shipped grids, with the decks of that check (the feed-loaded Perez2019 decks):

| Deck | CSS stop | Rate $\rho$ | Estimated $d/\varepsilon$ | Measured $c$ state |
|---|---|---|---|---|
| `Illustrative_TSA_13X` | 23 | 0.49 | 0.12 | 0.12 |
| `Perez2019_A` | 53 | 0.86 | 4.0 | 3.9 |
| `Perez2019_E` | 166 | 0.967 | 27 | 26 |
| `Nguyen2023_Exp_I` | 35 | 0.80 | 2.6 | 2.5 |
| `Nguyen2023_Exp_VI` | 74 | 0.90 | 7.2 | 7.2 |
| `Vysyaraju2024_PSA_exp1` | 72 | — | not estimated (not a monotone decay) | 5.8 |
| `Ward2024` | 159 | 0.959 | 21 | 21 |
| `FiveStepProductPurge` (End-of-cycle state, the deck has no CSS method) | 95 | 0.91 | 7.8 | 9.0 |

On these decks the estimate agrees with the measured distance to within 5 %. On `FiveStepProductPurge` it agrees to within 15 %, although the reference also includes the pressure. The slow-tier test `CSSDistanceDecks.Perez2019EReportsTheRemainingDistance` checks the `Perez2019_E` value.

### Decks saved before the state test

The engine got the state test and the consecutive-cycles rule after Skarstrom 0.3.0 (CSS settings class version 2). A deck saved before them loads with the defaults above. Thus:

- A run that used **Mass Balance (Total)** or **Mass Balance (Per-Component)** loads as End-of-cycle state (see the next section). It runs until the bed state settles. This is later than in 0.3.0, and the purity and recovery are different (converged) values.
- A **Molar Profile** run stops at least two cycles later than before, because its test must now pass on three cycles in a row.

To use the old single-cycle balance test again, set `css.method` to a mass-balance method and `css.consecutive_cycles` to 1.

### Decks saved before End-of-cycle state

Up to 0.20 (CSS settings class version 2), the two mass-balance methods stopped on the balance **and** the state test when `css.state_tolerance` was positive. When such a deck loads, it becomes **End-of-cycle state** with the same state tolerance, consecutive cycles and minimum cycles (`CyclicSteadyState::MigrateBalanceMethod`). The stored value of the tolerance decides (the load does not evaluate an expression). The state test decided on each deck that was measured ([Why not the balance](#why-not-the-balance)). Thus the run stops on the same cycle as before. The check included each example deck that used a mass-balance method. A mass-balance deck with `css.state_tolerance` 0 was already balance-only, and it loads unchanged. **None** and **Molar Profile** load unchanged.

## Accelerating the approach to CSS

The approach to CSS is often a slow geometric decay. The **CSS acceleration method** (`settings.acceleration_method`, default `none`) moves the bed state towards the CSS between cycles. It has four methods: `aitken`, `anderson`, `newton_krylov` and `newton`. `newton` is much faster on decks without connected streams that need more than approximately 100 cycles. For the other decks, use `anderson` first. Use an acceleration method together with a CSS method. Without a CSS method, the run still does each cycle.

**Aitken (Graves-Morris)** (`aitken`) operates as follows:

1. It collects the end-of-cycle states of three natural cycles.
2. It extrapolates the slow fields (loadings, solid and wall temperatures, mole fractions) towards the fixed point, with one shared coefficient. The jump is limited to 20 natural cycle-to-cycle steps (`kMaxStepMultiple`).
3. It checks the jump in a throwaway integrator.
4. It applies the jump only if the check passes. Then it collects a new set of three cycles.

An acceleration method never makes a run fail. The solver skips a jump that does not integrate. Aitken also skips a window of three cycles that is not a geometric decay. The log then gives *CSS acceleration skipped* and the reason. In the [Perez 2019 tutorial](perez-2019-vpsa.md), Aitken moved the CSS stop from cycle 82 to 29. The [Numerics](numerics.md#cyclic-steady-state-detection-and-acceleration) page describes the algorithm.

**Anderson** (`anderson`) moves the same slow fields along a combination of up to four earlier cycle-to-cycle steps (`kAndersonDepth`), not along one step. Thus one jump can remove several slowly decaying modes, where Aitken removes one. Anderson jumps at most every other cycle. Each jump goes through the same check in a throwaway integrator. Anderson skips a jump whose fit leaves more than half of the remaining cycle-to-cycle change (`kAndersonMaxResidualRatio` = 0.5).

No method jumps after a cycle that passed the single-cycle test of the CSS method. The stop rule then counts quiet cycles, and the cycle after a jump fails its test and starts the count again.

The table gives the results on the shipped decks with their own CSS settings. Perez 2019 A and E are the feed-loaded decks of the [reference check](#verification-against-a-long-reference). The CSS stop is the cycle of the stop (0-based). The errors are those of the CO₂ purity and recovery at the stop, against a long plain run with the CSS check off. The reference cycle is 499 for Perez 2019 A, and 999 for Perez 2019 E and Haghpanah 2013 Fig. 5. Measured 2026-12-12 on the shipped grids, with End-of-cycle state and the rule that a cycle whose state change rises does not pass:

| Deck | Method | CSS stop | Purity error | Recovery error |
|---|---|---|---|---|
| Perez 2019 A | none | 53 | 6.6×10⁻⁷ | 2.8×10⁻⁵ |
| | Aitken | 35 | 6.4×10⁻⁷ | 2.7×10⁻⁵ |
| | Anderson | 31 | 1.6×10⁻⁷ | 5.2×10⁻⁶ |
| Perez 2019 E | none | 166 | 4.4×10⁻⁵ | 4.8×10⁻⁵ |
| | Aitken | 41 | 4.0×10⁻⁵ | 3.6×10⁻⁵ |
| | Anderson | 30 | 3.1×10⁻⁵ | 8.6×10⁻⁵ |
| Haghpanah 2013 Fig. 5 | none | 95 | 3.9×10⁻⁷ | 1.8×10⁻⁵ |
| | Aitken | 47 | 5.7×10⁻⁷ | 1.5×10⁻⁵ |
| | Anderson | 38 | 5.9×10⁻⁷ | 1.6×10⁻⁵ |
| Nguyen 2023 X | none | 912 | | |
| | Aitken | 182 | | |
| | Anderson | 94 | | |

Both methods fit their jump in the norm of the [state test](#state-test): the mole fractions are absolute, and the total loading scales the loadings. Before issue #466, the methods scaled each field by its own RMS. A component that is absent at the end of the cycle then holds only round-off. An example is N₂ after the evacuation of Haghpanah 2013 Fig. 5, at a mole fraction of approximately 10⁻¹¹. That round-off had the same weight as the real change of the bed. The jumps followed the round-off. On that deck Aitken stopped at cycle 87 and Anderson at 249, against 86 for the plain run. (That was the deck before the heat-of-adsorption convention fix of 0.20, which moved its plain stop to 95.)

Over their last 300 cycles, the long reference runs move by these amounts:

| Reference run | Purity | Recovery |
|---|---|---|
| Perez 2019 A | 4×10⁻⁸ | 1.7×10⁻⁶ |
| Perez 2019 E | 4×10⁻⁷ | 5.9×10⁻⁶ |

Anderson gives the largest gain where the approach to CSS is slow (Perez 2019 E, Nguyen 2023 X). On a deck that converges in a few tens of cycles (Perez 2019 A), it stops a few cycles before Aitken. The stop rule limits the change of the bed state, not the change of each KPI. Thus a stop can be closer in one KPI and further in the other. On Perez 2019 E, the recovery error of Anderson is larger than that of the plain stop. But its bed state is two times as close to the reference: 13 ε against 26 ε in the [reference check](#verification-against-a-long-reference).

### Newton–Krylov

!!! note "Changed in 0.20"
    The start rule on the natural change and the cap of 40 extra cycles for each solve. Before 0.20, the first solve always ran after the fourth cycle, and a solve could run up to eight Newton steps of up to 30 Krylov vectors each. On the decks of the acceleration tests, Newton–Krylov now needs fewer cycles in total (logged plus extra) than no acceleration. See the table below.

Aitken and Anderson extrapolate from cycles that the run already made. **Newton–Krylov** (`newton_krylov`) solves for the cyclic steady state directly. Let $x$ be the bed state at the start of a cycle and $G(x)$ the state one cycle later. The CSS is the root of

$$
F(x) = G(x) - x = 0.
$$

Newton's method solves $(I - J)\,d = F(x)$ for a step $d$, with $J = \partial G/\partial x$ the Jacobian of the cycle map. It then moves to $x + \alpha d$. The solver never assembles $J$. GMRES solves the linear system. GMRES needs only products $J v$, and each product is a finite difference of the cycle map:

$$
J v \approx \frac{G(x + h v) - G(x)}{h}
$$

Each Krylov vector thus costs one plain cycle. The eigenvalues of $I - J$ are near 1, except for the few slow Floquet modes that make the approach to CSS slow. Thus GMRES needs few vectors for each Newton step (at most 30, `kNewtonMaxKrylov`). The extra cycles run in a scratch copy of the simulation. The copy starts from the state that the run holds at the end of a cycle. The run, its log and its KPIs see only the result: one jump, through the same projection and throwaway-integrator check as Aitken and Anderson.

**Why finite differences.** The [cycle-map Jacobian by forward sensitivities](#cycle-map-jacobian-by-forward-sensitivities-prototype) does not work across the step switches of a PSA cycle. A finite difference runs only plain cycles, so it works there. The increment is the important item. $G$ carries the integrator error, approximately `settings.reltol`. Thus the solver scales $h$ to that noise. The RMS size of the perturbation, in the scaled state, is $\sqrt{\text{reltol}}\,(1 + \text{RMS of the scaled state})$. This value balances the truncation error of the difference (of order $h$) against the noise divided by $h$. It gives $J v$ to approximately $\sqrt{\text{reltol}}$ (10⁻³ at the default reltol). Newton's method is then inexact, and the linear solve does not have to be more accurate than that. GMRES stops at a residual $\eta\,\lVert F\rVert$. The forcing term $\eta$ is that of Eisenstat and Walker (1996, choice 2): $\eta_k = 0.9\,(\lVert F_k\rVert/\lVert F_{k-1}\rVert)^2$, between 10⁻³ and 0.5, with the start value 0.1.

**The unknowns** are each differential field of the bed in its cells: loadings, mole fractions, total gas concentration, and fluid, solid and wall temperatures. The scales are those of the [state test](#state-test), and the concentration has its RMS as scale. The residual $\lVert F\rVert$ uses the norm of the state test: the largest, over the fields, of the RMS scaled change. Newton–Krylov also moves the gas concentration and the fluid temperature, which Aitken and Anderson do not move. With these two fields held at the values of the run, a solve converged in the scratch copy, but the run did not. On Perez 2019 A, each subsequent cycle again moved by 2×10⁻³. The solver holds the endpoint histories (connected streams, buffer tanks) during a solve. The cycles of the run update them between solves.

**When a solve starts.** The first solve runs after the fourth cycle (cycle index 3, `kNewtonFirstCycle`) at the earliest. It runs only when the natural cycle-to-cycle change (the $\Delta_{\text{state}}$ of the state test) is 0.05 or less (`kNewtonStartChange`). It starts from the end state of that cycle. Further from the CSS, the cycle map is too nonlinear, and the Newton steps do not pay for their extra cycles. On Haghpanah 2013 Fig. 5 the change is still 0.26 after the fourth cycle. A solve there used 39 extra cycles to decrease $\lVert F\rVert$ from 0.15 to 0.009, and it did not converge. The shipped Perez and Nguyen decks are below 0.05 at that cycle, so their first solve does not change.

**The cycle cap.** One solve runs a maximum of 40 extra cycles (`kNewtonMaxCyclesPerSolve`): $G(x_0)$, the Krylov vectors and the line search together. When the cap is near, GMRES stops early and leaves one cycle for the step. The solver takes that step as usual. The solve ends (outcome *cycle limit*) when fewer than two cycles are left. The run then jumps to $G$ of the best iterate. A solve that the cap ended counts as not converged (see below).

**A solve.** The solve applies these rules:

1. **Damping.** The solver damps each Newton step with the rule of Glover, Papathanasiou and Pini. When some entries become negative, $\alpha$ is the smallest $x_i/(2(x_i - x_{i,\text{new}}))$ over those entries (half of the distance to zero). Otherwise $\alpha = 1$.
2. **Entries near zero.** An entry that is already within the tolerance of the solve from zero (in the scaled state) does not limit the step. The solver clips it to zero, which moves the state by less than the tolerance. A component that is absent at the end of the cycle holds only round-off there. An example is N₂ after the evacuation of a CO₂ VSA cycle, at a mole fraction of approximately 10⁻¹¹. Before this rule, these entries limited each step to $\alpha \approx 10^{-7}$, and no solve could move (issue #466).
3. **Acceptance.** The solver accepts a step when it decreases $\lVert F\rVert$. If not, it halves the step one time. If the half step does not decrease $\lVert F\rVert$, the solve ends. The run then jumps to $G$ of the best iterate.
4. **Stop.** A solve stops at $\lVert F\rVert \le 10\,\text{reltol}$ (ten times the noise floor of the state norm), or after eight Newton steps (`kNewtonMaxIterations`).
5. **After a converged solve**, the run continues with plain cycles, and the stop rule usually ends it a few cycles later. The run solves again only if the natural cycle-to-cycle change becomes more than 10 times (`kNewtonRetryFactor`) the larger of the residual of that solve and 10 `settings.reltol`.
6. **After a solve that did not converge**, Anderson runs for five cycles (`kNewtonCooldownCycles`). The next solve then runs its cycles at reltol/100 and stops at 10 times that value.

Without a cycle map (a C++ `CoupledSolver` run that does not start through `Simulation`), the method operates as Anderson.

The table gives the results on the shipped decks, with their own grid, start and CSS rule. The cycle equivalents are the logged cycles plus the extra cycles of the solves. $c$ is the distance from a long plain reference, in multiples of the state tolerance ε = 2×10⁻⁵, as in the [reference check](#verification-against-a-long-reference):

| Deck | Method | CSS stop | Cycle equivalents | Newton steps (Krylov vectors) | c state | c KPIs |
|---|---|---|---|---|---|---|
| Perez 2019 A | none | 53 | 54 | | 4.0 | 1.4 |
| | Anderson | 31 | 32 | | | |
| | Newton–Krylov | 7 | 40 | 3 (9, 10, 9) | 0.38 | 0.21 |
| Perez 2019 E | none | 166 | 167 | | 27 | 2.3 |
| | Anderson | 30 | 31 | | | |
| | Newton–Krylov | 10 | 46 | 5 (3, 4, 6, 8, 8) | 5.8 | 0.25 |
| Nguyen 2023 X | none | 912 | 913 | | | |
| | Anderson | 94 | 95 | | | |
| | Newton–Krylov | 13 | 94 | 6 + 2, in two solves | — | — |
| Haghpanah 2013 Fig. 5 | none | 95 | 96 | | | |
| | Anderson | 38 | 39 | | | |
| | Newton–Krylov | 15 | 40 | 3 (2, 11, 7) | | |

The CSS stop is the cycle at which the stop rule fired, as the run reports it. These rows come from the test `NewtonKrylovCSSReference` (`core/test/integration/test_newton_krylov_css.cpp`), measured 2026-12-12 on the shipped grids (`ADSIM_CSS_CELL_FRACTION=1`), with End-of-cycle state and the rule that a cycle whose state change rises does not pass:

- the none and Newton–Krylov rows of Perez 2019 A and E,
- the Newton–Krylov row of Nguyen 2023 X.

In the slow tier, that test runs Perez 2019 A and Nguyen 2023 X at half their cells. There Perez 2019 A uses 36 cycle equivalents and ends 0.46 ε (state) and 0.20 ε (KPIs) from its reference. 50 plain cycles move the end state of Nguyen 2023 X by 1.1 ε. The other rows are the runs of the [table above](#accelerating-the-approach-to-css): the Anderson rows, the none row of Nguyen 2023 X and the Haghpanah 2013 Fig. 5 rows (its shipped 10 cells). They were measured on the same day on the same decks and grids. Before the start rule and the cap, Nguyen 2023 X used 129 cycle equivalents (two solves of 62 and 53 extra cycles). Haghpanah 2013 Fig. 5 used 97 (two solves, after cycles 4 and 10, of 39 and 44), one more than no acceleration.

The reference of Perez 2019 A moves by 0.003 ε, and that of Perez 2019 E by 0.10 ε. Nguyen 2023 X has no practical plain reference. Its slowest Floquet multiplier is approximately 0.998, so a plain run still moves after a thousand cycles. Instead, 50 plain cycles that continue from the Newton–Krylov end state move it by 0.52 ε (Perez 2019 A: 0.38 ε, Perez 2019 E: 5.4 ε). The cap ends the first solve on Nguyen 2023 X at $\lVert F\rVert$ = 1.0×10⁻⁴ (Krylov vectors 3, 4, 6, 7, 10, 3). The second solve, after five Anderson cycles, runs at reltol 10⁻⁸. It decreases $\lVert F\rVert$ from 1.4×10⁻⁴ to 7.4×10⁻⁷ (Krylov vectors 12, 25) before the cap ends it too. Without the tighter tolerance after a capped solve, that solve would stop at $\lVert F\rVert$ = 6×10⁻⁶ at the reltol of the deck. Then 50 plain cycles would move its end state by 10 ε. With a cap of 30, they would move it by 40 ε.

**What the measurements show.**

- **The finite-difference increment.** At the reltol of the deck (10⁻⁶), $J v$ to approximately 10⁻³ is sufficient on both Perez decks. The first solve converges, at a dominant multiplier of approximately 0.97 on Perez 2019 E. It is not sufficient on Nguyen 2023 X. A slow mode of multiplier $\mu$ puts an eigenvalue $1 - \mu$ = 0.002 in $I - J$, which is as small as the error of $J v$. The Newton direction along that mode is then wrong, and the steps stop decreasing $\lVert F\rVert$. With each solve at the reltol of the deck, Nguyen 2023 X used 299 cycle equivalents, against 190 for Anderson at that time (95 now). Solve cycles at reltol/100 from the start cost time on the fast decks:
    - Perez 2019 A, before its gas hold-up change: 39 s instead of 28 s, for one more cycle equivalent.
    - Perez 2019 E: 51 instead of 65 cycle equivalents, but the same 22 s.
    - Nguyen 2023 X: 152 cycle equivalents, 56 s instead of 81 s.

    For this reason the solver uses the tighter tolerance only after a solve fails.
- **Krylov vectors for each Newton step.** Three to ten on the Perez decks. This is approximately the number of slow modes, as the Floquet argument predicts. The last steps of a solve need more, because near the noise floor GMRES must resolve the slow mode itself. The slow mode of Nguyen 2023 X needs up to 30, the limit for each step.
- **Cost from cold.** 40 to 46 cycle equivalents on the Perez decks, 40 on Haghpanah 2013 Fig. 5 and 94 on Nguyen 2023 X. This is fewer than no acceleration on each deck. It is approximately the same as Anderson on Haghpanah 2013 Fig. 5 and Nguyen 2023 X, and 8 and 15 more than Anderson on Perez 2019 A and E. The run stops at cycle 7 to 15, and the extra cycles of the solves are most of the cost. The start rule and the cap were selected on these decks. A start threshold of 0.01 or 0.003 delays the Haghpanah solve to cycle 22 or 24, for 44 or 45 cycle equivalents. A cap of 50 cost Nguyen 2023 X 111.
- **The cap and the tighter tolerance.** A solve that the cap ends counts as not converged. Thus the next solve runs its cycles at reltol/100. On Nguyen 2023 X the first solve reaches the cap at $\lVert F\rVert$ = 10⁻⁴. The tighter second solve leaves the end state 0.5 ε from its fixed point.
- **The main gain is the end state.** A solve stops at a residual $r$, which leaves approximately $r/(1 - \mu)$ along the slowest mode. On Perez 2019 A that is 0.4 ε from the reference, against 4.0 ε for the plain stop. On Perez 2019 E it is 5.8 ε, against 27 ε. The remaining distance decreases with the tolerance of the solve, that is with `settings.reltol`.
- **Below the noise floor.** For a deeper CSS, decrease `settings.reltol`. The tolerance of the solve follows it. On Perez 2019 A (20 cells) at reltol 10⁻¹², one solve decreases $\lVert F\rVert$ from 5.0×10⁻³ through 5.0×10⁻⁴, 3.2×10⁻⁵, 1.7×10⁻⁶ and 1.8×10⁻⁸ to 6.0×10⁻⁹. The contraction factors are 0.10, 0.064, 0.053 and 0.011 down to the floor. This is superlinear, as inexact Newton must be. It uses 57 extra cycles (that test removes the cycle cap, which would end the solve at 40). Below approximately 10⁻⁸, the absolute tolerances of the integrator set the floor: 10⁻⁸ mol/kg on the loadings and 10⁻⁴ K on the temperatures. Reltol does not change them. The solve stops at 1.2×10⁻⁸ at reltol 10⁻¹⁰.
- **Warm starts.** From the CSS of a neighbouring design (feed step 5 % longer, coarse Perez 2019 A), the first solve needs two Newton steps ($\lVert F\rVert$ 1.8×10⁻⁴ → 2.4×10⁻⁵ → 7.9×10⁻⁶) and 15 extra cycles. This is the situation of the [warm-started optimiser](#warm-started-optimisation-and-studies), and of a gradient that comes from a perturbed design.

**When to use it.** Use Newton–Krylov when the state at CSS is important. Examples are a comparison of designs with small differences, finite-difference gradients, and a slow deck whose plain stop ends far from its CSS. From cold, it costs approximately as much as Anderson, or a little more. It ends closer to the CSS, and much closer with a tighter reltol. For a quick look at the KPIs of a deck, Anderson gives the same result. The run reports each solve in two locations:

- the solver log at level *medium* (*Newton-Krylov: |F| … -> … in N Newton step(s) …*, then the residual history),
- `sim.css_history()`, at the cycle after which the solve ran.

```python
import skarstrom

sim = skarstrom.examples.Perez2019_A.load()
sim.settings.acceleration_method = "newton_krylov"
result = sim.run()
for rec in sim.css_history():
    if rec.newton_iterations >= 0:  # a solve ran after this cycle
        print(rec.cycle, rec.newton_iterations, rec.newton_cycles, rec.newton_krylov_vectors,
              rec.newton_residuals, rec.floquet_multiplier, rec.newton_outcome)
```

| Field of `sim.css_history()` | Meaning |
|---|---|
| `newton_iterations` | Accepted Newton steps of the solve after this cycle. -1 when no solve ran. |
| `newton_cycles` | Extra cycles of the solve (cycle equivalents). |
| `newton_krylov_vectors` | Krylov vectors of each Newton step. |
| `newton_residuals` | $\lVert F\rVert$ at each accepted iterate, the start first, in the norm of `state_change`. |
| `floquet_multiplier` | Dominant Floquet multiplier of the cycle map: the largest $\lvert 1 - \theta\rvert$ over the eigenvalues $\theta$ of the Hessenberg matrix of GMRES (the Ritz values of $I - J$). |
| `newton_outcome` | Why the solve ended: `converged`, `iteration limit`, `cycle limit`, `the Newton step did not reduce the residual`, `a Krylov cycle failed`, `the cycle from the start state failed` or `the cycle map could not start`. |

The multiplier includes only the directions that the Krylov basis explored. Thus a solve that needed few vectors can miss the slowest mode (0.30 on the first solve of Nguyen 2023 X, 0.99 on the second). The C++ API is:

- `AccelerationMethod::NEWTON_KRYLOV`,
- `Simulation::NewtonKrylovRecords()` (*New in 0.21.*), or `CSSAccelerator::NewtonRecords()` on the accelerator of the solver,
- the generic solver `SolveFixedPointNewtonKrylov` in `adsim/solver/newton_krylov.h`.

## Restarting from a cycle state and warm starts

A completed run keeps its **final state**: the state at the end of its last cycle. The final state holds all the data that the next cycle needs:

- The DAE unknowns in each cell: concentrations, temperatures, mole fractions, loadings, pressure and velocity.
- The logged history of each endpoint. A [connected](connecting-beds.md) inlet replays the logged outlet of its partner. When the partner runs later in the cycle, that log comes from the previous cycle.
- The buffer-tank summaries that a tank inlet reads from its source step.

Thus a run that starts from the final state gives the cycle that the original run would do next. The two agree to within the integrator tolerance (approximately 10⁻⁵ relative on the example decks). Without the histories, the restart is wrong by 20–25 % on a deck whose equalisation or buffer tank reads a later step.

```python
import skarstrom as sk

sim = sk.examples.Perez2019_A.load()
sim.run()                              # reaches CSS after 68 cycles
x = sim.final_state()                  # a skarstrom.CycleState

other = sk.examples.Perez2019_A.load()
other.run(initial_state=x)             # this run starts from x: CSS again after 4 cycles
other.set_initial_state(x)             # or: every later run starts from x

other.run_cycle(x)                     # exactly one cycle from x
gx = other.final_state()               # the cycle map applied to x
gx.differential                        # the differential unknowns as one vector
gx.field("Mole Fraction", "CarbonDioxide")
```

- `run_cycle()` without a state continues from the final state of the last run. Thus repeated calls step through the cycles one at a time. Without a final state, it starts from the warm-start state if one is set, and else from the initial conditions. It does not change the number of cycles of the deck.
- A warm-started run counts the cycles behind the state (`CycleState.cycles`) towards the **minimum cycles**. The consecutive-cycles rule still applies, and the first cycle has no earlier cycle in the log for the comparison. With the defaults (3 consecutive cycles), a run from a state at CSS thus stops after 4 cycles. On the example decks: Perez2019_A 68 → 4 cycles, Nguyen2023_Exp_VI 75 → 4, Illustrative_TSA_13X 24 → 4, with the same purity and recovery to 10⁻⁵.
- After an edit, a warm start from the previous CSS saves fewer cycles. The cycles must still move the bed to the new CSS (see [Warm starts after an edit](#warm-starts-after-an-edit)).
- The engine refuses a state that does not fit the deck, and gives the reason. `sim.check_state(x)` returns the reason (an empty string when the state fits). `set_initial_state` raises `ValueError`. A state does not fit when the components, layers or void regions are different, or when the steps or endpoints are different. Different cell counts and step times are not reasons: the run adapts the state (see below). A different state layout, for example another energy-balance mode, makes the run fail with the reason.
- The state is kept for the session only. The engine never writes it to the deck file. The next run and a deck load clear the final state. The warm-start state stays until `clear_initial_state()` or a deck load.

In C++, the same items are `Simulation::FinalState`, `RunOptions::initial_state`, `SetInitialState`, `ClearInitialState`, `RunCycle` and `CheckState`, with the state in `adsim/solver/cycle_state.h`.

The chunked run (`Start` / `Advance`, for a caller that controls the solver itself) operates as a blocking run:

- `Start(log_level, on_message, &state)` starts from a state. Without a state, `Start` uses the `SetInitialState` state if it is set.
- The run adapts the state to the deck first, and its cycles count towards the minimum cycles.
- If the state does not fit, `Start` returns false with the reason in the result message.
- A chunked run that completes or reaches CSS keeps its `FinalState()`. A run that failed or stopped has none.
- To use the [state cache](#warm-started-optimisation-and-studies) in such a loop, see the comment at the top of `adsim/solver/state_cache.h`.

### Moving a state to another grid

A state from one grid can start a run on another grid of the same deck, with different cells in each layer. The run transfers the state first:

- In each layer, the run remaps each field of each cell with overlap-weighted cell averages on the uniform cells of the layer. The remap keeps the layer average of each field and never makes new extremes.
- The run remaps the gas as component concentrations, and the fluid temperature weighted with the gas concentration (this keeps the sensible heat of the gas). It then calculates the composition and the pressure from them. Thus the pressure is the plain cell average of the old pressure and has no new extremes.
- Thus the remap keeps the gas and adsorbed inventory of each component in each layer, to rounding: fine to coarse, coarse to fine, and between uneven counts.
- The run interpolates the velocity. It is only a start value. The consistent-initial-condition step of the solver sets it and the other algebraic variables, as for each warm start.
- The connection histories and buffer-tank summaries belong to steps, not cells. Thus the run keeps them unchanged.
- A refinement by a whole-number ratio followed by the opposite coarsening gives the original state.

Thus a grid-refinement study can start each level from the CSS of the previous level. On a two-layer test deck, the refined grid (12 + 8 cells) reached CSS in 4 cycles from the CSS of the coarse grid (6 + 4), against 22 cycles from cold. The table gives the example decks:

| Deck (cells) | Cold | Warm from the coarse CSS |
|---|---|---|
| Illustrative_TSA_13X (20 → 40) | 24 | 10 |
| Perez2019_A (20 → 40) | 68 | 14 |
| Nguyen2023_Exp_VI (20 → 40) | 73 | 29 |

The numbers are cycles to CSS, measured 2026-12-12. The purity and recovery agree with the cold run to 10⁻⁵. The exception is the recovery of Perez2019_A, which has the slowest approach to CSS: 8×10⁻⁵.

In C++ the transfer is `RemapCycleState` in `adsim/solver/cycle_state.h`. `Simulation::RemapState` gives the same function.

### Changed step times

When the time of a step changed after the engine took the state, the run stretches the logged histories of that step onto the new duration. The shape stays the same in step-relative time. Thus a connected inlet replays the same profile over the new step. The run scales the total moles in the buffer-tank summaries with the duration, so the average flow stays the same. When the old or new time of a step is zero, the run clears the histories of that step, and its consumers use their first-cycle values. The first cycle then removes the errors of the stretch.

`sim.prepare_state(x)` returns the state as the run would start from it, together with a note that says what the run did to it. The run puts the same note in its messages (*Initial state: ...*). In C++ this is `Simulation::PrepareState` / `PrepareCycleState`.

### Warm starts after an edit

A study changes the deck between runs. A warm start from the CSS of the previous run reaches the new CSS with the same purity and recovery as a cold start of the edited deck, in fewer cycles. The table gives the example decks as shipped. Each run is a warm start from the CSS of the unedited deck. The numbers are the cycles to CSS, measured 2026-12-12 with End-of-cycle state and the rule that a cycle whose state change rises does not pass:

| Deck (cells, base CSS cycles) | Edit | Cold | Warm | Purity / recovery difference |
|---|---|---|---|---|
| Illustrative_TSA_13X (30 cells, 24) | Adsorption step +10 % | 16 | 9 | 3e-8 / 5e-7 |
| Illustrative_TSA_13X | feed CO₂ 0.15 → 0.20 | 10 | 6 | 5e-8 / 5e-7 |
| Illustrative_TSA_13X | cells × 1.5 (30 → 45) | 24 | 8 | 4e-7 / 3e-6 |
| Perez2019_A (80 cells, 68) | Feed step +10 % | 64 | 32 | 7e-8 / 2e-6 |
| Perez2019_A | feed CO₂ 0.15 → 0.20 | 67 | 44 | 5e-10 / 3e-7 |
| Perez2019_A | cells × 1.5 (80 → 120) | 68 | 5 | 1e-6 / 4e-5 |
| Nguyen2023_Exp_VI (80 cells, 75) | Feed 2 step +10 % | 64 | 46 | 2e-6 / 2e-5 |
| Nguyen2023_Exp_VI | connected Feed 1 + Pressurisation 50 → 55 s (histories stretched) | 71 | 41 | 3e-6 / 2e-5 |
| Nguyen2023_Exp_VI | feed CO₂ 0.15 → 0.20 | 48 | 44 | 5e-6 / 5e-5 |
| Nguyen2023_Exp_VI | cells × 1.5 (80 → 120) | 75 | 15 | 3e-6 / 9e-6 |

**A change of the flow through a connection.** A connection can join two set-flow streams, for example a light-reflux draw and a light-reflux inlet. The outlet of such a pair reads its flow from the deck in each cycle, and the inlet replays it (see [Two set-flow streams](connecting-beds.md#two-set-flow-streams)). Thus a warm start with a new flow reaches the CSS of a cold start with that flow. If the inlet step comes before the outlet step, the first cycle still replays the flow in the state. The next cycles use the new flow. *Changed in 0.28:* before, a warm start kept the flow in the state, and the run reported CSS with the KPIs of the old flow. This had the same effect on the [warm-started optimisation and studies](#warm-started-optimisation-and-studies) and on a warm-started run with Newton–Krylov.

The test `SetFlowConnection.*` (`core/test/integration/test_set_flow_connection.cpp`) compares a warm start and a cold start after a flow change. It covers the two step orders, a molar flow and a velocity, the optimiser and Newton–Krylov.

The saving is largest when the edit leaves the bed near its old CSS, as with a grid refinement. An edit that moves the CSS a long distance still needs many cycles of slow approach. The largest differences come from the cycle where the stop rule stops each run, not from the start.

### Warm-started optimisation and studies

An optimisation or a sensitivity study runs the same deck many times at nearby points. Thus each run can start from the CSS of an earlier run. The engine keeps those states in a `CycleStateCache` (`adsim/solver/state_cache.h`), with the decision vector as the key. It starts each new run from the state of the **nearest** point that it evaluated before. The distance is Euclidean, in the variables scaled to [0, 1] by their bounds. A sensitivity study uses the probability coordinates of the runs. The cache uses the nearest point, not the previous point, because a global optimiser jumps across the full box at first. Thus the previous candidate is often far away.

- **On by default** in `skarstrom.optimisation.optimise` / `OptimizeSimulation` and in sensitivity studies. `warm_start=False` (CLI `--no-warm-start` on `skarstrom optimise` and `skarstrom sensitivity`) runs each point cold.
- **The reported optimum is cold.** After the search, the optimiser runs the optimum again from the initial conditions of the deck. The result of that run is the reported cost and KPIs. The value of the search is in `search_cost`.
- **The cache keeps only CSS states.** A run that stops at the cycle limit ends in a state that depends on its start. Thus the cache does not use it again. A deck without a CSS check, or a fixed-cycle study that never reaches CSS, runs each point cold.
- **The cache skips a state that does not fit.** The start uses the warm-start path above, so changed step times and cell counts are fine. The engine refuses a cached state of another structure (components, layers, steps or endpoints). The run is then cold, and the `note` of the evaluation gives the reason. The engine runs a failed warm-started run again, cold.
- **Warm runs stop at the same CSS within the bound, not bit for bit.** With several worker processes in a study, each process keeps its own states. Thus the start state of each run depends on the scheduling.

The measurements used three example decks as shipped, with the CSS settings of the deck (ε = `css.state_tolerance` = 2×10⁻⁵). They were made on 2026-12-12 with End-of-cycle state and the rule that a cycle whose state change rises does not pass:

- The optimisation changes two step times (Adsorption and Heating on `Illustrative_TSA_13X`, Feed and Evacuation on the other two) over ±20 % of the value of the deck. It maximises the purity + recovery of CO₂, with 20 evaluations (5 initial samples).
- The study is a Morris screening of the same two step times at ±10 %, with 4 trajectories (12 runs).
- Cycles and wall times are means for each run, including the first (cold) run. The wall times are from one Linux run with three jobs on four cores. Read them to approximately 15 %.

| Deck (cold CSS cycles) | Task | Cycles per run, cold → warm | Wall time per run, cold → warm | Largest KPI difference warm vs cold | Optimum: cold re-run vs search |
|---|---|---|---|---|---|
| Illustrative_TSA_13X (24) | optimisation | 17.2 → 8.9 | 4.9 → 2.6 s | 0.4 ε | 0.002 ε |
| | screening | 24.8 → 14.2 | 6.4 → 3.8 s | 0.3 ε | — |
| Perez2019_A (68) | optimisation | 70.2 → 22.1 | 65 → 22 s | 4.9 ε | 5.2 ε |
| | screening | 68.9 → 29.3 | 66 → 30 s | 4.1 ε | — |
| Nguyen2023_Exp_I (36) | optimisation | 38.7 → 18.9 | 31 → 15 s | 0.8 ε | 0.25 ε |
| | screening | 36.8 → 21.1 | 32 → 18 s | 0.8 ε | — |

The KPI difference is the largest difference in CO₂ purity or recovery between a warm run and a cold run at the same point. For the optimisation, the points are those that both searches evaluated: the initial samples and any later equal points. The last column compares the cold re-run of the optimum with the value that the warm-started search found for it.

- **A warm-started run needs approximately half the cycles of a cold run, or fewer.** It needs 1.7–3.2× fewer cycles and 1.7–3.0× less wall time for each run. The gain is largest on `Perez2019_A`, the deck with the slowest approach to CSS. A full 20-evaluation optimisation of `Perez2019_A` took 8.5 min instead of 23 min.
- **All differences are within the bound** of this page ($c \le 100$). The largest difference is 4.9 ε, on `Perez2019_A`, the deck with the slowest convergence, as in [the verification](#verification-against-a-long-reference).
- **The searches end at the same optimum.** On `Illustrative_TSA_13X` both searches find the same corner of the box. On `Nguyen2023_Exp_I` the optimum of the warm search is 0.7 s of feed time from that of the cold search, and its cold cost is 0.4 ε higher. On `Perez2019_A` the objective is flat near the optimum. The warm search stops 2.9 s of feed time from the cold search, with a cold cost 3.5 ε higher (7×10⁻⁵ in purity + recovery). Two searches whose costs differ by a few ε follow different paths through the box. That is a property of the search, not an error of the warm start.
- **The μ\* values of the screening agree to 1 %** on each deck and output (to 0.6 % in purity and recovery). Thus the ranking is the same. The noise of a run from the stop rule is a few ε at most. Keep the effects that you measure well above it. Decrease `css.state_tolerance` for the study (see [Sensitivity Analysis](sensitivity.md#rules-that-keep-the-numbers-honest)).

## Verification against a long reference

The slow-tier test `core/test/validation/test_css_reference.cpp` checks, deck by deck, that a run that stopped at CSS reached the cyclic steady state of a much longer run. It compares the end-of-cycle state, not only the KPIs. For each deck it makes these runs:

- **plain**: a run to CSS with the rule of the deck.
- **Aitken** and **Anderson**: the same run with each acceleration method.
- **warm**: a warm start from the reference end state, with each loading multiplied by 0.8 and each temperature increased by 10 K. The run goes to CSS from a cycle count of 0.
- **reference**: the plain stop, continued with the CSS check off, for two segments of max(100, plain stop + 1) cycles each.

A CSS tolerance 100 times tighter than the default (2×10⁻⁷) is below the noise of the state change, approximately 10⁻⁶ at the default `settings.reltol`. Such a tolerance stops only by chance. For this reason the reference is a fixed long run. The distance between the ends of its two segments (the *drift*) shows how far the reference itself is from the true CSS.

The test compares each run with the reference in three ways:

- **State**: the largest, over the fields, of the RMS difference divided by the scale of the [state test](#state-test). The scale is the RMS total loading for the loadings, 1 for the mole fractions, and the RMS value for the pressure and the fluid, solid and wall temperatures. (This comparison includes the pressure. The state test of the stop rule does not.)
- **Histories**: the logged run of each endpoint, through the moles that it passed (relative to the largest endpoint flow) and their average composition.
- **KPIs**: the purity and recovery of each tracked component, as absolute differences.

The test divides each distance by the state tolerance $\varepsilon$ of the stop (2×10⁻⁵ on each deck) to get $c$. A stop at tolerance $\varepsilon$ must be within $c\thinspace\varepsilon$ of the reference. The test holds each deck and method to one bound, $c \le 100$. It requires a reference drift of at most $1\cdot\varepsilon$. It prints the measured $c$ of each run:

| Deck | Run | CSS stop | $c$ state | $c$ histories | $c$ KPIs |
|---|---|---|---|---|---|
| `Illustrative_TSA_13X` | plain | 23 | 0.12 | 0.01 | 0.06 |
| | Aitken | 17 | 0.20 | 0.02 | 0.10 |
| | Anderson | 18 | 0.02 | 0.002 | 0.01 |
| | warm | 15 | 0.19 | 0.02 | 0.11 |
| `Perez2019_A` | plain | 53 | 3.9 | 1.3 | 1.4 |
| | Aitken | 35 | 3.8 | 1.1 | 1.4 |
| | Anderson | 31 | 0.72 | 0.18 | 0.27 |
| | warm | 58 | 3.8 | 1.3 | 1.4 |
| `Perez2019_E` | plain | 166 | 26 | 5.3 | 2.3 |
| | Aitken | 41 | 25 | 5.1 | 2.0 |
| | Anderson | 30 | 13 | 2.6 | 4.2 |
| | warm | 210 | 26 | 5.4 | 2.4 |
| `Nguyen2023_Exp_I` | plain | 35 | 2.5 | 0.47 | 0.30 |
| | Aitken | 20 | 2.3 | 0.42 | 0.20 |
| | Anderson | 20 | 0.45 | 0.08 | 0.08 |
| | warm | 41 | 2.2 | 0.40 | 0.27 |
| `Nguyen2023_Exp_VI` | plain | 74 | 7.2 | 2.4 | 0.53 |
| | Aitken | 29 | 1.1 | 0.17 | 0.39 |
| | Anderson | 23 | 7.2 | 1.4 | 2.4 |
| | warm | 78 | 7.2 | 2.4 | 0.53 |
| `Vysyaraju2024_PSA_exp1` (no KPI configured) | plain | 72 | 5.8 | 1.2 | — |
| | Aitken | 61 | 6.1 | 1.5 | — |
| | Anderson | 59 | 0.35 | 0.28 | — |
| | warm | 70 | 7.3 | 1.6 | — |
| `Ward2024` | plain | 159 | 21 | 1.5 | 0.53 |
| | Aitken | 134 | 19 | 1.3 | 0.48 |
| | Anderson | 94 | 10 | 0.92 | 0.27 |
| | warm | 147 | 21 | 1.5 | 0.54 |
| `FiveStepProductPurge` (no KPI configured, its deck has no CSS method, so the test runs it with End-of-cycle state) | plain | 95 | 9.0 | 1.2 | — |
| | Aitken | 44 | 2.9 | 0.55 | — |
| | Anderson | 43 | 12 | 1.3 | — |
| | warm | 88 | 8.9 | 1.4 | — |

The table describes the shipped decks. Thus it was measured on their shipped grids (2026-12-12, `ADSIM_CSS_CELL_FRACTION=1`). In the slow tier, the test runs each deck at half its cells in each layer, which costs less than half the time for each cycle. There the plain and warm stops and their $c$ stay near the values of this table (`Perez2019_E` plain: stop 165, $c$ 25, against 166 and 26. `Ward2024`: 160 and 20, against 159 and 21). The accelerated stops can be more different. Anderson ends 22 ε from the reference on `Ward2024` (10 here) and 4.8 ε on `Perez2019_A` (0.72 here), still far inside the bound. Each run stops on End-of-cycle state, with the rule that a cycle whose state change rises does not pass. Since the previous measurement (2026-12-03), the plain stops of `Perez2019_A` (47 to 53), `Perez2019_E` (163 to 166) and `Ward2024` (150 to 159) moved later. The stops of the other decks did not change.

Reference drifts, as multiples of $\varepsilon$ (state / histories / KPIs):

| Deck | Drift |
|---|---|
| `Illustrative_TSA_13X` | 0.008 / 0.004 / 0.01 |
| `Perez2019_A` | 0.002 / 0.02 / 0.003 |
| `Perez2019_E` | 0.10 / 0.19 / 0.10 |
| `Nguyen2023_Exp_I` | 0.02 / 0.009 / 0.002 |
| `Nguyen2023_Exp_VI` | 0.02 / 0.07 / 0.02 |
| `Vysyaraju2024_PSA_exp1` | 0.57 / 0.36 / — |
| `Ward2024` | 0.03 / 0.004 / 0.009 |
| `FiveStepProductPurge` | 0.02 / 0.08 / — |

A $c$ below the drift is at the resolution of the reference. That applies to the smallest TSA values.

The table shows these results:

- **Each stop is at the CSS of the reference, within the bound.** No stop is near $c = 100$. The furthest are the plain and warm stops of the decks with slow convergence: `Perez2019_E` ($c$ 26) and `Ward2024` (21). With a geometric approach of rate $\rho$, the error at a stop is approximately $\varepsilon\rho/(1-\rho)$ (see [What the defaults deliver](#what-the-defaults-deliver)). Thus a slow deck stops further away. Decrease `css.state_tolerance` for such a deck when the state itself is important.
- **The bed state is the strictest measure.** The KPIs settle before the loadings. On `Perez2019_E` the loadings of the plain stop are 26 ε from the reference, and its KPIs 2.3 ε.
- **Both acceleration methods stop sooner than the plain run on each deck, within the same bound.** On `Perez2019_E`, Anderson stops at cycle 30 within 13 ε, and Aitken at 41 within 25 ε. The plain run needs 166 cycles and ends 26 ε away. Anderson ends much closer than the plain run on `Perez2019_A`, `Perez2019_E`, `Nguyen2023_Exp_I`, `Vysyaraju2024_PSA_exp1` and `Ward2024`. On `Nguyen2023_Exp_VI` and `FiveStepProductPurge` it ends at approximately the same distance as the plain run, and Aitken ends closer.
- **A warm start from a perturbed state reaches the same CSS as the plain run**, with approximately the same $c$.

**Decks that the test does not run.** The test runs eight of the example decks. It does not run the others, for these reasons:

- The breakthrough decks (Casas 2012, Nguyen 2022, Streb 2021, Ward 2022) run one step one time and have no cyclic steady state.
- `Perez2019_F`, `Nguyen2023_Exp_VII` to `Exp_X` and the two Arora decks stop after 300 to 1550 cycles. A reference of three times that number would take 10 to 40 minutes for each deck.
- `Ferre2026_NaYF` takes approximately 1.2 s for each cycle, thus 15 minutes.
- `Perez2019_B` to `D1` and `Nguyen2023_Exp_II` to `V` are the same cycles as the decks above at other operating points.

## Independence from the starting state

The slow-tier test `core/test/validation/test_css_start_independence.cpp` checks that the cyclic steady state does not depend on the start of the run. It uses the decks of the [reference check](#verification-against-a-long-reference). It runs each deck to CSS with its own rule from several starts:

- **shipped**: the deck as shipped.
- **clean**: a gas of the weakly adsorbed component alone. The loadings always start in equilibrium with the initial gas, so only that component is adsorbed. This is N₂ for the CO₂/N₂ decks and He for `Vysyaraju2024_PSA_exp1`.
- **feed**: the feed gas, so the bed starts saturated with the feed.
- **hot** and **cold**: the state of the shipped deck after one cycle, with each temperature (fluid, solid, wall) increased or decreased by 40 K. The test gives this state through the warm-start API.
- **hot deck** and **cold deck**: the initial temperatures of the deck (gas and solid, wall) changed by ±40 K.
- **neighbour**: the CSS of a deck with the same cycle at another operating point, also through the warm-start API. The pairs are `Perez2019_A` from `Perez2019_B`, `Perez2019_E` from `Perez2019_D1`, `Nguyen2023_Exp_I` from `Exp_II` and `Exp_VI` from `Exp_VII`. The other decks have no such neighbour.

The test does not run a start again when it is the same as the shipped initial conditions. That is the feed start of the Perez and Nguyen decks and the clean start of the other decks.

The hot-deck and cold-deck starts change the initial temperature of the deck. Earlier engines calculated the gas heat capacities one time, at the pressure and temperature of the initial conditions, and kept them for the run. Thus a change of the initial temperature also changed the model. `Ward2024` with a start 40 K colder then converged to a different CSS (recovery 0.91746 against 0.91770, issue [#145](https://github.com/samaffleck/skarstrom/issues/145)). The heat capacities are now the ideal-gas $C_{p0}(T)$ at the local temperature ([Equation of State](equation-of-state.md#gas-heat-capacity)). Thus the initial temperature is only a start, and the hot-deck and cold-deck starts end where the hot and cold warm starts end. The initial composition sets no model parameter. Thus the clean and feed starts change it directly.

The test compares each start with the CSS of the shipped start, with the [same distances](#verification-against-a-long-reference) and the same bound, $c \le 100$. Two stops that approach the CSS from different sides can be apart by up to the sum of their distances from the CSS.

| Deck | Start | CSS stop | $c$ state | $c$ histories | $c$ KPIs |
|---|---|---|---|---|---|
| `Illustrative_TSA_13X` | shipped (clean) | 23 | | | |
| | feed | 14 | 0.27 | 0.03 | 0.14 |
| | hot | 20 | 0.08 | 0.008 | 0.04 |
| | cold | 22 | 0.05 | 0.006 | 0.03 |
| | hot deck | 22 | 0.08 | 0.008 | 0.03 |
| | cold deck | 23 | 0.02 | 0.002 | 0.01 |
| `Perez2019_A` | shipped (feed) | 53 | | | |
| | clean | 66 | 7.9 | 2.6 | 2.9 |
| | hot | 60 | 8.1 | 2.7 | 3.0 |
| | cold | 63 | 0.51 | 0.19 | 0.19 |
| | hot deck | 63 | 8.2 | 2.7 | 3.0 |
| | cold deck | 67 | 0.005 | 0.02 | 0.007 |
| | neighbour (B) | 38 | 7.9 | 2.6 | 2.9 |
| `Perez2019_E` | shipped (feed) | 166 | | | |
| | clean | 458 | 52 | 11 | 4.6 |
| | hot | 151 | 53 | 11 | 4.7 |
| | cold | 172 | 0.15 | 0.12 | 0.01 |
| | hot deck | 216 | 52 | 11 | 4.6 |
| | cold deck | 176 | 0.34 | 0.21 | 0.04 |
| | neighbour (D1) | 135 | 0.09 | 0.11 | 0.02 |
| `Nguyen2023_Exp_I` | shipped (feed) | 35 | | | |
| | clean | 44 | 4.8 | 0.88 | 0.58 |
| | hot | 45 | 4.9 | 0.91 | 0.59 |
| | cold | 45 | 0.10 | 0.02 | 0.009 |
| | hot deck | 46 | 5.0 | 0.91 | 0.60 |
| | cold deck | 47 | 0.37 | 0.06 | 0.05 |
| | neighbour (II) | 29 | 4.7 | 0.86 | 0.57 |
| `Nguyen2023_Exp_VI` | shipped (feed) | 74 | | | |
| | clean | 102 | 14 | 4.8 | 1.0 |
| | hot | 84 | 14 | 4.7 | 1.1 |
| | cold | 81 | 0.08 | 0.14 | 0.005 |
| | hot deck | 89 | 14 | 4.9 | 1.0 |
| | cold deck | 83 | 0.18 | 0.17 | 0.006 |
| | neighbour (VII) | 74 | 15 | 4.9 | 1.1 |
| `Vysyaraju2024_PSA_exp1` (no KPI configured) | shipped (clean) | 72 | | | |
| | feed | 78 | 11 | 2.2 | — |
| | hot | 85 | 0.65 | 0.23 | — |
| | cold | 79 | 13 | 2.6 | — |
| | hot deck | 83 | 1.8 | 0.47 | — |
| | cold deck | 79 | 13 | 2.3 | — |
| `Ward2024` | shipped (clean) | 159 | | | |
| | feed | 80 | 41 | 2.9 | 1.4 |
| | hot | 182 | 0.14 | 0.01 | 0.005 |
| | cold | 152 | 41 | 2.9 | 1.1 |
| | hot deck | 183 | 0.16 | 0.01 | 0.006 |
| | cold deck | 154 | 41 | 2.9 | 1.1 |
| `FiveStepProductPurge` (no KPI configured, End-of-cycle state, as in the reference check) | shipped (clean) | 95 | | | |
| | feed | 77 | 0.16 | 0.13 | — |
| | hot | 106 | 0.06 | 0.15 | — |
| | cold | 90 | 18 | 2.2 | — |
| | hot deck | 106 | 0.22 | 0.21 | — |
| | cold deck | 88 | 18 | 2.3 | — |

Measured 2026-12-12 on the shipped grids (`ADSIM_CSS_CELL_FRACTION=1`), with End-of-cycle state and the rule that a cycle whose state change rises does not pass. In the slow tier the test runs at half the cells in each layer. There the stops are within a few cycles of this table, and the large $c$ values within approximately 10 % (the largest, `Perez2019_E` hot, is 51 against 53).

The table shows these results:

- **Each start reaches the same steady state.** No deck has a second CSS.
- **The starts make two groups. Each group is approximately as far from the shipped start as the plain stop is from the [long reference](#verification-against-a-long-reference).** Stops that approach the CSS from the same side as the shipped start end near it. Stops from the other side end approximately two times the reference distance away. On `Perez2019_E`, the clean, hot and hot-deck starts are 52–53 ε from the shipped start, and the plain stop is 26 ε from the reference. The cold, cold-deck and neighbour starts are within 0.4 ε. On `Ward2024`, the feed, cold and cold-deck starts are 41 ε away, and the plain stop is 21 ε from the reference.
- **A change of the initial temperature of the deck changes only the start.** The hot-deck and cold-deck starts of each deck end on the same side of the CSS as its hot and cold warm starts. Their distances from the shipped start agree with those of the warm starts to approximately 1 ε.
- **In the KPIs, the largest difference between starts is 4.7 ε** (`Perez2019_E`), approximately 9×10⁻⁵ in purity or recovery.
- **The neighbour start helps most on the slow deck.** `Perez2019_E` from the CSS of `Perez2019_D1` stops at cycle 135 instead of 166, within 0.1 ε of the CSS of the shipped start.

## Grid sequencing

Is it faster to run a coarse grid to CSS first, and then do a warm start of the fine grid from it ([moving a state to another grid](#moving-a-state-to-another-grid))? The slow-tier test `core/test/validation/test_grid_sequencing.cpp` measures the time to the fine-grid CSS in three ways, on six of the [reference decks](#verification-against-a-long-reference). Each path uses the stop rule of the deck and no acceleration:

- **cold**: the grid of the deck (N cells in each layer) from its initial conditions.
- **2-level**: N/2 cells to CSS, then N cells from that state.
- **3-level**: N/4 → N/2 → N cells, each level from the CSS of the previous level.

The table gives the cycles at each level (cells: cycles) and the wall time of each path. The table describes the shipped decks. Thus it was measured on their shipped grids (2026-12-12, `ADSIM_CSS_CELL_FRACTION=1`), with End-of-cycle state and the rule that a cycle whose state change rises does not pass. In the slow tier, the fine level of the test is half the cells of the deck. There the warm-started fine level needs 27-54 % of the cold cycles, and each path ends within 40 ε of the cold run. The times are from one Linux run with two decks at a time. Read them to approximately 10 %. The test asserts no times. It asserts only these items:

- each level reaches CSS,
- the final state agrees with that of the cold run within the [same bound](#verification-against-a-long-reference) ($c \le 100$),
- the warm-started fine level needs fewer cycles than the cold run.

| Deck | Path | Cycles per level | Total cycles | Time [s] | Speed-up | $c$ state / KPIs vs cold |
|---|---|---|---|---|---|---|
| `Illustrative_TSA_13X` | cold | 30: 24 | 24 | 4.5 | | |
| | 2-level | 15: 23, 30: 10 | 33 | 3.8 | 1.2 | 0.32 / 0.16 |
| | 3-level | 8: 21, 15: 11, 30: 10 | 42 | 4.1 | 1.1 | 0.32 / 0.16 |
| `Perez2019_A` | cold | 80: 54 | 54 | 39.4 | | |
| | 2-level | 40: 54, 80: 8 | 62 | 23.8 | 1.7 | 3.2 / 1.8 |
| | 3-level | 20: 54, 40: 15, 80: 8 | 77 | 18.7 | 2.1 | 3.4 / 2.4 |
| `Perez2019_E` | cold | 80: 167 | 167 | 60.4 | | |
| | 2-level | 40: 166, 80: 32 | 198 | 44.2 | 1.4 | 21 / 1.6 |
| | 3-level | 20: 161, 40: 45, 80: 33 | 239 | 37.8 | 1.6 | 22 / 1.5 |
| `Nguyen2023_Exp_I` | cold | 80: 36 | 36 | 24.1 | | |
| | 2-level | 40: 36, 80: 8 | 44 | 14.6 | 1.7 | 1.0 / 0.30 |
| | 3-level | 20: 37, 40: 11, 80: 8 | 56 | 12.7 | 1.9 | 1.1 / 0.33 |
| `Vysyaraju2024_PSA_exp1` (no KPI configured) | cold | 80: 73 | 73 | 40.8 | | |
| | 2-level | 40: 71, 80: 37 | 108 | 38.3 | 1.1 | 11 / — |
| | 3-level | 20: 72, 40: 37, 80: 35 | 144 | 40.5 | 1.0 | 13 / — |
| `Ward2024` | cold | 100: 160 | 160 | 122.7 | | |
| | 2-level | 50: 161, 100: 42 | 203 | 87.1 | 1.4 | 32 / 0.83 |
| | 3-level | 25: 160, 50: 48, 100: 44 | 252 | 83.0 | 1.5 | 37 / 0.95 |

The table shows these results:

- **The cost of a cycle is approximately proportional to the cells.** Half the grid makes a cycle 2.1-2.7 times cheaper (`Perez2019_A`: 0.73, 0.33 and 0.15 s for each cycle on 80, 40 and 20 cells).
- **A coarse grid needs as many cycles to CSS as the fine grid.** The cycle sets the approach to CSS, not the grid.
- **The warm-started fine level needs 15-51 % of the cold cycles**: 15-20 % on `Perez2019_A` and `E`, 22-28 % on `Nguyen2023_Exp_I` and `Ward2024`, 42 % on `Illustrative_TSA_13X` and approximately half on `Vysyaraju2024_PSA_exp1`. On the TSA deck the fine level cannot go much below its 10 cycles. Three consecutive passing cycles and the settling of the remapped fronts use most of them. The PSA deck still needs 35-37 cycles on the fine grid from the coarse CSS. It is the one deck where the warm start saves no time.
- **Thus sequencing saves 27-53 % of the time where the fine level needs less than approximately a third of the cold cycles.** It saves nothing where the fine level needs half. A third level helps a little more (it makes the first CSS cheaper again), at most another 0.4 in speed-up. It was slower than two levels only on the TSA deck, by 0.3 s, inside the timing noise.
- **Each path reaches the same CSS.** The largest distance from the cold run is 37 ε in the state (`Ward2024`). This is near the 41 ε of the [cold and feed starts](#independence-from-the-starting-state) of that deck, which approach from the same side. In the KPIs the largest distance is 2.4 ε.

Recommendations:

- **For one run on one grid**, sequencing pays on decks that need more than approximately 40 cycles to CSS. Expect 1.4-2.1× on the slower VSA decks. On a deck that converges in a few tens of cycles, it saves nothing that is worth the extra step. It never changes the answer by more than the spread of the stop rule.
- **Use two or three levels, each with half the cells of the next level**, and keep the stop rule of each level. Below approximately 20 cells, these decks gain little more, because the coarsest level costs little already.
- **A grid-refinement study must always start each level from the CSS of the previous level** (`RemapCycleState`). The study needs the CSS of each level, so the coarse levels cost nothing extra, and each finer level needs only 15-51 % of its cold cycles. The last level of a study is the most expensive. Thus this saves most of the time of the study on the decks that need many cycles. Decrease `css.state_tolerance` as the study does. The agreement above scales with it.
- Sequencing is a two-line loop over `RunOptions::initial_state`. In Python, set the fine cell counts and then call `sim.run(initial_state=coarse.final_state())`. Thus there is no separate grid-sequence option.

## Cycle-map Jacobian by forward sensitivities (prototype)

A Newton–Krylov solver for the cyclic steady state solves $G(x) - x = 0$. Here $x$ is the differential state at the start of a cycle, and $G(x)$ is the state one cycle later. Each Krylov vector needs a product $\Phi_x v$ of the cycle-map Jacobian with a direction $v$. One method to get it is to integrate the cycle one time with IDAS forward sensitivities whose initial values are the directions. The step sequence and the matrix factorisations are then those of the base run, and each direction adds only the sensitivity corrector solves. Glover, Papathanasiou & Pini (2026) imply approximately 0.1 cycle of extra work for each direction.

The engine has a prototype of this method: `CycleJacobianVector` in `adsim/solver/cycle_sensitivity.h` (internal, C++ only). The reference is a centred finite difference $(G(x + hv) - G(x - hv))/2h$ of the plain cycle at reltol 10⁻¹⁰. The error of the difference itself comes from the steps $h$ and $2h$. The measurements are in `core/test/integration/test_cycle_sensitivity.cpp` (`CycleSensitivity.MeasureCostAndAccuracy`, slow tier).

**How it works.** The prototype runs the steps of the cycle as the solver does, without logging, retries or the CSS check. It starts the sensitivities again at each step switch, together with the integrator:

1. It reads the sensitivities at the end-of-step point, before `IDAReInit` removes the history of IDA.
2. It calls `IDASensReInit`.
3. The `IDACalcIC` call that makes the state consistent with the boundary conditions of the new step also makes the algebraic sensitivities consistent.

The sensitivity error control is off. Thus the step sequence is that of the base run when the sensitivity corrector converges. For this method the engine links IDAS, not IDA. IDAS has the same entry points, and the end state and integrator counters of six example decks are bit-identical. Three settings are different from the IDAS defaults:

- **The sensitivity residual $F_y s + F_{y'} s'$** is a difference quotient of the engine residual, with an increment scaled to the state. The increment is $\epsilon^{1/3}$ relative to $|y|$ + abstol for the centred quotient, and $\epsilon^{1/2}$ for the forward quotient. The internal quotient of IDAS perturbs by approximately reltol·$|y|$, and its rounding error is of order one in the weighted norm of IDA.
- **The quotient uses its own scratch vectors.** With the simultaneous corrector, `IDACalcIC` of IDAS gives its trial state as $y$, and the same vector again as scratch, to the sensitivity residual function. Thus a residual function that writes its scratch overwrites $y$. This is a SUNDIALS issue (`idas_ic.c`, `IDAfnorm`).
- **The sensitivity tolerances** are the tolerances of the state times the size of the direction. With only the absolute tolerances of the state, a component whose sensitivity starts at zero (the pressures, abstol 10⁻⁶ Pa) gets a weight that no corrector can meet.

**Where it works.** The test deck is the single-step Casas 2012 breakthrough deck, started after one warm-up cycle so that the measured cycle starts from a bed with flow. A smooth temperature bump gives a $\Phi_x v$ that agrees with the finite difference to the error of the difference. On 10 cells the agreement is 7.5×10⁻⁴, against an error estimate of 7.1×10⁻⁴ (the fast-tier test). On the grid of the deck (160 cells, 1440 unknowns) it is 2–3×10⁻³, against 2–4×10⁻³, but only at reltol 10⁻¹⁰. At the reltol of the deck (10⁻⁶) the sensitivity corrector fails immediately after the cycle start for most directions.

**Cost.** Also where it converges, the cost is far from 0.1 cycle for each direction. The test deck is Casas 2012 at its own grid (plain cycle 0.08 s, 1567 residual calls, 66 steps). At the tolerance of the deck, only the 16-direction runs with the centred quotient completed:

| Corrector | Directions | Wall time / plain cycle | Extra wall per direction [cycles] | Extra residual calls per direction [cycles] | Steps | Sensitivity convergence failures |
|---|---|---|---|---|---|---|
| staggered | 16 | 52 | 3.2 | 2.4 | 247 | 186 |
| simultaneous | 16 | 43 | 2.6 | 1.9 | 250 | (not counted separately) |

With 1 and 4 directions, and with the forward quotient, the runs failed in the first step. Each sensitivity convergence failure makes IDA decrease the step. Thus the sensitivities do not follow the step sequence of the base run (247 steps against 66), and the method loses the saving that it needs.

**Why it fails.** The residual is not differentiable everywhere:

- The upwind direction switches with the sign of the velocity.
- The flux limiters (WENO, van Leer) and the clamps have corners.
- At a step switch (a valve opening, a flow reversal) the velocities go through zero.

Where a direction crosses such a corner, $F_y s$ from a difference quotient is not linear in $s$. The Newton iteration for the sensitivities then cycles and does not converge. On Perez 2019 A, the first step decreased the error by 10⁴. Then the iterates of the consistent-IC solve repeated with period 3, at a weighted norm of approximately 1. This occurred at each tolerance that was tried. The matrix itself is correct. At each point that was checked, it agrees with a centred difference of the residual to 10⁻¹⁴ (upwind scheme). The sensitivity IC system is well conditioned (condition number 9 after scaling). From the dense solution of that system, IDAS still fails. With WENO, the finite difference of the cycle is also noisy: $h$ and $2h$ disagree by 1.5×10⁻² for a random direction on Perez 2019 A, against 2.5×10⁻⁵ with upwind. On Perez 2019 A (four steps), no sensitivity run completed a cycle, with each corrector, quotient and tolerance that was tried. A temperature bump fails at the Evacuation switch. A random direction fails at the first consistent-IC solve of the cycle. From the bed of the deck at rest, the velocities are exactly on the upwind switch at the start of the first step. For this reason the prototype has warm-up cycles.

**What it means for a Newton–Krylov CSS solver.** IDAS forward sensitivities with a difference-quotient residual do not give $\Phi_x v$ on the PSA decks, because they fail across the step switches. Where they run, they cost several cycles for each direction. This is more than a finite difference of the cycle (one cycle for each direction, two if centred). The options are:

1. A **finite-difference $J v$**, $(G(x + hv) - G(x))/h$, one plain cycle for each Krylov vector. It needs no change to the integrator and works across switches. It needs a step $h$ well above the noise of the integrator ($G$ at reltol 10⁻⁸ or tighter). The `newton_krylov` method uses this option ([Newton–Krylov](#newtonkrylov)).
2. A sensitivity residual that is **linear in $s$ by construction**: the product of an assembled $F_y$ and $F_{y'}$ (coloured, as the solver Jacobian already is) with $s$. The [Newton](#newton-with-the-whole-cycle-jacobian) method uses this option. It pays because it gives all directions in one cycle.
3. **Smooth corners** (a smooth upwind switch and limiter), so that sensitivities exist. This changes the results of the model.

The prototype stays internal. It covers a single bed without connections or buffer tanks.

## Newton with the whole cycle Jacobian

With `settings.acceleration_method = newton`, the solver computes the full Jacobian $J = \partial G/\partial x$ of the cycle map along one cycle, and solves $G(x) - x = 0$ with it. `CycleJacobian` in `adsim/solver/cycle_jacobian.h` (internal) computes $J$. It works across the step switches of a PSA cycle. *New in 0.29.*

**How it works.** The cycle runs as usual, on the steps that IDA selects. At the accepted points $t_n$ the method linearises the residual $F(t, y, y')$. The coloured difference quotient of the solver gives $F_y$ and $F_{y'}$. The sensitivity matrix $S = \partial y/\partial x$ then takes one implicit step of the variational equation, with the variable-step BDF weights $a_i$ on these points:

$$
(F_y + a_0 F_{y'})\,S_n = -F_{y'} \sum_{i \ge 1} a_i\,S_{n-i} - F_u\,U_n
$$

- **There is no corrector iteration.** The equation is linear in $S$, so the corners of the residual cannot stop it. They stopped the IDAS sensitivities (see above).
- **All columns share one band factorisation.** Each additional column costs only a substitution.
- **A step switch needs no special solve.** The differential unknowns are continuous there. The BDF starts again at order 1, and that formula reads only the differential entries of $S$.
- **$S$ has no error control.** It takes one step for each four accepted steps (`stride`), at order 3 or less (`max_order`). On Haghpanah 2013 Sec. 6.1 (210 unknowns), this agrees with a centred difference of the cycle to approximately 10⁻³ for a smooth direction. One Jacobian then costs approximately four to six plain cycles. With a sensitivity step at each accepted step, it costs 10-18, and the agreement is of the same order.

**Connected streams and buffer tanks.** A step can read the log of a different step: a connected stream replays the log of its partner, and a buffer tank delivers the averages of the log of its source. These values $u(t)$ go into the residual, and $U = \partial u/\partial x$ is their derivative. The last term of the equation contains them. There are two cases:

- **The source step is earlier in the same cycle.** $U$ follows from $S$ at the bed end of the source step.
- **The source step is later in the cycle.** The log is then that of the previous cycle. It is a part of the state that the cycle map moves, and the bed state alone does not define the next cycle. Thus the values of this log are unknowns too. The unknowns are the least-squares fit of each signal with up to 16 straight lines, one unknown for each node. Only the signals that the residual reads are unknowns. One additional cycle finds them. A jump moves the log together with the bed.

The log keeps its shape around the fit. Thus the fixed point is that of the full log, and only the derivative is coarse. The start pressure of a ramp, which is the bed-end pressure at the start of the step, goes into $U$ in the same way.

**The Newton method.** It is that of [Newton–Krylov](#newtonkrylov), but it factorises $I - J$ and does not use GMRES (`SolveFixedPointNewtonDirect`). The scales, the projection and the final check are the same. These items are different:

- The first solve does not wait for a small cycle-to-cycle change. It starts after the fourth cycle.
- One $J$ serves subsequent steps, with Broyden updates, while each step decreases $\lVert F\rVert$ to 0.3 times its value or less.
- A step can increase $\lVert F\rVert$ up to three times. Far from the CSS, a step that moves a front along the bed often does this. The solve returns the best iterate.
- Near the CSS, two steps in a row that do not halve $\lVert F\rVert$ with a new $J$ show the noise of the cycle itself. The solve then stops.

An error in $J$ changes only the number of Newton steps. The residual $G(x) - x$ comes from plain cycles of the solver, and the run stops on the usual [state test](#state-test). Thus the accuracy of the result is that of the other methods.

**Results without connected streams.** Time to CSS from cold with the settings of each deck (one core, idle machine; Newton is the median of three runs). *Cycles* are the logged cycles plus the extra cycles. The second number counts a cycle that gives $J$ as one cycle. These times, and the survey below, are from the version before the support of connected streams. The present version takes the same number of cycles on these four decks, to within one.

| Deck | Anderson: cycles | Anderson: time [s] | Newton: cycles | Newton: time [s] | Ratio |
|---|---|---|---|---|---|
| Haghpanah 2013 Sec. 6.1 | 382 | 73.0 | 8 + 20 | 6.9 | 10.6 |
| Haghpanah 2013 PL002 | 143 | 34.6 | 8 + 12 | 6.3 | 5.5 |
| Haghpanah 2013 PL010 | 134 | 32.2 | 8 + 12 | 8.0 | 4.0 |
| Ward & Pini 2022 13X PL003 | 106 | 8.9 | 8 + 18 | 2.8 | 3.2 |

- **The KPIs agree.** There are 27 example decks without connected streams that have a CSS method. On the 25 of them that report CO₂ KPIs, the two methods give the same purity and recovery to 0.0002 (absolute). The largest difference is on Haghpanah 2013 Sec. 6.1. There the Newton result is the more accurate one. 300 more plain cycles move its recovery by less than 10⁻⁶, and that of Anderson by 1.4×10⁻⁴, to within 4×10⁻⁶ of the Newton value.
- **The gain comes from slow decks.** In a survey of these 27 decks (one run each, two at a time), Newton was 2-10 times faster on most decks that need more than approximately 90 Anderson cycles (Ward 2024: 1.2 times). Where Anderson stops after 13-70 cycles, the ratio was 0.6 to 1.9. Two decks stop after five cycles, before a solve can start.

**Results with connected streams.** One run each, two at a time. Repeated runs differed by up to 30 %.

| Deck | Anderson: cycles | Anderson: time [s] | Newton: cycles | Newton: time [s] | Ratio |
|---|---|---|---|---|---|
| Perez 2019 F | 692 | 283 | 20 + 60 | 149 | 1.9 |
| Perez 2019 E | 334 | 183 | 14 + 69 | 185 | 1.0 |
| Perez 2019 D1 | 150 | 93 | 8 + 38 | 99 | 0.9 |
| Nguyen 2023 X | 67 | 28 | 8 + 18 | 23 | 1.2 |
| Nguyen 2023 IX | 56 | 23 | 8 + 15 | 22 | 1.1 |
| Perez 2019 base case (LPP) | 34 | 26 | 8 + 7 | 18 | 1.4 |

- **The gain is small.** Newton needs few cycles, but each $J$ costs approximately six plain cycles here, and a solve takes 2-13 of them. On faster decks (Nguyen 2023 VI-VIII, Nguyen 2024 A0 and B0: 17-41 Anderson cycles), the ratio was 0.5 to 1.4.
- **The three slow Perez decks start badly.** From the bed after four cycles, the first Newton steps move the fronts too far and some cycles fail. On E and F the first solve does not converge, and a subsequent one does.
- **The KPIs agree** with those of Anderson to 0.0002 (absolute) on all 11 connected example decks that have a CSS method and CO₂ KPIs.

**Accuracy of $J$ with connected streams.** Against a centred difference of the cycle, on 10 cells, the error for a uniform change of the bed is approximately 10⁻³ on four decks. For a change of a replayed log it is 10⁻³ to 4×10⁻² on three of them. On Perez 2019 D1 the log has too little effect on the bed to measure it.

**Limits.** A deck with a step that ends on a pressure uses the finite differences of `newton_krylov`. One $J$ costs 3.6, 6.3 and 14.5 plain cycles on 30, 60 and 120 cells (Haghpanah 2013 Sec. 6.1), so the gain decreases on fine grids. No example deck has a buffer tank. The tests cover the tank on one modified deck with 10 cells: the derivative and a run to CSS.
## Practical guidance

- Set a large **Number of Cycles** (an upper limit) and let a CSS method stop the run when it converges.
- Use **End-of-cycle state** (the default). The deprecated methods stop on part of the state only. The gas profiles and the total balance can settle long before the adsorbed inventory of one component does. In `Perez2019_E` the total balance closes within 0.5 % after 91 cycles, and the CO₂ balance only after 449. The CO₂ purity increases from 80 % to 87 % between these cycles.
- For a study that compares small differences between runs (a [sensitivity study](sensitivity.md), an optimisation), decrease `css.state_tolerance`. The error at the stop scales approximately with it. Keep it above the noise floor (see [What the defaults deliver](#what-the-defaults-deliver)).
- `sim.css_history()` reports these items for each logged cycle. The solver log at level *medium* prints the same items after each cycle.
    - `error`, `tolerance`: the measure of the method and its tolerance (the state change for End-of-cycle state).
    - `state_change`, `state_tolerance`: the state change and its tolerance. The tolerance is 0 for the methods that do not stop on the state change.
    - `balance_error`: the per-component cycle balance, for each method.
    - `passing_cycles` of `required_cycles`: the consecutive cycles that passed.
- If a run reaches the cycle limit and does not converge, increase the limit or the tolerance. Also make sure that the cycle *can* close (for example, that the feed, product and purge flows are balanced).
- Keep sufficient cycles in the log to plot the approach to CSS, and to make sure that the last cycles overlay. The setting is **Maximum Number of Cycles to Log** (`settings.max_cycles_to_keep`, see [solver settings](solver-settings.md)).
