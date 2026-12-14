# Cyclic Steady State

A PSA/TSA process does not reach a steady state in the usual sense — instead it settles into a **cyclic steady state (CSS)**, where every cycle is identical to the one before. Performance metrics such as purity and recovery are only meaningful once CSS is reached, because the first cycles still carry the memory of the (arbitrary) [initial condition](cycles.md#initial-conditions).

Skarstrom can detect CSS automatically and stop the run early, so you do not have to guess how many cycles are needed. Configure it with the deck's **CSS convergence method** (parameter `css.method`, an integer) and the settings below (`css.min_cycles`, the tolerances). The [**Number of Cycles**](cycles.md#number-of-cycles) still acts as an upper limit; CSS detection simply stops the run sooner once the criterion is met, and the solver status becomes **Cyclic Steady State**.

## Convergence methods

!!! note "New in 0.21"
    The method **End-of-cycle state** (`css.method` `end_of_cycle_state`, number 4) and the CSS record field `balance_error`. End-of-cycle state is the default for new decks. **Molar Profile** and the two **Mass Balance** methods are deprecated, and the mass-balance methods are balance-only. Decks that paired a mass-balance method with the state test load as End-of-cycle state and stop on the same cycle (see [Decks saved before End-of-cycle state](#decks-saved-before-end-of-cycle-state)).

| `css.method` | Number | Stops when | Status |
|---|---|---|---|
| `none` | 0 | never (the run does every cycle) | |
| `end_of_cycle_state` | 4 | the end-of-cycle bed state has stopped changing | default |
| `molar_profile` | 1 | the total gas concentration at the end of step 1 has stopped changing | deprecated |
| `mass_balance_total` | 2 | the total cycle mole balance closes | deprecated |
| `mass_balance_component` | 3 | each component's cycle mole balance closes | deprecated |

The numbers are those stored in a deck. A run whose deck uses a deprecated method logs one warning at its start, which says why and points to End-of-cycle state. Whatever the method, every CSS check also records the state change and the per-component balance of the cycle as diagnostics (`state_change` and `balance_error` in `sim.css_history()`).

### None

No CSS test — the solver runs the full **Number of Cycles**. Use this when you want a fixed number of cycles regardless.

### End-of-cycle state

The default. The run stops when the **end-of-cycle bed state** has stopped changing: its relative change since the previous cycle (the [state test](#state-test) below) is at most `css.state_tolerance` on `css.consecutive_cycles` cycles in a row, after at least `css.min_cycles` cycles, and the change is not rising inside that window. It does not use the cycle mole balance. The balance is still recorded for each cycle as a diagnostic, and the [run-health check](run-health.md) `MASS_BALANCE_STUCK` warns when it stays open as the run settles.

#### State test

At the end of the last step of each cycle the solver compares the slow fields with the previous cycle's:

$$
\Delta_{\text{state}} = \max_f \frac{\operatorname{RMS}\left(x_f^{\,c} - x_f^{\,c-1}\right)}{s_f} \thickspace \le\thickspace \varepsilon_{\text{state}}
$$

over the adsorbed loading of each component (scaled by the RMS total loading $s_f$, so that a trace component's round-off cannot dominate; $s_f$ is at least the solver's absolute tolerance on loadings, 10⁻⁸ mol/kg, so the round-off loadings of an inert packing do not dominate either), the gas mole fractions ($s_f = 1$) and the fluid, solid and wall temperatures (scaled by their RMS). The loadings hold almost all of a component's inventory, so this measures the drift that the balance can hide.

On a **liquid deck** each component with a [trace-solute tolerance](equation-of-state.md) is measured against its own scale instead: its mole fraction against $x_{\text{ref},i}$, its largest inlet or initial mole fraction, and its loadings against $q^*(x_{\text{ref},i})$, the loading in equilibrium with it (the largest over the solids). Thus a 1 ng/L solute ($x \approx 4\times10^{-17}$) must settle to $\varepsilon_{\text{state}}$ of its own size, as a 1 mg/L one does, and the two stop at about the same cycle. With the gas scales it would pass at once, because its change is far below 1 and below the total loading. The Newton–Krylov acceleration weights its unknowns by the same scales. A component that the deck does not scale (`settings.trace_tolerance_factor` 0 and no `fluid.component_abstol`) and every gas deck keep the scales above. You set the **State change tolerance** $\varepsilon_{\text{state}}$ (`css.state_tolerance`, default 2×10⁻⁵). It must be positive: End-of-cycle state never stops with a tolerance of 0. The state test does not depend on the balance closing exactly, so a constant offset in the balance does not delay it.

#### Why not the balance

On its own, a closing balance is not a safe sign of CSS. The balance error of a cycle is $\lvert\Delta N\rvert / n_{\text{in}}$, where $\Delta N$ is the inventory the bed gained over the cycle. $\Delta N$ changes sign when slow parts of the state pull the inventory in opposite directions, so the balance swings through zero and a cycle near a crossing passes a 0.5 % band by accident. The state change is a norm: it does not cross zero.

Measured with the 0.9.1 wheel on the Yancy-Caballero et al. (2020) C1 cycle (five steps, CO₂/N₂ on 13X, adiabatic, WENO) and on `Perez2019_A`. Each run did 120 to 150 cycles with the stop off and recorded the CSS test values, the purity and the recovery of every cycle. Every rule used the defaults (3 consecutive cycles, at least 5 cycles). The table gives the stopping cycle (0-based) and the distance of the CO₂ purity / recovery from the last cycle, in percentage points:

| Rule | Yancy C1, 10 cells | Yancy C1, 100 cells | `Perez2019_A`, 80 cells | `Perez2019_A`, 100 cells |
|---|---|---|---|---|
| Balance only (0.5 %) | 7: +0.63 / **+1.53** | 8: +0.39 / **+1.50** | 23: +0.003 / +0.110 | 23: +0.003 / +0.110 |
| Balance and state (the default before 0.21) | 53: 0.000 / 0.000 | 46: 0.000 / 0.000 | 47: 0.000 / +0.003 | 47: 0.000 / +0.003 |
| Molar Profile (abs = rel = 10⁻⁴) | 38: −0.001 / −0.001 | 32: +0.002 / +0.009 | 27: +0.001 / +0.059 | 27: +0.001 / +0.060 |

- **The balance alone stops far too early.** On Yancy C1 the bed warms over the first 7 cycles and its CO₂ loading falls (mean 1.97 → 1.83 mol/kg at 100 cells). Then a warm zone leaves the bed (peak temperature 328 K at cycle 16) and the loading rises again. The balance error dips to 8×10⁻⁴ at the sign change (cycle 8), passes, and then climbs back to 1.4×10⁻². It does this at 10 and at 100 cells.
- **The balance has a floor, so it cannot be tightened instead.** It levels off at about 10⁻⁵ (Yancy) and 4×10⁻⁶ (Perez), from the reconstruction of the boundary fluxes and their trapezoid integration. The state change keeps falling to about 10⁻⁷. At 100 cells the Yancy balance error also dips to 5×10⁻⁷ at cycle 44, where the real accumulation (still positive) cancels that offset, so the offset can also let the balance pass by accident.
- **With the balance and the state together, the state test always decided.** At the stop the balance was far inside its band: 1.6×10⁻⁵ (Yancy, 10 cells) and 1.1×10⁻⁴ (Perez), against 5×10⁻³. The balance would bind only if a periodic state still had a balance error above 0.5 %. That is a leak or a model error, not slow convergence, and run health reports it (`MASS_BALANCE_STUCK`). That is why End-of-cycle state is the state test alone.
- **Molar Profile is not a substitute.** It compares the total gas concentration in each cell (about $P/RT$) at the end of step 1. It does not see the loadings, the gas composition or the solid and wall temperatures. It does well on Yancy, where the drift is mostly thermal, but on Perez it stops with 20 times the recovery error of the state test (0.06 against 0.003 points).

### Molar Profile (deprecated)

!!! warning "Deprecated in 0.21"
    Use [End-of-cycle state](#end-of-cycle-state). Molar Profile is kept unchanged, so old decks run as they did and to show how a weaker test does ([Why not the balance](#why-not-the-balance)). A run with it logs a warning.

Compares the **total molar-concentration profile** over all cells at the end of the **first step** of the current cycle with the same profile one cycle earlier. Convergence is declared when

$$
\lVert \mathbf{c}_{\text{curr}} - \mathbf{c}_{\text{prev}} \rVert \thickspace \le\thickspace \varepsilon_{abs} + \varepsilon_{rel}\thinspace \lVert \mathbf{c}_{\text{curr}} \rVert
$$

where the norm is taken over all cells. You set the **Molar profile absolute tolerance** $\varepsilon_{abs}$ (default 1×10⁻⁴) and the **Molar profile relative tolerance** $\varepsilon_{rel}$ (default 1×10⁻⁴). The total concentration is about $P/RT$, so the test does not see the loadings, the gas composition or the solid and wall temperatures.

### Mass Balance (Total) (deprecated)

!!! warning "Deprecated in 0.21"
    Use [End-of-cycle state](#end-of-cycle-state). The mass-balance methods are kept to show that the balance alone stops too early ([Why not the balance](#why-not-the-balance)). A run with one of them logs a warning.

!!! note "Changed in 0.21"
    The mass-balance methods are balance-only: they no longer also require the state test, and `css.state_tolerance` does not affect when they stop. A deck saved before 0.21 that paired them with the state test loads as End-of-cycle state.

Checks that, over a whole cycle, the moles entering the bed equal the moles leaving:

$$
\frac{\lvert n_{\text{in}} - n_{\text{out}} \rvert}{n_{\text{in}}} \thickspace \le\thickspace \varepsilon_{mb}
$$

summed over all steps and all faces. You set the **Mass balance tolerance** $\varepsilon_{mb}$ (default 0.005, i.e. 0.5%).

### Mass Balance (Per-Component) (deprecated)

!!! warning "Deprecated in 0.21"
    Use [End-of-cycle state](#end-of-cycle-state). See Mass Balance (Total) above.

The same as above but with the balance evaluated **per component**, using the worst-offending component:

$$
\max_i \frac{\lvert n_{\text{in},i} + G_i - n_{\text{out},i} \rvert}{n_{\text{in},i} + \max(G_i, 0)} \thickspace \le\thickspace \varepsilon_{mb}
$$

$G_i$ is the net amount of component $i$ that the reactions make in the bed over the cycle (0 without reactions; negative for a reactant). The scale is what the cycle supplied of the component: its inflow plus what the reactions made. A reaction product that enters only as a trace (for example a 1 ppm seed in the feed) is thus measured against its production, not against the trace. This per-component balance is also the `balance_error` that every method records.

!!! note "Changed in 0.19"
    The scale includes the moles that the reactions make. Before, it was the inflow alone: the quadrature error of a product's generation, divided by a trace inflow, kept the test from passing.

Components that are neither fed nor made are skipped.

A component counts as never fed when its inflow (plus what the reactions make of it) over the cycle is below 10⁻¹² times the moles of all components fed in the cycle (or below 10⁻³⁰ mol). The threshold is relative because the round-off of a flow scales with the cycle: a lab column and a plant have different round-off, while a fed component, even a trace at parts per million, is many orders above it. It matters mainly under the IAST [mixing rule](isotherms.md#mixture-loadings-the-mixing-rule-and-iast): a component that is in the deck but has mole fraction 0 everywhere takes round-off loadings, so its flows are round-off but not exactly zero, and their relative error is of order 1. Without the threshold that error fails the test at random and the run reaches CSS only by chance. The solver logs each skipped component once per run, at the Low level: *component Water: negligible throughput, mass balance not tested*. The Mass Balance (Total) test and the state test are not affected.

On a **liquid deck**, a component with a trace reference mole fraction $x_{\text{ref},i}$ (its largest inlet or initial mole fraction, see the state test above) is skipped only below $10^{-6}\,x_{\text{ref},i}$ times the moles of all components fed in the cycle, if that is smaller. This is the round-off floor of the [run-health cycle balance](run-health.md), so the two checks agree. A 1 ng/L solute ($x \approx 4\times10^{-17}$) supplies far less than $10^{-12}$ of the feed, but it is solved to its own scale: its balance is tested, and CSS comes only once it closes too. Gas decks, and liquid decks with trace scaling off (`settings.trace_tolerance_factor` 0 and no `fluid.component_abstol`), keep the rule above.

!!! note "Changed in 0.19"
    Before, the CSS balance skipped a trace solute of a liquid deck, so the solvent's balance alone decided.

Both balance tests integrate the flux through the two bed faces (the species balance's own face flux) with the trapezoid rule over every logged point (each accepted solver step and each fill-in point). The integral is accumulated as the log is written, so it does not depend on which rows the log keeps. They do not use the KPI integrals. The reported KPIs and their `mass_balance_error` use the quadratures the solver integrates alongside the solution, with the trapezoid as fallback ([Performance Metrics](performance-metrics.md#how-the-kpis-are-integrated-and-the-mole-balance)). The quadratures restart from zero at every step of every cycle.


### Steps that end on a pressure

!!! note "New in 0.20"
    The step durations are part of the CSS test on a deck with a step that ends on a pressure.

A step that [ends on a pressure](cycles.md#ending-a-step-on-a-pressure) has a length that is a result of the bed state, so the cycle is at CSS only when the step lengths have settled too. On such a deck the state change also includes the largest relative change of a step's duration since the previous cycle,

$$
\Delta_{\text{state}} \leftarrow \max\left(\Delta_{\text{state}},\; \max_k \frac{\lvert d_k^{\,c} - d_k^{\,c-1}\rvert}{d_k^{\,c-1}}\right),
$$

with $d_k$ the duration of step $k$ (a step without an end condition keeps its length and adds 0). End-of-cycle state tests it against $\varepsilon_{\text{state}}$ with the rest of the state change. **Molar Profile** tests it against $\varepsilon_{\text{state}}$ too, or against its relative tolerance when $\varepsilon_{\text{state}}$ is 0. The mass-balance methods do not test it. The CSS record of each cycle (`CSSResult::duration_change` in C++) holds the value; it is NaN on a deck without an end condition, whose test is unchanged.

The acceleration methods work on the bed state, from which the step lengths follow. Aitken, Anderson and Newton–Krylov reach the same CSS on such a deck as the plain run (the crossing time is a non-smooth function of the state where a step switches between its end pressure and its maximum time; near the CSS it is smooth).

### Consecutive cycles

Whatever the method, its test must pass on **Consecutive cycles** cycles in a row (`css.consecutive_cycles`, default 3) before CSS is declared, so that one quiet cycle cannot stop the run. The solver keeps at least as many cycles in its log as the check reads (one more than this number), even when **Maximum Number of Cycles to Log** is smaller.

With End-of-cycle state, a cycle of that window whose state change **rose** on the cycle before it does not count as passing, even when the change is within $\varepsilon_{\text{state}}$. The state is then moving away again, not settling. A rise counts when the change is more than 1.5 times the previous one and above the noise floor $\max(10^{-6}, \varepsilon_{\text{state}}/4)$; below that floor the changes are integrator noise and wander up and down. The oldest cycle of the window is not compared with the cycle before the window, so the check reads no more cycles than before.

This matters when the bed starts near a quasi-stationary state. On the isothermal 13X Kr/Xe cycle of Luberti & Wright (2026), Run 26 (`core/test/papers/luberti_2026/`), the bed starts with pure Kr. The state change falls to 6.6×10⁻⁶ on cycle 5 and rises to 1.28×10⁻⁵ on cycle 6, as the Xe front moves in; all three changes are inside the tolerance. Without the rising check the run stopped at cycle 6 with 57.0 % Kr recovery. The recovery then falls to its CSS value, 50.8 %. With the check the run continues until the changes decay again. A run whose state change decreases through the window stops where it did before.

### Minimum cycles

Whatever the method, no convergence is declared before **Minimum cycles** cycles (default 5) have run. Raise it if an early cycle can satisfy the test by accident; lower it to let a converged run stop sooner.

### What the defaults deliver

Stopping cycle (0-based) and the largest distance of the tracked purity and recovery from their converged values: the last cycle of a run with the CSS check off, at least twice as long as the default stop (150 to 2100 cycles), whose KPIs move by less than 10⁻⁶ over its last quarter. *Default rule* is End-of-cycle state with the deck's own settings; *old rule* is the single-cycle balance test used before the state test existed (Mass Balance (Per-Component) with one consecutive cycle). Measured 2026-12-12 on the shipped decks and grids, with the rule that a cycle whose state change rises does not pass. The Perez2019 decks start from the experiments' N₂-saturated bed. The Perez2019 measurements elsewhere on this page, and the slow-tier tests behind them, use the earlier feed-loaded decks (the feed gas with the loadings in equilibrium with it), kept as `core/test/fixtures/legacy/Perez2019_*_feed_loaded.json`. The stopping cycles of each paper deck are given in its validation README.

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

The old rule stops 10 to 180 cycles too early on every deck and leaves 10 to 1000 times the error of the default rule. An earlier measurement (engine 0.4, upwind advection on 30 cells) also had the five-step 13X cycle of Yancy-Caballero 2020 rebuilt in Skarstrom (cases C1 and C2, 10 cells): the old rule stopped at cycle 4, 1.3×10⁻² and 4.1×10⁻³ from the converged KPIs, the default rule at cycles 59 and 100, 1.3×10⁻⁶ and 1.4×10⁻⁵ from them. That cycle is not a bundled deck, so it was not measured again. `Nguyen2023_Exp_X` approaches its CSS slowest of all: the default rule stops it at cycle 912 (see [Accelerating the approach to CSS](#accelerating-the-approach-to-css)).

The error left at the stop grows with how slowly the deck approaches CSS: if each cycle closes a fraction $1-\rho$ of the remaining gap, what is left when the per-cycle change reaches the tolerance is proportional to $1/(1-\rho)$. `Perez2019_F` closes only about 1.5 % of its gap per cycle, which is why it ends furthest away; lower `css.state_tolerance` for such a deck. Keep it well above the noise of the state change itself, which is set by the integrator tolerance: about 10⁻⁶ at the default `settings.reltol` of 10⁻⁶ and up to 1.3×10⁻⁵ at 10⁻⁴ (both measured on the Yancy cycle). A tolerance below that floor stops the run only by chance. The verification suite checks this relation on a cycle with $\rho = 0.966$: the error left at the default stop matched the geometric prediction to within 2 % ([Numerics](numerics.md#convergence-of-the-results)).

### Estimated distance to CSS

The stopping rule bounds the size of the last cycle-to-cycle change, not the distance still to go. With a geometric approach at rate $\rho$, a run whose last change is $\Delta$ is still about

$$
d \approx \Delta\,\frac{\rho}{1-\rho}
$$

from the cyclic steady state, so a deck with $\rho$ near 1 stops several tolerances away. Every CSS check therefore reports an estimate of $d$, in the norm of the [state test](#state-test), and $d/\varepsilon_{\text{state}}$. It is a diagnostic only: it never changes when a run stops, and it changes no result.

The estimate uses the state changes $\Delta$ of the last few cycles:

- **Window.** The longest run of strictly decreasing, positive changes that ends at the cycle checked, at most 5 changes long. The cycle that starts from an [accelerated](#accelerating-the-approach-to-css) state, and every cycle before it, are left out: a jump is not a step of the natural cycle. Cycles no longer in the log are left out too.
- **Rate.** $\rho = (\Delta_\text{last}/\Delta_\text{first})^{1/(n-1)}$ over the $n$ changes of the window (the geometric mean of their ratios), clipped to $[0, 0.999]$.
- **Not estimated** when the window has fewer than 3 changes. The note says why: *history too short* (fewer than 3 changes logged), *too few cycles since the last acceleration jump*, or *not a monotone decay* (for example just after a jump, or once the changes have reached the integrator's noise floor, about 10⁻⁶ at the default `settings.reltol`, where they wander instead of decaying).

$d/\varepsilon_{\text{state}}$ is reported for every method while `css.state_tolerance` is positive. The distance is always in the state-change norm, whichever method stops the run.

Where it appears:

- **Solver log.** Each CSS check line ends with, for example, `est. distance to CSS 5.44e-04 (27.2 x tolerance, rate 0.967)` (`Perez2019_E` at its stop). At the stop, a run whose estimate exceeds **100 tolerances** (`CyclicSteadyState::kDistanceWarningRatio`) also logs a warning (always shown). Lower `css.state_tolerance` for such a deck if the state itself matters, keeping it above the noise floor.
- **Python.** `sim.css_history()` records have `distance_estimated`, `convergence_rate`, `distance`, `distance_ratio` (NaN when not estimated) and `distance_note`.
- **CLI.** The `css` entries of `skarstrom run --json` carry the same fields (`null` when not estimated), `css.csv` has the numbers, and the text summary prints the estimate at the stop.

On the decks of the [long-reference verification](#verification-against-a-long-reference), the estimate at the plain stop against the measured distance of that stop from the reference (both in multiples of $\varepsilon$, state). Measured 2026-12-12 on the shipped grids, with the decks of that check (the feed-loaded Perez2019 decks):

| Deck | CSS stop | Rate $\rho$ | Estimated $d/\varepsilon$ | Measured $c$ state |
|---|---|---|---|---|
| `Illustrative_TSA_13X` | 23 | 0.49 | 0.12 | 0.12 |
| `Perez2019_A` | 53 | 0.86 | 4.0 | 3.9 |
| `Perez2019_E` | 166 | 0.967 | 27 | 26 |
| `Nguyen2023_Exp_I` | 35 | 0.80 | 2.6 | 2.5 |
| `Nguyen2023_Exp_VI` | 74 | 0.90 | 7.2 | 7.2 |
| `Vysyaraju2024_PSA_exp1` | 72 | — | not estimated (not a monotone decay) | 5.8 |
| `Ward2024` | 159 | 0.959 | 21 | 21 |
| `FiveStepProductPurge` (End-of-cycle state; the deck has no CSS method) | 95 | 0.91 | 7.8 | 9.0 |

On these decks the estimate matches the measured distance to within 5 %, and to within 15 % on `FiveStepProductPurge`, though the reference also counts the pressure. The slow-tier test `CSSDistanceDecks.Perez2019EReportsTheRemainingDistance` checks the `Perez2019_E` figure.

### Decks saved before the state test

The state test and the consecutive-cycles rule were added after Skarstrom 0.3.0 (CSS settings class version 2). A deck saved before them loads with the defaults above. A run that used **Mass Balance (Total)** or **Mass Balance (Per-Component)** then loads as End-of-cycle state (below) and runs on until the bed state has settled: later than in 0.3.0, and with different (converged) purity and recovery. A **Molar Profile** run stops at least two cycles later than before, because its test must now hold on three cycles in a row. To get the old single-cycle balance test back, set `css.method` to a mass-balance method again and `css.consecutive_cycles` to 1.

### Decks saved before End-of-cycle state

Up to 0.20 (CSS settings class version 2) the two mass-balance methods stopped on the balance **and** the state test when `css.state_tolerance` was positive. On load, such a deck becomes **End-of-cycle state** with the same state tolerance, consecutive cycles and minimum cycles. The state test decided on every deck measured ([Why not the balance](#why-not-the-balance)), so the run stops on the same cycle as before; every example deck that used a mass-balance method was checked. A mass-balance deck with `css.state_tolerance` 0 was balance-only already and loads unchanged. **None** and **Molar Profile** load unchanged.

## Accelerating the approach to CSS

The approach to CSS is often a slow geometric decay. Setting **CSS acceleration method** to *Aitken (Graves-Morris)* makes the solver extrapolate the end-of-cycle state of the slow fields (loadings, solid and wall temperatures, mole fractions) from three successive cycles towards the fixed point, check the jump in a throwaway integrator, and only then apply it. Pair it with a CSS method, otherwise the run still does every cycle. It never makes a run fail: a jump that does not integrate is skipped, and so is a window of three cycles that is not a geometric decay (the log says *CSS acceleration skipped* and why). In the [Perez 2019 tutorial](perez-2019-vpsa.md) it brought CSS from cycle 82 to 29. The algorithm is described on the [Numerics](numerics.md#cyclic-steady-state-detection-and-acceleration) page.

*Anderson* moves the same slow fields along a combination of up to four earlier cycle-to-cycle steps instead of one, so it can remove several slowly decaying modes in one jump where Aitken removes one. It jumps at most every other cycle, goes through the same throwaway-integrator check, and skips a jump whose fit would remove less than half of the remaining cycle-to-cycle change. On the shipped decks, with their own CSS settings (Perez 2019 A and E: the feed-loaded decks of the [reference check](#verification-against-a-long-reference); cycle of the CSS stop, 0-based; errors of CO2 purity and recovery at the stop against a long plain run with the CSS check off, cycle 499 for Perez 2019 A, 999 for Perez 2019 E and Haghpanah 2013 Fig. 5). Measured 2026-12-12 on the shipped grids, with End-of-cycle state and the rule that a cycle whose state change rises does not pass:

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

Both methods fit their jump in the norm of the [state test](#state-test): the mole fractions absolute and the loadings scaled by the total loading. Before issue #466 each field was scaled by its own RMS. A component that is absent at the end of the cycle then holds only round-off (N₂ after the evacuation of Haghpanah 2013 Fig. 5: a mole fraction of about 10⁻¹¹), which weighed as much as the bed's real change. The jumps followed the round-off, and on that deck Aitken stopped at cycle 87 and Anderson at 249, against 86 plain (the deck before the heat-of-adsorption convention fix of 0.20, which moved its plain stop to 95). No method jumps after a cycle that passed the single-cycle test of the CSS method: the stopping rule then counts quiet cycles, and the cycle after a jump would fail its test and start the count again.

Over their last 300 cycles the long reference runs themselves wander by 4×10⁻⁸ (A) and 4×10⁻⁷ (E) in purity and 1.7×10⁻⁶ (A) and 5.9×10⁻⁶ (E) in recovery. Anderson gains most where the approach to CSS is slow (Perez 2019 E, Nguyen 2023 X); on a deck that already converges in a few dozen cycles (Perez 2019 A) it stops a few cycles before Aitken. The stopping rule bounds the change of the bed state, not each KPI, so a stop can be closer in one KPI and further in the other: Anderson's recovery error on Perez 2019 E is larger than the plain stop's, while its bed state is twice as close to the reference (13 ε against 26 ε in the [reference check](#verification-against-a-long-reference)).

### Newton–Krylov

!!! note "New in 0.9"
    The *Newton-Krylov* acceleration method (`settings.acceleration_method = "newton_krylov"`) and the `newton_*` and `floquet_multiplier` fields of `sim.css_history()`.

Aitken and Anderson extrapolate from cycles the run has already made. *Newton–Krylov* instead solves for the cyclic steady state directly. With x the bed state at the start of a cycle and G(x) the state one cycle later, the CSS is the root of

F(x) = G(x) − x = 0.

Newton's method solves (I − J) d = F(x) for a step d, with J = ∂G/∂x the cycle map's Jacobian, and moves to x + α d. J is never formed. The linear system is solved by GMRES, which only needs products J·v, and each product is a finite difference of the cycle map:

J·v ≈ (G(x + h v) − G(x)) / h,

one plain cycle per Krylov vector. The eigenvalues of I − J cluster near 1, except for the few slow Floquet modes that make the approach to CSS slow, so GMRES needs a handful of vectors per Newton step. The extra cycles run in a scratch copy of the simulation, started from the state the run holds at the end of a cycle. The run itself, its log and its KPIs only see the result: one jump, through the same projection and throwaway-integrator check as Aitken and Anderson.

**Why finite differences.** The [cycle-map Jacobian by forward sensitivities](#cycle-map-jacobian-by-forward-sensitivities-prototype) does not work across the step switches of a PSA cycle. A finite difference only ever runs plain cycles, so it does. Its increment is the crux: G carries the integrator's error, about `settings.reltol`, so h is scaled to that noise. The perturbation's RMS size, in the scaled state, is √reltol·(1 + RMS of the scaled state). That balances the difference's truncation error (of order h) against the noise divided by h, and gives J·v to about √reltol (10⁻³ at the default reltol). Newton is then inexact, and the linear solve need not be more accurate than that. GMRES stops at a residual η·‖F‖, with the forcing term η of Eisenstat and Walker (η = 0.9 (‖F_k‖/‖F_{k−1}‖)², between 10⁻³ and 0.5, starting at 0.1).

**The unknowns** are every differential field of the bed at its cells (loadings, mole fractions, total gas concentration, fluid, solid and wall temperatures), scaled as in the [state test](#state-test). The residual ‖F‖ is the state test's norm: the largest, over the fields, of the RMS scaled change. Unlike Aitken and Anderson, Newton–Krylov also moves the gas concentration and the fluid temperature. Holding them at the run's values made a solve converge in the scratch copy while the run did not: on Perez 2019 A, every following cycle moved by 2×10⁻³ again. The endpoint histories (connected streams, buffer tanks) are held during a solve and updated by the run's own cycles between solves.

**When a solve starts.** The first solve runs after the fourth cycle at the earliest, and only when the natural cycle-to-cycle change (the state test's Δ_state) has fallen to 0.05 or less. It starts from the end state of that cycle. Further from the CSS the cycle map is too nonlinear for Newton's steps to pay for their extra cycles. On Haghpanah 2013 Fig. 5 the change is still 0.26 after the fourth cycle, and a solve there spent 39 extra cycles to bring ‖F‖ from 0.15 to 0.009 without converging. The shipped Perez and Nguyen decks are below 0.05 by then, so their first solve is unchanged.

**The cycle cap.** One solve runs at most 40 extra cycles: G(x₀), the Krylov vectors and the line search together. When the cap is near, GMRES stops early and leaves one cycle for the step, and that step is taken as usual. The solve ends (outcome *cycle limit*) when fewer than two cycles are left. The run then jumps to G of the best iterate. A solve that the cap ended counts as not converged (see below).

!!! note "Changed in 0.20"
    The start rule on the natural change and the cap of 40 extra cycles per solve. Before, the first solve always ran after the fourth cycle, and a solve could run up to eight Newton steps of up to 30 Krylov vectors each. On the decks of the acceleration tests, Newton–Krylov now needs fewer cycles in total (logged plus extra) than no acceleration; see the table below.

**A solve.** Each Newton step is damped by the rule of Glover, Papathanasiou and Pini: when some entries would go negative, α is the smallest x_i/(2(x_i − x_i,new)) over them (half the way to zero), otherwise 1. An entry already within the solve's tolerance of zero (in the scaled state) does not limit the step: it is clipped to zero, which moves the state by less than the tolerance. A component that is absent at the end of the cycle holds only round-off there (N₂ after the evacuation of a CO₂ VSA cycle: a mole fraction of about 10⁻¹¹), and before this rule its entries limited every step to α ≈ 10⁻⁷, so no solve could move (issue #466). A step is accepted when it reduces ‖F‖; otherwise it is halved once, and if that does not help either, the solve ends. The run then jumps to G of the best iterate. A solve stops at ‖F‖ ≤ 10·reltol, ten times the noise floor of the state norm, or after eight Newton steps. After a converged solve the run continues with plain cycles, and the stopping rule ends it a few cycles later. After a solve that did not converge, Anderson runs for five cycles. The next solve then runs its cycles at reltol/100 and stops at 10 times that. Without a cycle map (a C++ `CoupledSolver` run not started through `Simulation`), the method behaves as Anderson.

On the shipped decks, with their own grid, start and CSS rule (cycle equivalents are the logged cycles plus the solve's extra cycles; c is the distance from a long plain reference in multiples of the state tolerance ε = 2×10⁻⁵, as in the [reference check](#verification-against-a-long-reference)):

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

The CSS stop is the cycle at which the stopping rule fired, as the run reports it. The none and Newton–Krylov rows of Perez 2019 A and E and the Newton–Krylov row of Nguyen 2023 X were measured on 2026-12-12 by `NewtonKrylovCSSReference` (`core/test/integration/test_newton_krylov_css.cpp`) on the shipped grids (`ADSIM_CSS_CELL_FRACTION=1`), with End-of-cycle state and the rule that a cycle whose state change rises does not pass. In the slow tier that test runs Perez 2019 A and Nguyen 2023 X at half their cells; there Perez 2019 A takes 36 cycle equivalents and ends 0.46 ε (state) and 0.20 ε (KPIs) from its reference, and 50 plain cycles move Nguyen 2023 X's end state by 1.1 ε. The Anderson rows, the none row of Nguyen 2023 X and the Haghpanah 2013 Fig. 5 rows (its shipped 10 cells) are the runs of the [table above](#accelerating-the-approach-to-css), measured the same day on the same decks and grids. Before the start rule and the cap, Nguyen 2023 X took 129 cycle equivalents (two solves of 62 and 53 extra cycles) and Haghpanah 2013 Fig. 5 took 97 (two solves, after cycles 4 and 10, of 39 and 44), one more than no acceleration.
The reference of Perez 2019 A drifts by 0.003 ε, that of Perez 2019 E by 0.10 ε. Nguyen 2023 X has no feasible plain reference: its slowest Floquet multiplier is about 0.998, so a plain run still drifts after a thousand cycles. Instead, 50 plain cycles continued from the Newton–Krylov end state move it by 0.52 ε (Perez 2019 A: 0.38 ε, Perez 2019 E: 5.4 ε). The cap ends the first solve on Nguyen 2023 X at ‖F‖ = 1.0×10⁻⁴ (Krylov vectors 3, 4, 6, 7, 10, 3). The second, after five Anderson cycles, runs at reltol 10⁻⁸ and takes ‖F‖ from 1.4×10⁻⁴ to 7.4×10⁻⁷ (Krylov vectors 12, 25) before the cap ends it too. If a capped solve did not tighten the next one, that solve would stop at ‖F‖ = 6×10⁻⁶ at the deck's reltol, and 50 plain cycles would move its end state by 10 ε; with a cap of 30, by 40 ε.

**What the measurements show.**

- **The finite-difference increment.** At the deck's own reltol (10⁻⁶), J·v to about 10⁻³ is enough on both Perez decks: the first solve converges, at a dominant multiplier of about 0.97 on Perez 2019 E. It is not enough on Nguyen 2023 X. A slow mode of multiplier μ puts an eigenvalue 1 − μ = 0.002 in I − J, as small as the error of J·v. The Newton direction along that mode is then wrong, and the steps stop reducing ‖F‖. With every solve at the deck's reltol, Nguyen 2023 X took 299 cycle equivalents, against 190 for Anderson at the time (95 now). Running the solve's cycles at reltol/100 from the start costs time on the fast decks (Perez 2019 A, before its gas-holdup change: 39 s instead of 28 s, for one cycle equivalent more; Perez 2019 E: 51 instead of 65 cycle equivalents but the same 22 s; Nguyen 2023 X: 152 cycle equivalents, 56 s instead of 81 s). Hence the rule above: tighten only after a solve fails.
- **Krylov vectors per Newton step.** Three to ten on the Perez decks, about as many as there are slow modes, as the Floquet argument predicts. The last steps of a solve need more: near the noise floor GMRES has to resolve the slow mode itself. The slow mode of Nguyen 2023 X needs up to 30, the limit per step.
- **Cost from cold.** 40 to 46 cycle equivalents on the Perez decks, 40 on Haghpanah 2013 Fig. 5 and 94 on Nguyen 2023 X: fewer than no acceleration on every deck, about as many as Anderson on Haghpanah 2013 Fig. 5 and Nguyen 2023 X, and 8 and 15 more than Anderson on Perez 2019 A and E. The run stops at cycle 7 to 15, and the solves' extra cycles are most of the cost. The start rule and the cap were chosen on these decks: a start threshold of 0.01 or 0.003 delays the Haghpanah solve to cycle 22 or 24 for 44 or 45 cycle equivalents; a cap of 50 cost Nguyen 2023 X 111.
- **The cap and the tighter tolerance.** A solve that the cap ends counts as not converged, so the next one runs its cycles at reltol/100. On Nguyen 2023 X the first solve hits the cap at ‖F‖ = 10⁻⁴, and the tighter second solve is what leaves the end state 0.5 ε from its fixed point.
- **The main gain is the end state.** A solve stops at a residual r, which leaves about r/(1 − μ) to go along the slowest mode. On Perez 2019 A that is 0.4 ε from the reference, against 4.0 ε for the plain stop; on Perez 2019 E 5.8 ε, against 27 ε. The remaining distance shrinks with the solve's tolerance, that is with `settings.reltol`.
- **Below the noise floor.** For a deeper CSS, tighten `settings.reltol`: the solve's tolerance follows it. On Perez 2019 A (20 cells) at reltol 10⁻¹², one solve takes ‖F‖ from 5.0×10⁻³ through 5.0×10⁻⁴, 3.2×10⁻⁵, 1.7×10⁻⁶ and 1.8×10⁻⁸ to 6.0×10⁻⁹ (contraction factors 0.10, 0.064, 0.053, 0.011 down to the floor: superlinear, as inexact Newton should be), in 57 extra cycles (that test lifts the cycle cap, which would end the solve at 40). Below about 10⁻⁸ the integrator's absolute tolerances (10⁻⁸ mol/kg on the loadings, 10⁻⁴ K on the temperatures), which reltol does not change, set the floor: the solve stalls at 1.2×10⁻⁸ at reltol 10⁻¹⁰.
- **Warm starts.** Started from the CSS of a neighbouring design (feed step 5 % longer, coarse Perez 2019 A), the first solve needs two Newton steps (‖F‖ 1.8×10⁻⁴ → 2.4×10⁻⁵ → 7.9×10⁻⁶) and 15 extra cycles. This is the situation of the [warm-started optimiser](#warm-started-optimisation-and-studies) and of a gradient computed by perturbing a design.

**When to use it.** Use Newton–Krylov when the state at CSS matters: comparing designs that differ by little, finite-difference gradients, or a slow deck whose plain stop ends far from its CSS. From cold it costs about as much as Anderson, or somewhat more, and it ends closer to the CSS, much closer with a tighter reltol. For a quick look at a deck's KPIs, Anderson is as good. Each solve is reported in the solver log at level *medium* (*Newton-Krylov: |F| … → … in N Newton step(s) …*, then the residual history) and in `sim.css_history()`, at the cycle after which it ran:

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

`newton_cycles` counts the solve's extra cycles (cycle equivalents). `newton_residuals` is ‖F‖ at each Newton iterate, the start first, in the norm of `state_change`. `floquet_multiplier` is the dominant Floquet multiplier of the cycle map: the largest |1 − θ| over the eigenvalues θ of GMRES's Hessenberg matrix, the Ritz values of I − J. Only the directions the Krylov basis explored count, so a solve that needed few vectors can miss the slowest mode (0.30 on the first solve of Nguyen 2023 X, 0.99 on the second). The C++ API is `AccelerationMethod::NEWTON_KRYLOV`, `Simulation::NewtonKrylovRecords()` (*New in 0.21.*; `CSSAccelerator::NewtonRecords()` on the solver's accelerator) and the generic solver `SolveFixedPointNewtonKrylov` in `adsim/solver/newton_krylov.h`.

## Restarting from a cycle state and warm starts

A completed run keeps its **final state**, the state at the end of its last cycle. It holds everything the next cycle depends on:

- the DAE unknowns: concentrations, temperatures, mole fractions, loadings, pressure and velocity, in every cell;
- every endpoint's logged history. A [connected](connecting-beds.md) inlet replays its partner's logged outlet, and when the partner runs later in the cycle that log comes from the previous cycle;
- the buffer-tank summaries a tank inlet reads from its source step.

So a run restarted from the state reproduces the cycle the original run would have done next. The match is to within the integrator tolerance (about 1e-5 relative on the example decks). Without the histories the restart misses by 20–25 % on a deck whose equalisation or buffer tank reads a later step.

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

- `run_cycle()` without a state continues from the last run's final state, so repeated calls step through the cycles one by one. It leaves the deck's number of cycles unchanged.
- A warm-started run counts the cycles behind the state towards the **minimum cycles** floor. The consecutive-cycles rule still applies, and the first cycle has no earlier cycle in the log to compare with. With the defaults (3 consecutive cycles), a run from a state at CSS therefore stops after 4 cycles. On the example decks: Perez2019_A 68 → 4 cycles, Nguyen2023_Exp_VI 75 → 4, Illustrative_TSA_13X 24 → 4, with the same purity and recovery to 1e-5.
- After an edit, a warm start from the previous CSS saves less, because successive cycles still have to carry the bed to the new CSS (see [Warm starts after an edit](#warm-starts-after-an-edit)).
- A state that does not fit the deck is refused with the reason (`check_state`; `set_initial_state` raises `ValueError`). That happens when the components, layers or void regions differ, or the steps or endpoints differ. Different cell counts and step times are not reasons: the run adapts the state (see below). A different state layout, such as another energy-balance mode, fails the run with the reason.
- The state lives for the session only. It is never written to the deck file. It is cleared by the next run and by loading a deck; the warm-start state stays until `clear_initial_state()` or a deck load.

In C++ the same is `Simulation::FinalState`, `RunOptions::initial_state`, `SetInitialState`, `RunCycle` and `CheckState`, with the state in `adsim/solver/cycle_state.h`.

!!! note "New in 0.12"
    The chunked run (`Start` / `Advance`, for a caller that drives the solver itself) behaves as a blocking run. `Start(log_level, on_message, &state)` starts from a state, and without one `Start` uses the `SetInitialState` state if set. The state is adapted to the deck first, and its cycles count towards the minimum cycles. A state that does not fit makes `Start` return false with the reason in the result message. A chunked run that completes or reaches CSS keeps its `FinalState()`. A failed or stopped run has none. To use the [state cache](#warm-started-optimisation-and-studies) in such a loop, see the comment at the top of `adsim/solver/state_cache.h`.

### Moving a state to another grid

A state taken on one grid can start a run on another grid of the same deck, with different cells per layer. The run transfers the state first:

- Inside each layer, every per-cell field is remapped by overlap-weighted cell averages on the layer's uniform cells. The remap keeps each field's layer average and never creates new extremes.
- The gas is remapped as component concentrations, and the fluid temperature weighted by the gas concentration (which keeps the gas's sensible heat). The composition and the pressure are then rebuilt from them, so the pressure is the plain cell average of the old pressure and has no new extremes.
- So every component's gas and adsorbed inventory in every layer is kept to rounding: fine to coarse, coarse to fine, and between uneven counts.
- The velocity is interpolated. It is only a starting guess: the solver's consistent-initial-condition step fixes it and the other algebraic variables, as it does for any warm start.
- The connection histories and buffer-tank summaries belong to steps, not cells, so they are carried over unchanged.
- Refining by a whole-number ratio and coarsening back gives the original state.

So a grid-refinement study can start each level from the previous level's CSS. On a two-layer test deck, the refined grid (12 + 8 cells) reached CSS in 4 cycles from the coarse grid's (6 + 4) CSS, against 22 from cold. The example decks are in the table below.

| Deck (cells) | Cold | Warm from the coarse CSS |
|---|---|---|
| Illustrative_TSA_13X (20 → 40) | 24 | 10 |
| Perez2019_A (20 → 40) | 68 | 14 |
| Nguyen2023_Exp_VI (20 → 40) | 73 | 29 |

The purity and recovery agree with the cold run to 1e-5, and to 8e-5 in the recovery of Perez2019_A, which approaches CSS slowest (cycles run to CSS; measured 2026-12-12).

In C++ the transfer is `RemapCycleState` in `adsim/solver/cycle_state.h`, also available as `Simulation::RemapState`.

### Changed step times

When a step's time has changed since the state was taken, the run stretches that step's logged histories onto the new duration. The shape stays the same in step-relative time, so a connected inlet replays the same profile over the new step. The total moles in its buffer-tank summaries are scaled with the duration, so the average flow stays the same. A step whose old or new time is zero has its histories cleared, and its consumers use their first-cycle values. The first cycle then corrects whatever the stretch got wrong.

`sim.prepare_state(x)` returns the state as the run would start from it, together with a note of what was done. The run puts the same note in its messages (*Initial state: ...*). In C++ this is `Simulation::PrepareState` / `PrepareCycleState`.

### Warm starts after an edit

A study changes the deck between runs. A warm start from the previous run's CSS reaches the new CSS with the same purity and recovery as a cold start of the edited deck, in fewer cycles. These are the example decks as shipped, each warm-started from the CSS of the unedited deck (cycles run to CSS; measured 2026-12-12, with End-of-cycle state and the rule that a cycle whose state change rises does not pass):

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

The saving is largest when the edit leaves the bed close to its old CSS, as with a grid refinement. An edit that moves the CSS a long way still leaves many cycles of slow approach. The largest differences come from where the stopping rule halts each run, not from the start.

### Warm-started optimisation and studies

An optimisation or a sensitivity study runs the same deck many times at nearby points, so each run can start from the CSS of an earlier one. The engine keeps those states in a `CycleStateCache` (`adsim/solver/state_cache.h`), keyed by the decision vector, and starts each new run from the state of the **nearest** point evaluated so far. The distance is Euclidean in the variables scaled to [0, 1] by their bounds; a sensitivity study uses the runs' probability coordinates. The nearest point, not the previous one: a global optimiser jumps across the whole box at first, so the previous candidate is often far away.

- **On by default** in `skarstrom.optimisation.optimise` / `OptimizeSimulation` and in sensitivity studies; `warm_start=False` (CLI `skarstrom sensitivity --no-warm-start`) runs every point cold.
- **The reported optimum is cold.** After the search, the optimum is re-run from the deck's initial conditions; that is the reported cost and KPIs, next to the search's own value (`search_cost`).
- **Only CSS states are cached.** A run that stops at the cycle limit ends in a state that depends on where it started, so it is not reused. A deck without a CSS check, or a fixed-cycle study that never reaches CSS, runs every point cold, exactly as before.
- **A state that does not fit is skipped.** The start goes through the warm-start path above, so changed step times and cell counts are fine. A cached state of another structure (components, layers, steps or endpoints) is refused, the run is cold and the evaluation's `note` says why. A warm-started run that fails is repeated cold.
- **Warm runs stop at the same CSS within the bound, not bit for bit.** With several worker processes in a study, each keeps its own states, so which run starts from which depends on scheduling.

Measured on three example decks as shipped (deck CSS settings, ε = `css.state_tolerance` = 2×10⁻⁵), on 2026-12-12 with End-of-cycle state and the rule that a cycle whose state change rises does not pass. The optimisation varies two step times (Adsorption and Heating on `Illustrative_TSA_13X`, Feed and Evacuation on the other two) over ±20 % of the deck's value, maximising purity + recovery of CO₂, with 20 evaluations (5 initial samples). The study is a Morris screening of the same two step times at ±10 %, 4 trajectories (12 runs). Cycles and wall times are means per run, the first (cold) run included; wall times are from one Linux run with three jobs sharing four cores, so read them to about 15 %.

| Deck (cold CSS cycles) | Task | Cycles per run, cold → warm | Wall time per run, cold → warm | Largest KPI difference warm vs cold | Optimum: cold re-run vs search |
|---|---|---|---|---|---|
| Illustrative_TSA_13X (24) | optimisation | 17.2 → 8.9 | 4.9 → 2.6 s | 0.4 ε | 0.002 ε |
| | screening | 24.8 → 14.2 | 6.4 → 3.8 s | 0.3 ε | — |
| Perez2019_A (68) | optimisation | 70.2 → 22.1 | 65 → 22 s | 4.9 ε | 5.2 ε |
| | screening | 68.9 → 29.3 | 66 → 30 s | 4.1 ε | — |
| Nguyen2023_Exp_I (36) | optimisation | 38.7 → 18.9 | 31 → 15 s | 0.8 ε | 0.25 ε |
| | screening | 36.8 → 21.1 | 32 → 18 s | 0.8 ε | — |

The KPI difference is the largest difference in CO₂ purity or recovery between a warm and a cold run at the same point (for the optimisation, at the points both searches evaluated: the initial samples and any later coincidences). The last column compares the optimum's cold re-run with the value the warm-started search found for it.

- **A warm-started run needs about half the cycles of a cold one or fewer**: 1.7–3.2× fewer cycles per run, and 1.7–3.0× less wall time per run. The gain is largest on `Perez2019_A`, the deck that takes longest to reach CSS. A whole 20-evaluation optimisation of `Perez2019_A` took 8.5 min instead of 23.
- **Everything is within the bound** used throughout this page ($c \le 100$): the largest difference is 4.9 ε, on `Perez2019_A`, the slowest-converging deck, as in [the verification](#verification-against-a-long-reference).
- **The searches end at the same optimum.** On `Illustrative_TSA_13X` both find the same corner of the box. On `Nguyen2023_Exp_I` the warm search's optimum is 0.7 s of feed time from the cold search's and its cold cost is 0.4 ε higher. On `Perez2019_A` the objective is flat near the optimum: the warm search stops 2.9 s of feed time from the cold search, with a cold cost 3.5 ε higher (7×10⁻⁵ in purity + recovery). Two searches whose costs differ by a few ε take different paths through the box; that is a property of the search, not an error of the warm start.
- **The screening's μ\* agree to 1 %** on every deck and output (to 0.6 % in purity and recovery), so the ranking is the same. A run's noise from the stopping rule is a few ε at most; keep the effects being measured well above it (tighten `css.state_tolerance` for the study, see [Sensitivity Analysis](sensitivity.md#rules-that-keep-the-numbers-honest)).

## Verification against a long reference

`core/test/validation/test_css_reference.cpp` (slow tier) checks, deck by deck, that a run stopped at CSS has reached the cyclic steady state of a much longer run. It compares the end-of-cycle state, not only the KPIs. For each deck it makes:

- **plain**: a run to CSS with the deck's own rule;
- **Aitken** and **Anderson**: the same run with each acceleration method;
- **warm**: a warm start from the reference end state with every loading scaled by 0.8 and every temperature raised by 10 K, run to CSS from a cycle count of 0;
- **reference**: the plain stop continued with the CSS check off, for two segments of max(100, plain stop + 1) cycles each.

A CSS tolerance 100 times tighter than the default (2×10⁻⁷) would sit below the noise of the state change itself, about 10⁻⁶ at the default `settings.reltol`, and would stop only by chance. That is why the reference is a fixed long run instead. The distance between the ends of its two segments (the *drift*) shows how far the reference itself still is from the true CSS.

Each run is compared with the reference in three ways:

- **State**: the largest, over the fields, of the RMS difference divided by the scale of the [state test](#state-test). That is the RMS total loading for the loadings, 1 for the mole fractions, and the RMS value for pressure and the fluid, solid and wall temperatures.
- **Histories**: each endpoint's logged run, through the moles it passed (relative to the largest endpoint flow) and their average composition.
- **KPIs**: the purity and recovery of every tracked component, as absolute differences.

Each distance is divided by the stop's state tolerance $\varepsilon$ (2×10⁻⁵ on every deck) to give $c$: a stop at tolerance $\varepsilon$ must be within $c\thinspace\varepsilon$ of the reference. The test holds every deck and method to one bound, $c \le 100$, and requires a reference drift of at most $1\cdot\varepsilon$. It prints the measured $c$ of each:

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
| `FiveStepProductPurge` (no KPI configured; its deck has no CSS method, so the test runs it with End-of-cycle state) | plain | 95 | 9.0 | 1.2 | — |
| | Aitken | 44 | 2.9 | 0.55 | — |
| | Anderson | 43 | 12 | 1.3 | — |
| | warm | 88 | 8.9 | 1.4 | — |

The table describes the shipped decks, so it was measured on their shipped grids (2026-12-12, `ADSIM_CSS_CELL_FRACTION=1`). In the slow tier the test runs every deck at half its cells per layer, which costs less than half the time per cycle; there the plain and warm stops and their $c$ stay close to this table (`Perez2019_E` plain: stop 165, $c$ 25, against 166 and 26; `Ward2024`: 160 and 20 against 159 and 21). The accelerated stops can differ more: Anderson ends 22 ε from the reference on `Ward2024` (10 here) and 4.8 ε on `Perez2019_A` (0.72 here), still far inside the bound. Every run stops on End-of-cycle state, under the rule that a cycle whose state change rises does not pass. Since the previous measurement (2026-12-03) the plain stops of `Perez2019_A` (47 to 53), `Perez2019_E` (163 to 166) and `Ward2024` (150 to 159) have moved later; the stops of the other decks are unchanged.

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

A $c$ below the drift is at the reference's resolution. That applies to the smallest TSA figures.

What the table shows:

- **Every stop is at the reference's CSS, within the bound.** None is near $c = 100$. The furthest are the plain and warm stops of the slowly converging decks: `Perez2019_E` ($c$ 26) and `Ward2024` (21). With a geometric approach of rate $\rho$, the error left at a stop is about $\varepsilon\rho/(1-\rho)$ (see [What the defaults deliver](#what-the-defaults-deliver)), so a slow deck stops further away. Lower `css.state_tolerance` for such a deck when the state itself matters.
- **The bed state is the strictest measure.** The KPIs settle before the loadings do: on `Perez2019_E` the plain stop's loadings are 26 ε from the reference, its KPIs 2.3 ε.
- **Both acceleration methods stop sooner than the plain run on every deck, within the same bound.** On `Perez2019_E` Anderson stops at cycle 30 within 13 ε and Aitken at 41 within 25 ε, where the plain run needs 166 cycles and ends 26 ε away. Anderson ends much closer than the plain run on `Perez2019_A`, `Perez2019_E`, `Nguyen2023_Exp_I`, `Vysyaraju2024_PSA_exp1` and `Ward2024`; on `Nguyen2023_Exp_VI` and `FiveStepProductPurge` it ends about as far as the plain run, and Aitken ends closer.
- **A warm start from a perturbed state reaches the same CSS as the plain run**, with about the same $c$.

**Decks left out.** The test runs eight of the example decks. The others are left out:

- The breakthrough decks (Casas 2012, Nguyen 2022, Streb 2021, Ward 2022) run one step once and have no cyclic steady state.
- `Perez2019_F`, `Nguyen2023_Exp_VII` to `Exp_X` and the two Arora decks stop after 300 to 1550 cycles. A reference of three times that would take 10 to 40 minutes per deck.
- `Ferre2026_NaYF` takes about 1.2 s per cycle, so 15 minutes.
- `Perez2019_B` to `D1` and `Nguyen2023_Exp_II` to `V` are the same cycles as the decks above at other operating points.

## Independence from the starting state

`core/test/validation/test_css_start_independence.cpp` (slow tier) checks that the cyclic steady state does not depend on where a run starts. It uses the decks of the [reference check](#verification-against-a-long-reference). Each is run to CSS with its own rule from several starts:

- **shipped**: the deck as shipped.
- **clean**: a gas of the weakly adsorbed component alone. Loadings always start in equilibrium with the initial gas, so only that component is adsorbed. This is N₂ for the CO₂/N₂ decks and He for `Vysyaraju2024_PSA_exp1`.
- **feed**: the feed gas, so the bed starts saturated with the feed.
- **hot** and **cold**: the shipped deck's state after one cycle, with every temperature (fluid, solid, wall) raised or lowered by 40 K, given through the warm-start API.
- **hot deck** and **cold deck**: the deck's own initial temperatures (gas and solid, wall) edited by ±40 K.
- **neighbour**: the CSS of a deck with the same cycle at another operating point, also given through the warm-start API. The pairs are `Perez2019_A` from `Perez2019_B`, `Perez2019_E` from `Perez2019_D1`, `Nguyen2023_Exp_I` from `Exp_II` and `Exp_VI` from `Exp_VII`. The other decks have no such neighbour.

A start that coincides with the shipped initial conditions is not run again. That is the feed start of the Perez and Nguyen decks and the clean start of the others.

The hot-deck and cold-deck starts edit the deck's initial temperature. Earlier engines evaluated the gas heat capacities once at the initial-condition pressure and temperature and held them for the run, so editing the initial temperature also changed the model: `Ward2024` started 40 K colder that way converged to a different CSS (recovery 0.91746 against 0.91770; issue [#145](https://github.com/samaffleck/skarstrom/issues/145)). The heat capacities are now the ideal-gas $C_{p0}(T)$ at the local temperature ([Equation of State](equation-of-state.md#gas-heat-capacity)), so the initial temperature is only a start, and the hot and cold deck starts land where the hot and cold warm starts do. The initial composition sets no model parameter, so the clean and feed starts edit it directly.

Every start is compared with the shipped start's CSS, using the [same distances](#verification-against-a-long-reference) and the same bound, $c \le 100$. Two stops that approach the CSS from different sides can be up to the sum of their own distances from it apart.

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
| `FiveStepProductPurge` (no KPI configured; End-of-cycle state, as in the reference check) | shipped (clean) | 95 | | | |
| | feed | 77 | 0.16 | 0.13 | — |
| | hot | 106 | 0.06 | 0.15 | — |
| | cold | 90 | 18 | 2.2 | — |
| | hot deck | 106 | 0.22 | 0.21 | — |
| | cold deck | 88 | 18 | 2.3 | — |

Measured 2026-12-12 on the shipped grids (`ADSIM_CSS_CELL_FRACTION=1`), with End-of-cycle state and the rule that a cycle whose state change rises does not pass. In the slow tier the test runs at half the cells per layer; there the stops are within a few cycles of this table and the large $c$ values within about 10 % (the largest, `Perez2019_E` hot, is 51 against 53).

What the table shows:

- **Every start reaches the same steady state.** No deck has a second CSS.
- **The starts fall into two groups, each about as far from the shipped start as the plain stop is from the [long reference](#verification-against-a-long-reference).** Stops that approach the CSS from the same side as the shipped start end close to it. Stops from the other side end about twice the reference distance away. On `Perez2019_E` the clean, hot and hot-deck starts are 52–53 ε from the shipped start; the plain stop is 26 ε from the reference. The cold, cold-deck and neighbour starts are within 0.4 ε. On `Ward2024` the feed, cold and cold-deck starts are 41 ε away; the plain stop is 21 ε from the reference.
- **Editing the deck's initial temperature changes only the start.** Each deck's hot-deck and cold-deck starts end on the same side of the CSS as its hot and cold warm starts, at distances from the shipped start that agree with theirs to about 1 ε.
- **In the KPIs the largest difference between starts is 4.7 ε** (`Perez2019_E`), about 9×10⁻⁵ in purity or recovery.
- **The neighbour start helps most on the slow deck.** `Perez2019_E` from `Perez2019_D1`'s CSS stops at cycle 135 instead of 166, within 0.1 ε of the shipped start's CSS.

## Grid sequencing

Does it pay to run a coarse grid to CSS first and warm-start the fine grid from it ([moving a state to another grid](#moving-a-state-to-another-grid))? `core/test/validation/test_grid_sequencing.cpp` (slow tier) measures the time to the fine-grid CSS three ways on six of the [reference decks](#verification-against-a-long-reference), each with its own stop rule and no acceleration:

- **cold**: the deck's own grid (N cells per layer) from its initial conditions;
- **2-level**: N/2 cells to CSS, then N cells from that state;
- **3-level**: N/4 → N/2 → N cells, each level from the last one's CSS.

The table gives the cycles run at each level (cells: cycles) and the wall time of each path. The table describes the shipped decks, so it was measured on their shipped grids (2026-12-12, `ADSIM_CSS_CELL_FRACTION=1`), with End-of-cycle state and the rule that a cycle whose state change rises does not pass. In the slow tier the test's fine level is half the deck's cells; there the warm-started fine level needs 27-54 % of the cold cycles and every path ends within 40 ε of the cold run. The times are from one Linux run with two decks running at a time, so read them to about 10 %. The test asserts no times, only that every level reaches CSS, that the final state agrees with the cold run's within the [same bound](#verification-against-a-long-reference) ($c \le 100$), and that the warm-started fine level needs fewer cycles than the cold run.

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

What the table shows:

- **A cycle costs about in proportion to the cells**: halving the grid makes a cycle 2.1-2.7 times cheaper (`Perez2019_A`: 0.73, 0.33 and 0.15 s per cycle on 80, 40 and 20 cells).
- **A coarse grid needs as many cycles to CSS as the fine one.** The approach to CSS is set by the cycle, not by the grid.
- **The warm-started fine level needs 15-51 % of the cold cycles**: 15-20 % on `Perez2019_A` and `E`, 22-28 % on `Nguyen2023_Exp_I` and `Ward2024`, 42 % on `Illustrative_TSA_13X` and about half on `Vysyaraju2024_PSA_exp1`. On the TSA deck the fine level cannot go much below its 10 cycles: three consecutive passing cycles and the settling of the remapped fronts take most of them. The PSA deck still needs 35-37 cycles on the fine grid from the coarse CSS; it is the one deck where the warm start saves no time.
- **So sequencing saves 27-53 % of the time where the fine level needs less than about a third of the cold cycles**, and nothing where it needs half. A third level helps a little more (it makes the first CSS cheaper still), at most another 0.4 in speed-up. It was slower than two levels only on the TSA deck, by 0.3 s, inside the timing noise.
- **Every path reaches the same CSS.** The largest distance from the cold run is 37 ε in the state (`Ward2024`), close to the 41 ε of the [cold and feed starts](#independence-from-the-starting-state) of that deck, which approach from the same side; in the KPIs at most 2.4 ε.

Recommendation:

- **For one run on one grid**, sequencing pays on decks that take more than about 40 cycles to CSS: expect 1.4-2.1× on the slower VSA decks. On a deck that converges in a few tens of cycles it saves nothing worth the extra step. It never changes the answer beyond the stop rule's own spread.
- **Use two or three levels, each half the last**, and keep each level's own stop rule. Going below about 20 cells on these decks gains little more, since the coarsest level costs little already.
- **A grid-refinement study should always warm-start each level from the previous level's CSS** (`RemapCycleState`). The study needs every level's CSS anyway, so the coarse levels cost nothing extra and each finer level needs only 15-51 % of its cold cycles. The last level of a study is the most expensive one, so this saves most of the study's time on the decks that need many cycles. Tighten `css.state_tolerance` as the study does; the agreement above scales with it.
- Sequencing is a two-line loop over `RunOptions::initial_state` (`sim.run(initial_state=coarse.final_state())` in Python, after setting the fine cell counts), so there is no separate grid-sequence option.

## Cycle-map Jacobian by forward sensitivities (prototype)

A Newton–Krylov solver for the cyclic steady state solves G(x) − x = 0, where x is the differential state at the start of a cycle and G(x) the state one cycle later. Each Krylov vector needs a product Φ_x·v of the cycle map's Jacobian with a direction v. One way to get it is to integrate the cycle once with IDAS forward sensitivities whose initial values are the directions. The step sequence and the matrix factorisations are then the base run's, and each direction adds only the sensitivity corrector solves. Glover, Papathanasiou & Pini (2026) imply about 0.1 cycle of extra work per direction. The engine has a prototype of this (`CycleJacobianVector`, `adsim/solver/cycle_sensitivity.h`, internal, C++ only), checked against a centred finite difference (G(x + hv) − G(x − hv))/2h of the plain cycle at reltol 10⁻¹⁰. The difference's own error is estimated from the steps h and 2h. Measured in `core/test/integration/test_cycle_sensitivity.cpp` (`CycleSensitivity.MeasureCostAndAccuracy`, slow tier).

**How it works.** The prototype runs the cycle's steps as the solver does, without logging, retries or the CSS check. It restarts the sensitivities at every step switch together with the integrator: they are read at the end-of-step point before `IDAReInit` drops IDA's history, then `IDASensReInit`, and the same `IDACalcIC` that makes the state consistent with the new step's boundary conditions also makes the algebraic sensitivities consistent. Sensitivity error control is off, so the step sequence is the base run's whenever the sensitivity corrector converges. The engine links IDAS rather than IDA for this. IDAS has the same entry points, and the end state and integrator counters of six example decks are bit-identical. Three things had to be set differently from IDAS's defaults:

- **The sensitivity residual F_y·s + F_y′·s′** is a difference quotient of the engine's residual whose increment is scaled to the state: ε^(1/3) relative to |y| + abstol for the centred quotient, ε^(1/2) for the forward one. IDAS's internal quotient perturbs by about reltol·|y|, and its rounding error is of order one in IDA's weighted norm.
- **The quotient uses its own scratch vectors.** With the simultaneous corrector, IDAS's `IDACalcIC` passes its trial state as y and the same vector again as scratch to the sensitivity residual function, so a residual function that writes its scratch overwrites y. This is a SUNDIALS issue (`idas_ic.c`, `IDAfnorm`).
- **The sensitivity tolerances** are the state's tolerances times the size of the direction. With the state's absolute tolerances alone, a component whose sensitivity starts at zero (the pressures, abstol 10⁻⁶ Pa) gets a weight no corrector can meet.

**Where it works.** On the single-step Casas 2012 breakthrough deck, started after one warm-up cycle so the measured cycle begins from a flowing bed, a smooth temperature bump gives a Φ_x·v that agrees with the finite difference to the difference's own error. On 10 cells the agreement is 7.5×10⁻⁴ against an error estimate of 7.1×10⁻⁴ (the fast-tier test). On the deck's grid (160 cells, 1440 unknowns) it is 2–3×10⁻³ against 2–4×10⁻³, but only at reltol 10⁻¹⁰. At the deck's reltol (10⁻⁶) the sensitivity corrector fails right after the cycle start for most directions.

**Cost.** Even where it converges, the cost is far from 0.1 cycle per direction. On Casas 2012 at its own grid (plain cycle 0.08 s, 1567 residual calls, 66 steps), the only runs that completed at the deck's tolerance were the 16-direction runs with the centred quotient:

| Corrector | Directions | Wall time / plain cycle | Extra wall per direction [cycles] | Extra residual calls per direction [cycles] | Steps | Sensitivity convergence failures |
|---|---|---|---|---|---|---|
| staggered | 16 | 52 | 3.2 | 2.4 | 247 | 186 |
| simultaneous | 16 | 43 | 2.6 | 1.9 | 250 | (not counted separately) |

With 1 and 4 directions, and with the forward quotient, the runs failed in the first step. Every sensitivity convergence failure makes IDA cut the step, so the sensitivities do not follow the base run's step sequence (247 steps against 66) and the saving the method relies on is lost.

**Why it fails.** The residual is not differentiable everywhere. The upwind direction switches with the sign of the velocity, the flux limiters (WENO, van Leer) and clamps have corners, and at a step switch (a valve opening, a flow reversing) the velocities pass through zero. Where a direction straddles such a corner, F_y·s from a difference quotient is not linear in s. The Newton iteration for the sensitivities then cycles instead of converging: on Perez 2019 A, after the first step cut the error by 10⁴, the iterates of the consistent-IC solve repeated with period 3 at a weighted norm of about 1, at every tolerance tried. The matrix itself is right: at every point checked it agrees with a centred difference of the residual to 10⁻¹⁴ (upwind scheme). The sensitivity IC system is well conditioned (condition number 9 after scaling). Started from the dense solution of that system, IDAS still fails. With WENO, even the finite difference of the cycle is noisy: h and 2h disagree by 1.5×10⁻² for a random direction on Perez 2019 A, against 2.5×10⁻⁵ with upwind. On Perez 2019 A (four steps) no sensitivity run completed a cycle, with any corrector, quotient or tolerance tried. A temperature bump fails at the Evacuation switch, a random direction at the cycle's first consistent-IC solve. From the deck's bed at rest the velocities sit exactly on the upwind switch at the first step's start, which is why the prototype has warm-up cycles.

**What it means for a Newton–Krylov CSS solver.** IDAS forward sensitivities with a difference-quotient residual do not give Φ_x·v on the PSA decks: they fail across the step switches. Where they do run, they cost several cycles per direction, more than a finite difference of the cycle (one cycle per direction, two if centred). The options are:

1. A **finite-difference J·v**, (G(x + hv) − G(x))/h, one plain cycle per Krylov vector. It needs no change to the integrator and works across switches, but needs a step h well above the integrator's noise (G at reltol 10⁻⁸ or tighter).
2. A sensitivity residual that is **linear in s by construction**: the product of an assembled F_y and F_y′ (coloured, as the solver's Jacobian already is) with s. Its corrector converges like the matrix it uses, at the cost of one extra coloured evaluation per step whatever the number of directions. That pays off only with many directions per cycle.
3. **Smoothing the corners** (a smooth upwind switch and limiter) so that sensitivities exist, which changes the model's results.

The prototype stays internal; it covers a single bed without connections or buffer tanks.

## Practical guidance

- Set a generous **Number of Cycles** (an upper bound) and let a CSS method stop the run when converged.
- Use **End-of-cycle state** (the default). The deprecated methods stop on part of the state only: the gas profiles and the total balance can settle long before the adsorbed inventory of one component does. In `Perez2019_E` the total balance closes within 0.5 % after 91 cycles, the CO₂ balance only after 449, and the CO₂ purity rises from 80 % to 87 % in between.
- For a study that compares small differences between runs (a [sensitivity study](sensitivity.md), an optimisation), tighten `css.state_tolerance` (the error left at the stop scales roughly with it), keeping it above the noise floor described above.
- `sim.css_history()` reports, for every logged cycle, the method's own measure and its tolerance (`error`, `tolerance`: the state change for End-of-cycle state), the state change and its tolerance (`state_change`, and `state_tolerance`, which is 0 for the methods that do not stop on it), the per-component cycle balance (`balance_error`, for every method), and how many consecutive cycles have passed (`passing_cycles` of `required_cycles`). The solver log at level *medium* prints the same after every cycle.
- If a run reaches the cycle limit without converging, either increase the limit or loosen the tolerance — and check that the cycle actually *can* close (e.g. that feed, product and purge flows are balanced).
- Keep enough cycles logged (**Maximum Number of Cycles to Log** in the [solver settings](solver-settings.md)) to plot the approach to CSS and confirm the last cycles overlay.
