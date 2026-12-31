# Run health

!!! note "New in 0.9"
    The run-health checks, `result.healthy` and `result.warnings`, `sim.run_health()` and the `healthy` and
    `run_health` fields of the CLI `--json` summary are not in 0.8.

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
-->

This page describes the run-health checks: the tests that the solver makes during a run for symptoms of a result that you must not trust. It gives each check, its measure, its threshold, the suspects and what to do. Read [Solver Settings](solver-settings.md) first. The source is `core/include/adsim/solver/run_health.h` (the header comment, `RunHealthThresholds` and `RunHealthWarning`) and `core/src/solver/run_health.cpp`.

The tests of the engine examine the decks of the engine. Nothing in them examines *your* deck while it runs. A deck can be wrong in ways that no test covers (too few cells, steps that are too short, a tolerance that it cannot meet). It can still finish with the status `completed` and KPIs that look correct. The run-health checks are cheap tests that the solver makes after each cycle for the symptoms of such a run. They never stop a run, and they never change its status, exit code or results. They only add warnings and set `healthy` to false.

**A run-health warning is a wrong answer until you can explain it.** The status stays `completed` (or `reached_css`), so you must examine the warnings yourself.

```python
result = sim.run()
result.ok, result.healthy          # finished, and no run-health check fired
for w in result.warnings:          # RunHealthWarning
    print(w.code, w.value, w.threshold, w.cycle, w.step_name, w.suspects, w.hint)
sim.run_health().cycles            # the measures of every completed cycle
```

## The warning

Each warning has these fields:

| Field | Meaning |
|---|---|
| `code` | One of the eight codes below |
| `value`, `threshold` | The measure and the threshold that it passed |
| `cycle` | The 0-based cycle (-1 for the run as a whole) |
| `step`, `step_name` | The 0-based step and its name (-1 and `""` when the warning is not about one step) |
| `component` | `MASS_BALANCE_STUCK`: the component. `REACTION_STIFF`: the component with the near-zero mole fraction. `SUPERSATURATION`: the supersaturated component. `LIQUID_HOLDUP`: the condensing component |
| `suspects` | What to examine first |
| `hint` | What to try |
| `message` | One line for the log |

The C++ struct `adsim::RunHealthWarning` also has `check` (the `RunHealthCheck` enum) and `reaction` (`REACTION_STIFF`: the name of the reaction). The Python `RunHealthWarning` and the CLI JSON do not have `reaction` (issue [#537](https://github.com/samaffleck/skarstrom/issues/537)). The `message` names the reaction.

The rules:

- Each code gives a maximum of one warning in each run, at the cycle where its value was largest. `END_PRESSURE_NOT_REACHED` is different: it keeps the last cycle that missed.
- Each code has a switch, `settings.warn_<code in lower case>` (on by default). The solver does not report a switched-off check, and a switched-off check does not make the run unhealthy.
- The warning manifest (`skarstrom.warning_manifest()`) lists the checks with their `code`.
- The solver logs each warning one time at the end of the run, at the log level *low*.
- The CLI `--json` summary has `healthy` and `run_health` (the same structured warnings). It also adds their messages at the end of `warnings`. The text summary has a `Health:` line. The CLI prints the run-health warnings to stderr, also with `-q`.

## Symbols

| Symbol | Meaning | Unit |
|---|---|---|
| $y_i$ | Gas mole fraction of component $i$ | - |
| $P$ | Pressure | Pa |
| $T$ | Temperature (of the gas, or of the wall for the wall measure) | K |
| $p_{sat,i}(T)$ | Saturation pressure of component $i$ (`adsim::SaturationPressure`) | Pa |
| $S$ | Relative saturation, $y_i P / p_{sat,i}(T)$ | - |
| $e$, $e_k$ | Cycle balance error (mole or energy), at cycle $k$ | - |
| $W$ | Window of the stuck rule, 5 cycles | - |
| $x_\text{ref}$ | Reference mole fraction of a trace component (its largest inlet or initial mole fraction) | - |
| $L$ | Liquid hold-up on the solid | mol/m³ of bed |
| $L_{max}$ | Maximum hold-up that the model can carry | mol/m³ of bed |
| $T_s$ | Solid temperature | K |
| $\varepsilon_b$, $\varepsilon_p$, $\varepsilon_t$ | Bed, particle and total void fractions | - |
| $\rho_{L,sat}$ | Saturated-liquid molar density | mol/m³ |
| $\rho_b$ | Bulk density of the bed | kg/m³ |
| $q_c$ | Adsorbed loading of the condensing component | mol/kg |
| $G_\text{vap}$, $G_\text{liq}$ | Gibbs energy of the vapour and the liquid root of a cubic | J |
| $n$, $R$ | Moles, gas constant | mol, J/(mol K) |

## The checks

### `MOLE_FRACTION_SUM`

The measure is the largest $|\sum_i y_i - 1|$ over the logged times of the cycle and the cells of the column (packed and void cells). The solver solves each component balance for its own mole fraction, so nothing forces the sum to 1. The sum moves away from 1 when a convective scheme or a source does not conserve the gas composition. A past advection defect let the sum get to approximately 3 while the run still reported `completed`.

Suspects: the advection scheme (`settings.advection_scheme`), the grid, the step and the outlet with the largest error. What to do: run again with `upwind` (or `weno_scaled`) and with more cells, and compare. If the sum changes with them, the error is numerical. If it does not change, the error is in the model.

### `MASS_BALANCE_STUCK`

The measure is the cycle mole balance of each component (the `mass_balance_error` diagnostic of the KPIs, from the KPI quadratures when they are on, else the trapezoid). The balance is:

1. the net moles that went in through all endpoints,
2. plus the moles that the reactions made,
3. minus the change of the gas and adsorbed inventory of the column,
4. divided by the moles supplied: the moles that went in plus the moles that the reactions made. The net generation of a reactant is negative and adds nothing. *Changed in 0.19.*

Thus the check measures a reaction product that goes in only as a trace against its production. The balance compares flows with the inventory. Thus a conservative run closes it on *each* cycle to the integration error, whether or not the run is near cyclic steady state. A balance that stays open as the run settles is a model error (moles gained or lost), not slow convergence.

The rule at cycle $k$, with the window $W$ = 5 cycles. The warning fires when all three conditions are true:

1. The end-of-cycle state change at $k$ (the measure of the CSS state test, [Cyclic steady state](cyclic-steady-state.md)) is $10^{-3}$ or less: the run is settled.
2. Each $|e|$ in the window $k-W+1 \dots k$ is more than the threshold ($2 \times 10^{-3}$).
3. The balance stopped decreasing: $(|e_k| / |e_{k-W+1}|)^{1/(W-1)} \ge 0.9$. It decreased by less than 10 % in each cycle over the window.

The check does not examine a component whose supply over the cycle is at round-off level (its balance is NaN). The round-off floor is $10^{-12}$ of the column inventory (all components, fluid and adsorbed).

On a liquid deck, a trace component uses its own scale instead, if that scale is smaller: $10^{-6}\,x_\text{ref}$ times the moles of all components that went in over the cycle. Thus the check also examines a 1 ng/L solute (approximately $10^{-16}$ mol in each cycle against an inventory of a few moles). Gas decks keep the inventory floor. Liquid decks with trace scaling off (`settings.trace_tolerance_factor` 0 and no `fluid.component_abstol`) also keep it. *Changed in 0.19.* The per-component CSS balance (Mass Balance (Per-Component), [Cyclic steady state](cyclic-steady-state.md)) uses the same trace floor. Thus that test also examines a trace solute that this check examines.

The check needs the KPI quadratures (on by default, [Performance metrics](performance-metrics.md)). Without them, the solver does not record the column inventory, and the check does not run.

### `STEP_RETRIES`

The measure is the number of rejected integrator attempts in a cycle for each accepted internal step. The rejected attempts are the error-test failures, the nonlinear convergence failures and the step recoveries of the solver. The check examines only a cycle of 50 or more accepted steps. Many rejections mean that the integrator cannot easily solve the deck: a tolerance that it cannot meet, an abrupt boundary condition, or a grid that is too coarse for a front.

Under `weno` or `van_leer`, the hint also suggests `settings.advection_scheme = weno_scaled` for a deck with a fast reaction. The two schemes are unstable on its steep front. The run then takes many short steps or stops with "too much work" ([numerics](numerics.md#advection-schemes)). *New in 0.19.*

The integrator counters, including the recovered-step count (`recovered_steps`), are the same for a run in slices (the chunked solver, `CoupledSolverChuncked::GetStatistics()`) and for a blocking run. *New in 0.9.*

### `REACTION_STIFF`

The integrator step collapsed at a reacting cell. The warning fires when one of these conditions is true in one cycle step:

- 100 accepted internal steps shorter than $10^{-4}$ s had their largest weighted local error estimate in a cell that has a reaction.
- the step failed while its last accepted step was that short there.

A reaction that relaxes much faster than the flow can hold the step at its own time scale (microseconds) for the rest of the step. The run then becomes very slow, or fails with "too much work".

The warning names the component (`component`) and the reaction to examine. The C++ field is `reaction`. In Python, the `message` names the reaction. The check selects the component as follows:

1. Of the components that the reactions of the cell raise to a power below 1 (a negative order, a square root in a reverse term), it takes the one with the smallest mole fraction in that cell.
2. If there is no such component, it takes the participant with the smallest mole fraction.

Of the reactions that involve that component, it takes the one with the largest rate there. The value is the number of short steps.

The checks above run as each cycle completes. This check is different: it counts during the cycle step and reports at once. Thus it also gets to a run that then fails: the log of the failed run has the message.

Suspects: the reaction and its rate law, the near-zero mole fraction of the component (typically a product in a bed that does not hold it yet), the initial gas composition. What to do: start the bed with some of the component in `initial.y`, or at the gas-phase equilibrium of the feed. Add a trace to the feed. Examine the orders and the units of the rate constants. Refer to [Reactions: start-up of fast reactions](reactions.md#start-up-of-fast-reactions).

### `SUPERSATURATION`

!!! note "New in 0.16"
    The `SUPERSATURATION` check, its switch `settings.warn_supersaturation`, the start-of-run warnings for
    supersaturated inlets and initial gas, and the `supersaturation_gas` and `supersaturation_wall` measures of
    `sim.run_health().cycles` are not in 0.15.

The partial pressure of a component went above its saturation pressure, and the deck does not model the condensation of that component. Without a condensation model, these things occur:

- no liquid forms.
- the gas keeps the supersaturated mole fraction.
- no heat of condensation is released.
- the GAB, GAB–Young and cubic-Langmuir kinds continue smoothly past saturation (refer to [Isotherms](isotherms.md)).

A run that crosses saturation is outside the range of the model. Its results after that point are not physical. The check uses a different rule for a component whose condensation is modelled. Refer to [Components that condense](#components-that-condense) below.

The measure is the relative saturation

$$S = \frac{y_i P}{p_{sat,i}(T)}$$

The check takes the largest $S$ over the logged times of the cycle, the cells of the column (packed and void cells) and the components that can condense. A component can condense when it has a saturation curve in the component table of the engine (the vapour-pressure ancillary, `adsim::SaturationPressure`) and it is below its critical temperature at $T$. Nothing condenses above $T_c$. Thus nitrogen, hydrogen, methane and helium at ambient temperature never count. Carbon dioxide counts below 304.1 K. The check takes $S$ two times:

- **in the gas**, at the gas temperature: the gas itself is supersaturated.
- **at the wall**, at the wall temperature (the cold-wall measure): each cell of the axial model touches the wall, and vapour condenses on a wall below its dew point while the bulk gas is not saturated. A cold jacket, a cold ambient through a thin wall or a cold initial wall usually causes this measure to fire first.

The warning fires when one of the two measures goes above 1, with no margin: saturation itself is the limit of the model. The value is the gas measure when the gas itself is supersaturated, else the wall measure. The message names the measure, the component, the cell and its height, the step, the time in the step and the other measure. The measures of each cycle are `supersaturation_gas` and `supersaturation_wall` in `sim.run_health().cycles`. They are NaN when no component can condense, and while the check is switched off. The check evaluates the saturation curve one time for each logged point, cell and condensable component.

The same switch also turns on a check at the start of the run. The solver logs it with the other deck warnings. It examines:

- the initial gas, at the initial temperature and at the initial wall temperature.
- each inlet that has its own gas (not a connected stream or a buffer-tank inlet), at its inlet temperature.

The check takes a flow inlet at the bed pressure. It estimates this pressure as the end value of the pressure boundary of the step at the other end, else the initial pressure. It takes a pressure inlet at its own end value. An isothermal run uses the isothermal temperature.

Suspects: the water (or other vapour) content and the temperature of the feed and of `initial.y`, the wall, jacket or ambient temperature for the wall measure, and the pressure of the step. What to do:

- If the process really gets to saturation (a cold humid feed, a compressed humid gas), the model is not correct there. Dry or warm the feed, or decrease its pressure, before the bed. Or use the results as an upper bound only.
- If only the wall measure fires, examine the wall and jacket temperatures (`initial.wall_temperature`, the heating medium, `bed.ambient_temperature`) and the heat transfer of the wall. Insulation or a warmer jacket keeps the wall above the dew point.
- If it fires only for a short time ahead of a front, use a finer grid to find whether the overshoot is numerical.

#### A gas past the vapour branch of a cubic

*New in 0.21.* With a [cubic equation of state](equation-of-state.md#real-gas-cubic-equation-of-state), the balances keep the vapour root of the cubic and do not model a liquid phase. The check also examines the cubic itself at each logged time and cell of the cycle, at the $T$, $P$ and composition of the cell (`CubicEOS::MetastableVapourCheck`). It looks for two conditions:

- **a metastable vapour**: the cubic has three real roots, and its liquid root has the lower Gibbs energy, so the mixture would condense. The value is $(G_\text{vap} - G_\text{liq})/(nRT) > 0$, the largest over the cycle.
- **no vapour root**: the state left the mechanically stable ($\partial P/\partial v < 0$) vapour branch. The value is $+\infty$.

The threshold is 0. The message names the cell and its height, the step and the time in the step. What to do: decrease the pressure, increase the temperature, or decrease the content of the condensable components. This test does not need a saturation curve. Thus it also covers components without one, and mixtures near their dew point.

#### Components that condense

!!! note "New in 0.19"
    The step-end rule for condensing components, its threshold 1.05 and the `supersaturation_step_end`
    measure of `sim.run_health().cycles` are not in 0.18.

When the [liquid hold-up on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up) (`condensation.holdup.enabled[Component]`) or the [wall film](mass-balance.md#condensation-on-the-wall) (`condensation.wall_film.enabled[Component]`) is on for a component, the engine models its condensation. The condensation rate is finite: the liquid grows only while the gas is above saturation. Thus the gas goes above $S = 1$ wherever liquid forms. At a sharp front (steam onto a cold bed), it can go above 2 for a short time. This is the model in operation, not a gas outside the range of the model. For such a component:

- the two measures above (in the gas and at the wall) do not fire the warning, and the start-of-run check does not warn about its inlets or its initial gas.
- the check instead takes $S$ in the gas, at the gas temperature, at the **end of each step** (the last logged time), over all cells. The condensation model brings the gas back to saturation on its own time scale. Thus a gas that is still above saturation when the step ends means that the condensation rate is too slow for the vapour that the step brings in. The warning fires when this measure goes above **1.05**. Its message says "still supersaturated in the gas at the end of step", and its threshold is 1.05.

The 5 % margin covers the small excess that a finite rate leaves at steady state, where a feed near saturation goes into a condensing zone. The shipped decks with condensation stay below it: approximately 1.0 for `Illustrative_Humid_DAC_TVSA_Holdup` and `Illustrative_Humid_DAC_TVSA_Wall_Film`. Three conditions can cause the measure to go above the margin:

- a feed that is far above saturation;
- a rate multiplier much less than 1;
- a grid that is too coarse for the front.

What to do: increase `condensation.holdup.rate_multiplier` (or `condensation.wall_film.rate_multiplier`), use a finer grid, or make sure that the feed is not far above saturation.

The hold-up does not cover a cold wall. With only the hold-up on, the model does not include water that would condense on a wall below the dew point. But the wall measure does not fire for it. When the wall is the coldest surface, also turn on the wall film. Only one component can condense. A second vapour whose condensation is not modelled is still examined with the measures above.

The check covers only the gas in the column. Gas that is dry at vacuum can condense after the vacuum pump compresses it. `sim.outlet_condensation(step, stream)` gives the dew point of a logged outlet stream and the vapour that a knock-out removes from it (refer to [Condensation after the column](mass-balance.md#condensation-after-the-column-outlet-lines-and-knock-out). *New in 0.19.*).

The reported measures `supersaturation_gas` and `supersaturation_wall` still cover all components, including the condensing one. `supersaturation_step_end` is the step-end measure of the condensing component (NaN when the deck models the condensation of no component).

### `LIQUID_HOLDUP`

!!! note "New in 0.19"
    The `LIQUID_HOLDUP` check, its switch `settings.warn_liquid_holdup` and the `liquid_holdup_ratio` and
    `liquid_volume_fraction` measures of `sim.run_health().cycles` are not in 0.18.

The [liquid hold-up on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up) became larger than the model can carry. The hold-up does not drain, does not take gas volume and does not block adsorption. Thus a large hold-up is outside the range of the model. The check runs only for a deck with the hold-up on. It uses two measures, over the logged times of the cycle and the packed cells:

- **(a)** $L / L_{max}$. $L_{max}$ is the leaf `condensation.holdup.max_holdup`. At 0 (auto, the default), it is the pore volume that the adsorbed phase does not fill, in each cell:
  $L_{max} = \max[(1 - \varepsilon_b)\,\varepsilon_p\,\rho_{L,sat}(T_s) - \rho_b\,q_c,\ 0]$.
- **(b)** the liquid volume fraction of the void of the bed, $L / \rho_{L,sat}(T_s) / \varepsilon_t$.

The warning fires when (a) goes above 1 or (b) goes above 0.01 (1 %). The 0.01 is a stated threshold, to be adjusted against measured in-bed condensation. The value is the measure that passed, (a) first. The message names the measure, the component, the cell and its height, the step and the time in the step. The measures of each cycle are `liquid_holdup_ratio` and `liquid_volume_fraction` in `sim.run_health().cycles` (NaN without a hold-up). A cell that holds less than $10^{-6}$ mol m⁻³ (the absolute tolerance of the unknown) counts as dry.

With the hold-up on, `SUPERSATURATION` examines the condensing component only on the gas at the end of each step (refer to [Components that condense](#components-that-condense)). `LIQUID_HOLDUP` covers the liquid itself.

Suspects: the water (or other vapour) content and the temperature of the feed and of `initial.y`, a cold bed, jacket or ambient, and `condensation.holdup.max_holdup`. What to do: decrease the vapour content of the feed, or increase the bed temperature. Do not use the results after the warning: they are outside the range of the model.

### `ENERGY_BALANCE`

!!! note "New in 0.19"
    The `ENERGY_BALANCE` check, its switch `settings.warn_energy_balance` and the `energy_balance_error`
    measure of `sim.run_health().cycles` are not in 0.18.

The measure is the [cycle energy balance](energy-balance.md#cycle-energy-balance) of the column, bed plus wall. The balance compares these terms:

- the enthalpy that the endpoints carried in and out.
- the heat that the column exchanged.
- the heats of adsorption and condensation released in the column.
- the change of the energy stored in the gas, the solid, the adsorbed phase, the wall and the liquid.

The check divides the balance by a scale (the gross terms). The solver solves the energy balances in temperature form, not as a conservative enthalpy balance. Thus this closure is not exact: it measures how far the discretised balances are from conserving energy. It decreases with the grid (first order) and is largest at steep temperature fronts. A closure that stays open as the run settles has one of two causes. The grid can be too coarse for the fronts of the deck. Or the closure does not see an energy source or sink (a model error).

The rule is the stuck rule of [`MASS_BALANCE_STUCK`](#mass_balance_stuck), with the threshold $10^{-2}$ on $|e|$. The stuck rule uses a window of 5 cycles, a state change of $10^{-3}$ or less and a decrease of less than 10 % in each cycle. The measure of each cycle is `energy_balance_error` in `sim.run_health().cycles`, the same value as the KPI field. The measure is NaN, and the check does not run, in these cases:

- without the KPI quadratures.
- in an isothermal run.
- for a deck with reactions.

Suspects: the grid (`layer[ID].cells`), the temperature fronts, energy sources, the jacket and the heat transfer models. What to do: run again with two times the cells. If the closure decreases by half, the error is numerical. If it does not, the error is in the model.

### `END_PRESSURE_NOT_REACHED`

!!! note "New in 0.20"
    The `END_PRESSURE_NOT_REACHED` check and its switch `settings.warn_end_pressure_not_reached` are not in
    0.19.

A step that [ends on a pressure](cycles.md#ending-a-step-on-a-pressure) ran to its maximum time (the step time), and its watched pressure did not get to the end pressure. The length of the step is then the maximum time, not the result that the deck asks for. The cycle time, the KPIs and the cyclic steady state then follow from that maximum time.

This check does not compare a measure with a fixed threshold. `value` is the watched pressure at the end of the step and `threshold` is the end pressure, both in Pa. The solver reports it as the step ends. Unlike the other codes, it keeps the *last* cycle that missed (not the largest value). Its message counts the step ends of the run that missed. If the run misses the target only in the first cycles, while the bed starts up, the warning names an early cycle.

Suspects: the maximum time of the step (`step[ID].time`), the end pressure and its direction (`step[ID].end_condition.pressure`, `.direction`), the boundary conditions of the step at the watched end. What to do: increase the maximum time, or set an end pressure that the step can get to.

## Thresholds

The thresholds come from the decks of the engine. At the time of the measurement, each of the 40 bundled example decks (which include the paper cases) ran as shipped, to its own cycle count or CSS stop. The measures were recorded after each cycle. The table gives the largest value that a deck reached, the deck, and the threshold. The margin is their ratio. The `SUPERSATURATION` threshold is physical (saturation itself) and does not come from the decks. Its row was measured on all 60 bundled example decks of that time. The table gives its margin all the same.

| Code | Value | Largest on the example decks | Threshold | Margin |
|---|---|---|---|---|
| `MOLE_FRACTION_SUM` | max $\lvert\sum y - 1\rvert$ over a cycle | $2.2 \times 10^{-5}$ (Perez2019_B) | $10^{-3}$ | 45 |
| `MASS_BALANCE_STUCK` | $\lvert e\rvert$ of a component, any cycle | $2.2 \times 10^{-4}$ (Perez2019_C1, an early cycle) | $2 \times 10^{-3}$ | 9 |
| | $\lvert e\rvert$ once the state change is $\le 10^{-3}$ | $2.3 \times 10^{-5}$ (Nguyen2023_Exp_IX) | $2 \times 10^{-3}$ | 87 |
| `STEP_RETRIES` | rejected attempts per accepted step, per cycle | 0.078 (Perez2019_B) | 0.25 | 3.2 |
| `REACTION_STIFF` | steps shorter than $10^{-4}$ s at a reacting cell, per cycle step | not recorded for each cycle. The decks with reactions (`Dolat2025_DFM_Cycle`, `Fernandez2015_LightOff`, `Fernandez2015_RFR_Dry`) do not fire it | 100 | |
| `SUPERSATURATION` | relative saturation $y_i P / p_{sat,i}(T)$, gas or wall | 0.49 (Illustrative_Humid_DAC_Breakthrough, water) | 1 | 2.0 |
| `LIQUID_HOLDUP` | $L / L_{max}$; liquid volume fraction of the void | $1.3 \times 10^{-3}$; $7.5 \times 10^{-4}$ (Illustrative_Humid_DAC_TVSA_Holdup, the only deck with a hold-up) | 1; 0.01 | 770; 13 |
| `ENERGY_BALANCE` | $\lvert e\rvert$ of the cycle energy balance once the state change is $\le 10^{-3}$ | $1.3 \times 10^{-3}$ (Vysyaraju2024_PSA_exp1) | $10^{-2}$ | 7.7 |
| `END_PRESSURE_NOT_REACHED` | a step that ends on a pressure gets to its maximum time | none (no example deck has an end condition) | the end pressure | |

The thresholds are the constants of `RunHealthThresholds` (`core/include/adsim/solver/run_health.h`).

Distribution over the decks (the largest value of each deck):

- $\lvert\sum y - 1\rvert$: below $10^{-10}$ for the breakthrough decks (Casas, Nguyen 2022, Streb, Ward 2022), $10^{-7}$ to $2.2 \times 10^{-5}$ for the cyclic decks (WENO at the default reltol).
- Cycle mole balance: $10^{-8}$ to $10^{-6}$ for most decks, up to a few $10^{-5}$ for the long Nguyen 2023 and Perez 2019 runs. A maximum of $2.2 \times 10^{-5}$ in the last cycle of a deck.
- Rejected attempts per accepted step: 0.012 to 0.078 (median approximately 0.03).
- Relative saturation (the larger of the gas and wall measures): 0.49 for the humid DAC breakthrough (1.15 % water at 293.15 K and 1 atm), the only deck with water at that time. Carbon dioxide, the only other component below its critical temperature in these decks, gets to a maximum of 0.20 (Streb2021_A5) and 0.17 (Casas 2012 at 15 bar). Most decks stay below 0.02.
- Liquid hold-up (*New in 0.19*): each deck without the hold-up is silent by construction (the measures are NaN). Illustrative_Humid_DAC_TVSA_Holdup, the only deck with a hold-up, condenses approximately 41 mol m⁻³ of bed near the feed end in its chilled adsorption step. Over its run to CSS, it gets to a maximum of $L/L_{max} = 1.3 \times 10^{-3}$ and a liquid volume fraction of $7.5 \times 10^{-4}$. These peak values are for the 20 cells of the deck, and they increase on a finer grid (76 mol m⁻³ on 80 cells). The 1 % volume threshold does not come from the decks. It is a stated limit, to be adjusted against measured in-bed condensation.
- Cycle energy balance (*New in 0.19*), on the 52 decks that the suites run to their own CSS or cycle count: $|e|$ is a maximum of $1.3 \times 10^{-3}$ once the state is settled (Vysyaraju2024_PSA_exp1, Ferre2026_NaYF $1.2 \times 10^{-3}$, WardPini2022_13X_PL003 $8.7 \times 10^{-4}$), and $10^{-5}$ to $2 \times 10^{-4}$ for most decks. Early cycles get to $1.4 \times 10^{-2}$ (WardPini2022_13X_PL003, first cycle), while the state still changes by more than 40 % in each cycle. The stuck rule does not count them. The decks with reactions (Dolat 2025, Fernández 2015) and the isothermal Illustrative_DAC_Breakthrough have no closure (NaN). The test `CycleEnergyBalanceDecks.ShortRunMatchesTheRegressionTable` keeps the second-cycle value of each shipped deck as a regression bound. An inert bed with a 50 K inlet step gives $3 \times 10^{-2}$ on 10 cells and $10^{-2}$ on 40.

The broken cases in `core/test/integration/test_run_health.cpp` are far past the thresholds:

- a manufactured CO2 sink in the component balance only (the sum moves away from 1).
- the same sink in the overall balance too (a leak: the balance stays open at a constant level).
- a nonlinear tolerance of $10^{-6}$ with a maximum of two Newton iterations in each step (0.59 rejected attempts per step on Perez2019_A).

A tight or loose `settings.reltol` alone does not fire `STEP_RETRIES`. From $10^{-15}$ to $10^{-1}$, IDA adapts its step and stays at or below 0.15. But at $10^{-2}$ and looser, the mole fractions no longer sum to 1, and `MOLE_FRACTION_SUM` fires.

Each example deck and paper case runs without a run-health warning. The test suite examines this for each deck that it regenerates (`core/test/fixtures/user_data_test.h`).
