# Sorbent Degradation

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
sim.add_component("Oxygen")
-->

This page describes the ageing of a sorbent. It gives the activity model, the degradation mechanisms, their checks and how to edit them. It also gives the lifetime run, which advances the activity over the plant life. Read [Isotherms](isotherms.md) and [Reactions](reactions.md) first: the degradation rate laws are the reaction rate laws. The per-cycle loss of one run is in [Performance Metrics](performance-metrics.md#sorbent-degradation-per-cycle).

!!! note "New in 0.20"
    Degradation blocks can be edited: the registry paths `adsorbent[A].degradation[M].*` and `adsorbent[A].degradation.initial_activity[T]`, the `sim.edit` operations below and the `degradation` node of the deck view.

A sorbent loses capacity as it ages. For example, an amine oxidises, a zeolite is poisoned, or a framework collapses. Skarstrom models this with an **activity** $a \in [0, 1]$ (fresh = 1). The activity scales the equilibrium loading. Each adsorbent can have a **degradation block** with two parts:

- a list of **mechanisms**: each mechanism is a rate law that decreases the activity of one **target**.
- the **initial activities** of the targets at the start of a run.

| Item | Source file |
|---|---|
| Degradation block, mechanisms, checks (`DegradationChecks`) | `core/include/adsim/objects/degradation.h` |
| Edit operations | `core/include/adsim/objects/deck_edit.h` |
| Lifetime runs (`RunLifetime`, `Lifetime`) | `core/include/adsim/solver/lifetime.h` |
| Lifetime settings (`LifetimeSettings`) | `core/include/adsim/objects/user_data.h` |

## The model

| Symbol | Description | Unit |
|---|---|---|
| $a$ | Activity of a target (fresh = 1) | – |
| $a_*$ | Activity of the whole adsorbent (target `"*"`) | – |
| $a_i$ | Activity of component $i$ (target $i$) | – |
| $f_i$ | Capacity factor of component $i$ | – |
| $q^*_i$ | Equilibrium loading of component $i$ | mol kg⁻¹ |
| $r$ | Rate of a mechanism | s⁻¹ |
| $n_a$ | Activity order of a mechanism (`activity_order`) | – |
| $A$, $E$ | Pre-exponential factor and activation energy | $A$: s⁻¹ (activity)$^{-\sum n_i}$, $E$: J mol⁻¹ |
| $n_i$ | Order of gas component $i$ | – |

### Targets and the capacity factor

A target is the whole adsorbent (`"*"`) or one component that has an isotherm on the adsorbent. Component $i$ sees the capacity factor

$$
f_i = a_*\, a_i,
$$

the product of the activity of the whole adsorbent and the activity of the component. An activity that has no entry counts as 1.

- The factor multiplies the equilibrium loading $q^*_i$ in each cell, after the isotherm.
- Each isotherm kind is linear in its capacity parameters. Thus the factor is exact for each kind.
- With the IAST mixing rule, the factor scales each pure isotherm (its loading and its spreading pressure) before the solve.
- With isotherm hysteresis, the factor applies after the engine selects the branch.

The activity is not an unknown of the solver: **a run holds the activity constant**. The activity comes from the initial activity of the adsorbent or, cell by cell, from a `CycleState` (its `activity` member) when a run starts from one. A [lifetime run](#lifetime-runs) changes the activity between runs.

### Mechanisms

A mechanism decreases the activity of its target at the rate

$$
\frac{da}{dt} = -r(T, p, q)\, a^{n_a},
$$

with $n_a$ the **activity order** (`activity_order`, default 1) and $r$ a rate law in s⁻¹. Mechanisms with the same target add.

The rate laws are the [reaction](reactions.md) rate laws without stoichiometry. The engine evaluates them at these conditions of the cell:

- the solid temperature.
- the gas composition and pressure.
- the loadings on this adsorbent.

| Kind | Rate $r$ [s⁻¹] |
|---|---|
| `power_law` | $r = A\, e^{-E/RT} \prod_i a_i^{n_i}$. $a_i$ is the partial pressure in bar (`partial_pressure`, the default basis) or the concentration in mol/m³ (`concentration`). |
| `lhhw` | The irreversible LHHW form: $r = A\, e^{-E/RT} \prod_i a_i^{n_i} / \prod_k \mathrm{DEN}_k^{m_k}$, $\mathrm{DEN}_k = 1 + \sum_j K_{kj}(T) \prod_i a_i^{e_{kji}}$ |
| `expression` | A formula of `T` [K], `P` [Pa], `c` [mol/m³], `p_<C>` [Pa], `c_<C>` [mol/m³], `y_<C>` [–], `q_<C>` (the loading of C on this adsorbent, mol/kg) and `a` (the activity of the target) |

Limits:

- The engine does not offer the reversible power law, because it cannot describe degradation.
- An expression that names `a` must have the activity order 0, because the formula already contains the dependence on the activity.
- An expression does not bind `theta_<C>` or `theta_free`.
- An order cannot name an adsorbed species (`"<C>*"`). For a loading, use an expression with `q_<C>`.

### Checks

`DegradationChecks` examines the degradation block of each adsorbent that a layer uses, at the start of a run. These items are **errors** (the run does not start):

- a target of a mechanism or of an initial activity that is not `"*"` and not a component of the deck.
- an initial activity outside (0, 1], or one that cannot be evaluated.
- a mechanism without a rate law.
- a pre-exponential factor that is negative, not finite, or cannot be evaluated.
- an activation energy that is not finite or cannot be evaluated.
- an activity order that is negative, not finite, or cannot be evaluated.
- an order for an adsorbed species.
- a **negative** order for a gas that is not a component of the deck.
- an `lhhw` rate that is reversible, or a rate kind that is not `power_law`, `lhhw` or `expression`.
- an expression that cannot be evaluated, that names a component that is not in the deck, or that names `a` with an activity order that is not 0.

A **positive** order for a gas that is not a component of the deck is a **warning**, not an error. The partial pressure of that gas is 0. Thus the rate is 0, the activity stays 1, and the mechanism has no effect in the deck. A library adsorbent can bring an oxygen order into a deck without oxygen in this way. Add the component to make the mechanism active.

## Worked case: oxidation of an amine sorbent

Snackers et al. (RSC Sustainability 2026, [doi:10.1039/d6su00583g](https://doi.org/10.1039/d6su00583g)) fit the oxidative degradation of a supported amine sorbent to a law that is first order in O₂ and first order in the activity. They give $A = 1364.97$ 1/s at 21 % O₂ and 1.01325 bar, and $E = 61.5$ kJ/mol. Per bar of O₂, the pre-exponential factor is

$$
A = \frac{1364.97}{0.21 \times 1.01325} = 6414.86 \ \text{s}^{-1}\,\text{bar}^{-1}.
$$

At 85 °C in air at 1 atm ($p_{\mathrm{O_2}} = 0.2128$ bar) and $a = 1$, the rate is $1.4648 \times 10^{-6}$ 1/s. At that state, the CO₂ capacity decreases by approximately 12 % in one day.

## Editing a degradation block

The adsorbent object gives the short form. `add_degradation` makes the mechanism and sets its values in one call. A value is a number in SI units, a pint quantity or an expression text.

```python
from skarstrom import ureg as u
ads = sim.adsorbents["13X"]
ads.add_degradation("Oxidative", target="CarbonDioxide", kind="power_law",
                    pre_exp_factor="1364.97 / (0.21 * 1.01325)",  # 1/(s bar)
                    activation_energy=61.5 * u.kJ / u.mol, orders={"Oxygen": 1})
ads.set_initial_activity("CarbonDioxide", 0.9)
print(ads.degradation.describe())
print(ads.degradation.mechanisms["Oxidative"].rate.pre_exp_factor, ads.degradation.initial_activity["CarbonDioxide"])
ads.remove_initial_activity("CarbonDioxide")
ads.remove_degradation("Oxidative")
```

| `Adsorbent` method | Effect |
|---|---|
| `add_degradation(name, target="*", kind="power_law", *, pre_exp_factor, activation_energy, orders, activity_order, basis, expression)` | Makes a mechanism with these values. Returns its ID. |
| `remove_degradation(m)`, `rename_degradation(m, name)`, `set_degradation_kind(m, kind)`, `set_degradation_target(m, target)` | The same as the `sim.edit` operations below. |
| `set_degradation_order(m, component, order)` | Adds or sets an order. `None` erases it. |
| `set_initial_activity(target, a)`, `remove_initial_activity(target)` | The initial activity: a number, a quantity or an expression. |
| `degradation` | The values of the block, which you can read and set: `degradation.mechanisms[name]` (`basis`, `activity_order`, `rate.pre_exp_factor`, `rate.order[C]`, ...) and `degradation.initial_activity[target]`. `degradation.describe()` lists the mechanisms (`id`, `name`, `target`, `kind`, `basis`). |

The edit operations of `sim.edit` change the structure of a block:

- which mechanisms exist, and their names, targets and rate kinds.
- the components that the orders name.
- the LHHW denominators and terms.
- which targets have an initial activity.

Each operation is a cascade of the engine (`adsim/objects/deck_edit.h`). A refused edit raises `ValueError` with the reason and changes nothing. Then set the values through the [parameter registry](python.md#parameter-paths), as for all other values.

```python
ads = sim.adsorbents["13X"]
m = sim.edit.add_degradation(ads, "Oxidative", target="CarbonDioxide", kind="power_law")
sim.edit.set_degradation_order(ads, m, "Oxygen", 1)
sim[f"adsorbent[{ads.id}].degradation[{m}].rate.pre_exp_factor"] = "1364.97 / (0.21 * 1.01325)"  # 1/(s bar)
sim["adsorbent[13X].degradation[Oxidative].rate.activation_energy"] = 61.5e3                     # J/mol
sim.edit.set_initial_activity(ads, "CarbonDioxide", 0.9)
print(sim.edit.degradation_mechanisms(ads))
print(sim.get("adsorbent[13X].degradation[Oxidative].rate.pre_exp_factor"))
```

| Operation | Effect |
|---|---|
| `add_degradation(ads, name="", target="*", kind="power_law")` | Makes a mechanism with the defaults ($A = 1$, $E = 0$, no orders, $n_a = 1$, partial-pressure basis). Returns its ID. If the adsorbent already has the name, the operation makes the name unique. |
| `remove_degradation(ads, m)`, `rename_degradation(ads, m, name)` | Removes or renames a mechanism. `m` is its ID or its name. The other mechanisms keep their IDs. |
| `set_degradation_kind(ads, m, kind)` | Sets a new rate law (`power_law`, `lhhw`, `expression`). The values that the two kinds share (the Arrhenius constants, the orders) stay. |
| `set_degradation_target(ads, m, target)` | Sets the target: `"*"`, or a component that has an isotherm on the adsorbent. |
| `set_degradation_order(ads, m, component, order)`, `remove_degradation_order(ads, m, component)` | Adds, sets or erases the order of a gas component. The operation accepts a gas that the deck does not have (a library mechanism can name one), and the deck checks report it. An expression rate has no orders. |
| `add_degradation_denominator`, `remove_degradation_denominator`, `add_degradation_adsorption_term`, `remove_degradation_adsorption_term` | The LHHW structure, numbered from 1 as in the paths (as for [reactions](reactions.md)). A mechanism keeps at least one denominator. |
| `set_initial_activity(ads, target, a)`, `remove_initial_activity(ads, target)` | The activity of a target at the start of a run, in (0, 1]. A target without an entry is fresh. |
| `degradation_mechanisms(ads)` | Lists the mechanisms: `id`, `name`, `target`, `kind`, `basis`. |

`skarstrom.build_kinds()["degradation_rate"]` also lists the rate kinds.

```python
sim.edit.set_degradation_kind("13X", "Oxidative", "expression")
sim["adsorbent[13X].degradation[Oxidative].rate.expression"] = "1e-6 * y_Oxygen"
sim.edit.set_degradation_kind("13X", "Oxidative", "power_law")
sim.edit.remove_initial_activity("13X", "CarbonDioxide")
sim.edit.remove_degradation("13X", "Oxidative")
```

### Registry paths

The values have the category `degradation` and the subcategory "*layer*, *adsorbent*, *mechanism*". The paths use the IDs. The aliases use the names (`adsorbent[13X].degradation[Oxidative].rate.activation_energy`).

| Path (`adsorbent[A].degradation[M].` + ...) | Symbol | Unit | Search range | Tunable |
|---|---|---|---|---|
| `basis` | `partial_pressure` or `concentration` | – | – | no |
| `activity_order` | $n_a$ | – | 0 to 3 | no |
| `rate.pre_exp_factor` | $A$ | 1/(s·activity$^{\sum n_i}$). The engine does not check this unit. | 0 to $10^{16}$ | yes |
| `rate.activation_energy` | $E$ | J/mol | 0 to $3 \times 10^5$ | yes |
| `rate.order[C]` | $n_i$ | – | −3 to 3 | no |
| `rate.denominator[k].exponent`, `rate.denominator[k].adsorption[j].pre_exp_factor`, `.energy`, `.exponent[C]` | The LHHW denominators (`lhhw` only) | as for reactions | as for reactions | no |
| `rate.expression` | The formula (`expression` only) | 1/s | – | no |

The initial activities are `adsorbent[A].degradation.initial_activity[T]` (unit –, range 0 to 1, not tunable). `T` is `*` or a component. An adsorbent without a degradation block has no degradation path, and its deck view has no `degradation` node.

### In the deck view

An adsorbent with a block has a `degradation` node in the [deck view](deck-view.md). The node has two parts:

- `mechanisms`: each with `id`, `name`, `target`, `kind`, `basis`, `denominators` and `values`.
- `initial_activity`: the values of the initial activities.

### In a deck

The deck stores the block on the adsorbent, and only when the block is not empty. Thus a deck without degradation saves as before:

```json
"Degradation": {
  "Initial_Activity": [{"key": "CarbonDioxide", "value": {"Value": 0.9, "Expression": "0.9"}}],
  "Mechanisms": [{"ID": 1, "Name": "Oxidative", "Target": "CarbonDioxide", "Basis": 0,
                  "Activity_Order": {"Value": 1.0, "Expression": "1"},
                  "Rate": {"polymorphic_name": "adsim::PowerLawRate", "...": "..."}}]
}
```

An engine older than 0.20 cannot load a deck with a degradation block.

## Lifetime runs

!!! note "New in 0.20"
    Lifetime runs: `sim.run_lifetime()`, `skarstrom lifetime`, the `lifetime.*` registry paths and the `Lifetime` block of the deck.

A run holds the activity constant. Thus one run tells you what one cycle consumes (the per-cycle loss in [Performance Metrics](performance-metrics.md#sorbent-degradation-per-cycle)), but not how the plant ages. A **lifetime run** does these three things:

1. It advances the activity over the plant life, many cycles at a time.
2. It solves the cyclic steady state (CSS) again after each update, with a warm start.
3. It replaces the sorbent on a rule.

```python
ads = sim.adsorbents["13X"]
ads.add_degradation("Ageing", target="CarbonDioxide", kind="power_law",
                    pre_exp_factor=2e-7, orders={"CarbonDioxide": 1})   # 1/(s bar)
sim["cost.plant_life_years"] = 1
sim["cost.adsorbent_replacement_years"] = 0.6
sim["lifetime.max_activity_change"] = 0.1
sim["cycle.number_of_cycles"] = 1               # a quick look: each CSS solve stops after one cycle
life = sim.run_lifetime()                       # the deck's rule; or replacement="threshold" / "none"
print(life.status, life.message)
print(life.kpis["productivity_life"], life.kpis["replacements"], life.kpis["sorbent_used_kg"])
print(life.epoch_table[["t_start", "t_end", "cycles", "activity:13X/CarbonDioxide"]])
print(life.yearly)                              # product, energy, replacements, mean activity per year
print(life.activity().iloc[:, :3])              # years x cell
life.to_json("life.json")
```

<!-- no-run: a placeholder deck name -->
```bash
skarstrom lifetime my_deck.json --replacement threshold --set lifetime.capacity_threshold=0.75 --out life.json
```

### How the activity advances

| Symbol | Description | Unit |
|---|---|---|
| $a_j$ | Activity of cell $j$ | – |
| $L_{j,m}$ | Loss of activity of cell $j$ over one cycle by mechanism $m$ | – |
| $n_m$ | Activity order of mechanism $m$ | – |
| $C_{j,m}$ | Loss coefficient per cycle, $L_{j,m} / a_j^{n_m}$ | – |
| $N$, $\Delta N$ | Number of operating cycles, and the cycles of one epoch | – |
| $\delta$ | `lifetime.max_activity_change` | – |

The run alternates between a CSS at a fixed activity and an **epoch** of $\Delta N$ cycles over which the activity changes:

1. Solve the CSS at the current activity $a_j$, warm from the last state. The per-cycle result gives the loss $L_{j,m}$ of each cell over one cycle for each mechanism $m$.
2. Calculate $C_{j,m} = L_{j,m} / a_j^{n_m}$. Integrate $da_j/dN = -\sum_m C_{j,m}\, a_j^{n_m}$ over $\Delta N$ cycles at that CSS:
    - for one order, exactly: $a \leftarrow a\, e^{-C \Delta N}$ for $n = 1$, the closed form for other orders.
    - when the mechanisms of a target have different orders, by RK4. Then the engine splits the loss of a cell between the mechanisms by their shares of the bed mean.
    - An `expression` mechanism that names `a` has no separable order. The engine holds its loss constant over the epoch ($n = 0$).
3. $\Delta N$ is the largest number of cycles for which no cell's activity changes by more than $\delta$. An epoch lasts at most `lifetime.max_epoch_years` of operation. An epoch also ends at a replacement and at the horizon.
4. Correct the step with the integrator (`lifetime.integrator`):
    - **Heun** (`heun`, the default): advance with $C$ of the start. Solve the CSS at the predicted activity. Then advance again with the mean of the start and end coefficients. The difference between the two predictions is the error estimate. If the estimate is more than $\delta/10$, the engine rejects the epoch and halves $\Delta N$. This method is second order in $\Delta N$.
    - **Explicit** (`explicit`): advance with $C$ of the start only. This method uses one CSS solve per epoch, and it is first order in $\Delta N$.
5. Use the CSS at the end activity to start the next epoch.

Only **operating** time ages the sorbent: $t = N\, t_\mathrm{cycle} / (\text{operating days per year} \times 86400\ \text{s})$. $t_\mathrm{cycle}$ is the cycle time of each CSS, because pressure-ended steps can change it. The horizon is `cost.plant_life_years` of operation. Each CSS solve uses the CSS settings of the deck and the number of cycles of the deck as its limit. If a solve stops at that limit before the CSS, `notes` gives it.

### Replacement

One rule (`lifetime.replacement_rule`) applies to each adsorbent of the bed that has degradation mechanisms. The engine never replaces an adsorbent without mechanisms.

| Rule | The engine replaces the sorbent |
|---|---|
| `interval` (default) | every `cost.adsorbent_replacement_years` of operation |
| `threshold` | when the bed-mean activity (weighted by solid mass) of a target decreases below `lifetime.capacity_threshold`. The engine shortens the epoch so that it ends at the predicted crossing. |
| `none` | never |

A replacement resets the activities of the replaced adsorbents to the fresh fill (the initial activities of the deck). Then the engine solves the CSS again with a warm start.

- With the `interval` rule, each life is equal to the first life (to the CSS tolerance). Thus the engine copies the later lives from the first life and does not simulate them. To simulate them all, use `reuse_lives=False`.
- The k-th replacement is at the cycle nearest to k × `cost.adsorbent_replacement_years`. Thus the schedule does not drift when the interval is not a whole number of cycles. A life can be one cycle different from the first life.
- A replacement at the horizon (within one cycle) does not count.
- The engine counts each replacement in the year that contains it.

!!! note "Changed in 0.20"
    Before, the copied lives had the length of the first life (a whole number of cycles). Thus the k-th replacement drifted by k × (rounded life − interval), and the fill count and the lifetime cost had steps.

### Results

`sim.run_lifetime()` returns a `LifetimeResult`. The simulation keeps the results of the last CSS solve.

| Member | Content |
|---|---|
| `status`, `ok`, `message`, `notes` | `status` is `completed`, `failed` or `cancelled`. `message` tells what occurred. `notes` lists the solves that stopped before the CSS and the [run-health](run-health.md) warnings of the solves (one time for each check). |
| `settings`, `targets`, `components`, `cells` | The lifetime settings as run, the degrading targets (`"<adsorbent label>/<target>"`), the tracked components, and the cells of each target |
| `epochs` | For each epoch: `t` (start, end) [years], `cycles`, `cycle_time` [s], `life`, `replacement_before`, `copied`, `activity` and `activity_end` for each target (on the cells of `cells`), `mean_activity`, `kpis` (the CSS KPIs at the start), `loss_per_cycle` (mean, by step, by mechanism, per cell), the per-cycle product and energy `start` and `end`, and the diagnostics `error_estimate`, `rejections`, `css_solves`, `css_cycles`, `css_reached`, `wall_time_s` |
| `replacements` | For each replacement: `t`, `life`, `mean_activity`, `min_mean_activity` |
| `kpis` | The lifetime totals over the horizon (below) |
| `yearly` | A DataFrame with one row for each year of operation (below). The engine splits an epoch that crosses a year boundary in proportion to time. |
| `emissions` | The emission factors that the net removal does not have, why the net removal is undefined, the excluded boundary terms, and the year-0 emission ([Emissions and net CO₂ removal](performance-metrics.md#emissions-and-net-co2-removal)) |
| `activity(target=None)` | A DataFrame: the activity of each cell at each epoch boundary (index: years) |
| `epoch_table` | A DataFrame with one row for each epoch |
| `stats` | `lives_simulated`, `lives_copied`, `css_solves`, `css_cycles`, `rejected_epochs`, `wall_time_s` |
| `as_dict()`, `to_json(path)` | The results file (`{"lifetime": {...}}`, NaN as `null`) |

The columns of `yearly`: `operating_years` (less than 1 in a partial last year), `product_kg`, `electrical_J`, `thermal_J`, `cooling_J`, `cost`, `cost_per_kg_cumulative`, `cost_per_kg_cumulative_undiscounted` ([Lifetime cost](#lifetime-cost)), `net_removal_kg`, `ncrc_cumulative`, `ncrc_cumulative_undiscounted` (net CO₂ removal, [Emissions and net CO₂ removal](performance-metrics.md#emissions-and-net-co2-removal)), `replacements`, and `activity:<target>` (the bed mean, weighted by time). The component columns are for the first tracked component, and `"<component>.<name>"` for each tracked component.

The lifetime KPIs are ratios of totals. The per-cycle product and energy of an epoch are the trapezoid of its start CSS and its end CSS.

| KPI | Unit | Definition |
|---|---|---|
| `productivity_life` | kg/(kg s) | product / (adsorbent mass × operating time) |
| `energy_per_kg_life` | J/kg | electrical energy (compressors and pumps) / product |
| `thermal_per_kg_life` | J/kg | heat supplied / product |
| `product_kg` | kg | product over the horizon (for one column) |
| `sorbent_used_kg` | kg | the first fill plus the degrading adsorbents of each replacement |
| `replacements` | – | replacements in the horizon |
| `mean_capacity_at_replacement` | – | mean over the replacements of the lowest bed-mean activity of the fill that the engine removes (`NaN` without a replacement) |
| `operating_years`, `cycles` | years, – | the horizon in operating years and in cycles |
| `cost_per_kg_life` | currency/kg | discounted levelised cost over the plant life ([Lifetime cost](#lifetime-cost)) |
| `cost_per_kg_life_undiscounted` | currency/kg | total cost / total product over the plant life |
| `net_removed_kg_life` | kg | net CO₂ removal over the life, year 0 included |
| `net_removal_efficiency_life` | – | `net_removed_kg_life` / product over the horizon |
| `ncrc_life` | currency/kg | discounted net CO₂ removal cost (NCRC) |
| `ncrc_life_undiscounted` | currency/kg | total cost / total net removal |

The first four KPIs, the two cost KPIs and the four net-removal KPIs are for the first tracked component, and `"<component>.<name>"` for each tracked component. The net-removal KPIs are defined for CarbonDioxide only, and they are NaN when an emission factor is missing ([Emissions and net CO₂ removal](performance-metrics.md#emissions-and-net-co2-removal)).

`run_lifetime(replacement=None, *, integrator=None, progress=None, log_level="low", on_message=None, fixed_cycles=0, reuse_lives=True, max_epochs=100000)`:

| Argument | Effect |
|---|---|
| `replacement`, `integrator` | Override the deck for this run |
| `fixed_cycles` | Gives each epoch this number of cycles. 1 is the coupled model with a lag of one cycle, for checks. |
| `reuse_lives` | Interval rule: copy the first life (default `True`) |
| `max_epochs` | The largest number of epochs |
| `progress` | A function that the engine calls with `{t_years, horizon_years, epochs, css_solves, fraction}`. Return `False` to cancel. Ctrl-C also cancels. |

The CLI is `skarstrom lifetime deck.json [--replacement RULE] [--integrator heun|explicit] [--set PATH=VALUE] [--out FILE] [--json] [--log low|medium|high] [-q]`. It prints the KPIs (or a JSON summary with `--json`), and `--out` writes the full result. The exit code is 0 when the run completes, 1 when it fails and 130 when it is interrupted.

From C++, use `adsim::RunLifetime(sim, options)` (blocking), or the stepping class `adsim::Lifetime` (`Start()`, `Advance(max_time_ms)`, `Stop()`, `ProgressPercent()`, `Result()`) for hosts that must yield. Refer to `adsim/solver/lifetime.h`.

### Lifetime cost

!!! note "New in 0.20"
    The lifetime cost KPIs `cost_per_kg_life` and `cost_per_kg_life_undiscounted`, and the yearly columns `cost`, `cost_per_kg_cumulative` and `cost_per_kg_cumulative_undiscounted`.

The static levelised cost (LCOC, the cost estimator) uses the production of one cycle. It charges the sorbent replacement as a flat `fill cost / cost.adsorbent_replacement_years` each year. A lifetime run has more data: the production decreases as the sorbent ages, and the plant buys the fills at the real replacement events. The lifetime cost uses the schedule of the run.

| Symbol | Description | Unit |
|---|---|---|
| $y$ | Plant year (years of operation) | – |
| $m_y$ | Product of the plant in year $y$: the `product_kg` column × `cost.vessel_count` × `cost.train_count` | kg |
| $C_y$ | Plant cost of year $y$ | currency |
| $i$ | `cost.discount_rate` | – |
| $d_y$ | Discount factor, $(1 + i)^{-y}$ (end-of-year discounting) | – |

The engine splits an epoch that crosses a year boundary in proportion to time. For each tracked component, $C_y$ has these parts:

- the annualised CAPEX: the total CAPEX, with the first fill, times the capital recovery factor over `cost.plant_life_years` at `cost.discount_rate`.
- the maintenance, overhead and labour, as in the static estimator.
- the electricity for the electrical energy of the year (`electrical_J`) at `cost.electricity_cost_per_kWh`. The cost does not include the heat supplied, as in the static estimator.
- the fills bought in year $y$: the fill cost of the replaced adsorbents for each replacement event in that year. The run replaces only adsorbents with degradation mechanisms (none with the `none` rule). An adsorbent without mechanisms keeps the static charge `fill cost / cost.adsorbent_replacement_years` per year.

A partial last year pays the yearly charges in proportion to its operating time.

$$
\text{cost\_per\_kg\_life} = \frac{\sum_y C_y\, d_y}{\sum_y m_y\, d_y}, \qquad
\text{cost\_per\_kg\_life\_undiscounted} = \frac{\sum_y C_y}{\sum_y m_y}
$$

- The first KPI is the discounted levelised cost.
- The second KPI is the cumulative-average cost of the whole life: total cost over total product.
- The yearly table gives `cost` ($C_y$) and the same two ratios over the years $1..y$: `cost_per_kg_cumulative` (discounted) and `cost_per_kg_cumulative_undiscounted`. Plot them against the year for the cumulative-average cost. The last values of the series are the two KPIs.
- A ratio is `NaN` while the cumulative product is zero.

With no degradation (constant production), the two KPIs are equal to the static LCOC. Degradation makes the lifetime cost higher than a static estimate at the production of the fresh sorbent. Snackers et al. (RSC Sustainability, 2026, [doi:10.1039/d6su00583g](https://doi.org/10.1039/d6su00583g)) show this for a direct-air-capture TVSA with oxidative degradation of an amine sorbent. A cost estimate that ignored the degradation was 50 % too low. An optimisation that included the degradation decreased the cumulative-average cost by 11 %.

```python
sim["cost.plant_life_years"] = 2
life = sim.run_lifetime()
print(life.kpis["cost_per_kg_life"], life.kpis["cost_per_kg_life_undiscounted"])   # currency per kg
print(life.yearly[["product_kg", "cost", "cost_per_kg_cumulative", "replacements"]])
```

In the results file (`--out`), the yearly columns are `yearly.cost`, `yearly.cost_per_kg_cumulative` and `yearly.cost_per_kg_cumulative_undiscounted` (for each component). The KPIs are `kpis.cost_per_kg_life` and `kpis.cost_per_kg_life_undiscounted`. In C++, the columns are in `LifetimeYearly`, and `CostEstimator::CalculateLifetimeCostBasis` gives the yearly charges.

### Settings

| Path | Default | Search range | Description |
|---|---|---|---|
| `lifetime.replacement_rule` | `interval` (0) | – | `interval` (0), `threshold` (1) or `none` (2) |
| `lifetime.capacity_threshold` | 0.7 | 0.3 to 0.95 | Threshold rule: the bed-mean activity at which the engine replaces the sorbent |
| `lifetime.max_activity_change` | 0.02 | 0.001 to 0.2 | $\delta$: the largest change of the activity of a cell over one epoch |
| `lifetime.max_epoch_years` | 0.5 | 0.01 to 5 | The longest epoch, in years of operation (the resolution of the yearly table) |
| `lifetime.integrator` | `heun` (1) | – | `explicit` (0) or `heun` (1) |
| `cost.plant_life_years` | 25 | – | The horizon [years of operation] |
| `cost.operating_days_per_year` | 330 | – | Operating days per year |
| `cost.adsorbent_replacement_years` | 5 | – | Interval rule: years between replacements |

The deck stores the `lifetime.*` settings in its `lifetime` section (deck file format version 2, [Deck File Format](deck-file-format.md)):

```json
"lifetime": {"replacement_rule": "threshold", "capacity_threshold": "0.75",
             "max_activity_change": "0.02", "max_epoch_years": "0.5", "integrator": "heun"}
```

A version 1 deck (saved before 0.25) stores them in a `Lifetime` block, written only when a value is different from the default. An engine older than 0.20 cannot load a version 1 deck with a `Lifetime` block.

## Worked example: cooling before air contact

!!! note "New in 0.20"
    The example deck `Illustrative_DAC_TVSA_Degradation` and its script `examples/illustrative_dac_tvsa_degradation.py`.

An amine sorbent oxidises fastest where hot sorbent touches oxygen. In a temperature-vacuum swing cycle for direct air capture (DAC), this occurs when air goes back into the bed after desorption. Snackers et al. ([doi:10.1039/d6su00583g](https://doi.org/10.1039/d6su00583g)) show that the cooling end temperature controls much of the loss. This is the bed temperature at which air goes into the bed again.

The example deck `Illustrative_DAC_TVSA_Degradation` shows this effect qualitatively. It is **not a reproduction** of the paper. The flow, the bed, the exchanger and the CO₂ rate constant are round numbers for the example, and the feed is dry.

The deck uses the library adsorbent Lewatit VP OC 1065 with its oxidative mechanism ([above](#worked-case-oxidation-of-an-amine-sorbent): first order in O₂ and in the CO₂ activity). The bed is 5 cm long with 10 cells, as in the paper. The cycle follows the steps of the paper:

| Step | Time | Ends | Oxygen |
|---|---|---|---|
| Pressurisation | 1 min | Bottom: dry air (21 % O₂, 400 ppm CO₂, N₂) to 1.01325 bar. Top: closed. | the first air contact |
| Adsorption | 5.63 h | Bottom: air at 0.05 m/s. Top: 1.01325 bar. | yes |
| Blowdown | 2 min | Bottom: vacuum pump to 0.01 bar. Top: closed. | no |
| Heating | 250 s | Bottom: 0.01 bar (product). A 100 °C medium in a jacket and an internal exchanger. | no |
| Desorption | 4.84 h | As heating | no |
| Cooling | `(T_des - T_cool_end) / cool_rate + t_cool_hold` | Both ends closed. The medium decreases from 100 °C to `T_cool_end` at `cool_rate` (0.02 K/s), then holds for `t_cool_hold` (5 min). | no |

Two differences from the paper:

- The engine has no step that ends at a temperature. Thus the cooling step decreases the medium temperature to the cooling end temperature, and its time is a formula of the deck variables. A lower `T_cool_end` thus also costs cycle time.
- The paper lets air in directly at the start of adsorption. The bed is at 0.01 bar after cooling. Thus the deck adds a short pressurisation step with air before adsorption, as the other DAC TVSA examples do.

Set the cooling end temperature through its variable. Then read the per-cycle result ([Performance Metrics](performance-metrics.md#sorbent-degradation-per-cycle)):

```python
import skarstrom
from skarstrom import ureg as u

rows = {}
for t_end in (85, 47):
    dac = skarstrom.examples.Illustrative_DAC_TVSA_Degradation.load()
    dac["variable[T_cool_end]"] = u.Quantity(t_end, "degC")
    result = dac.run()                      # to the CSS (5 cycles)
    print(result.status, result.healthy)
    d = dac.degradation()
    k = dac.kpis()[-1]
    rows[t_end] = (d.summary.mean_loss[0], d.summary.peak_rate[0], d.summary.peak_step_name[0],
                   k.productivity_mass, k.thermal_energy, k.cooling_duty)
    print(d.by_step[["step_name", "mean_loss", "share"]])
print(rows)
skarstrom.examples.Illustrative_DAC_TVSA_Degradation.copy_to("dac_tvsa.json")
```

The lifetime run advances the activity over the plant life ([Lifetime runs](#lifetime-runs)). This run is 2.5 years of operation with a new fill each year:

<!-- long: two lifetime runs (~25 s) -->
```python
for t_end in (85, 47):
    dac = skarstrom.examples.Illustrative_DAC_TVSA_Degradation.load()
    dac["variable[T_cool_end]"] = u.Quantity(t_end, "degC")
    dac["cost.plant_life_years"] = 2.5
    dac["cost.adsorbent_replacement_years"] = 1
    dac["lifetime.max_activity_change"] = 0.05
    life = dac.run_lifetime("interval")
    print(t_end, life.status, life.kpis["productivity_life"], life.kpis["thermal_per_kg_life"],
          life.kpis["mean_capacity_at_replacement"])
```

On the command line:

```bash
skarstrom examples run Illustrative_DAC_TVSA_Degradation --degradation -q
skarstrom examples run Illustrative_DAC_TVSA_Degradation --degradation -q --set "variable[T_cool_end]=47 [degC]"
```

<!-- long: a lifetime run (~20 s) -->
```bash
skarstrom lifetime dac_tvsa.json --replacement interval --set cost.plant_life_years=2.5 --set cost.adsorbent_replacement_years=1 --set lifetime.max_activity_change=0.05 -q
```

The results at the CSS (5 cycles, approximately 1 s for each run) and of the lifetime runs above:

| | 85 °C | 47 °C |
|---|---|---|
| Cooling step / cycle time | 1050 s / 10.88 h | 2950 s / 11.41 h |
| CO₂ capacity lost per cycle (bed mean) | 7.79 × 10⁻⁴ | 5.13 × 10⁻⁴ |
| Peak rate (the first minute of adsorption) | 1.52 × 10⁻⁶ 1/s | 1.35 × 10⁻⁷ 1/s |
| Share of the loss in the pressurisation step and the first 15 min of air | 40 % | 9 % |
| Productivity, fresh sorbent | 7.74 × 10⁻⁷ kg/(kg s) | 7.49 × 10⁻⁷ kg/(kg s) |
| Heat supplied / cooling duty | 6.71 / 1.01 MJ/kg | 6.64 / 3.52 MJ/kg |
| `productivity_life` (2.5 years, a new fill each year) | 6.30 × 10⁻⁷ kg/(kg s) | 6.54 × 10⁻⁷ kg/(kg s) |
| `thermal_per_kg_life` | 7.87 MJ/kg | 7.36 MJ/kg |
| `mean_capacity_at_replacement` | 0.57 | 0.70 |

At 85 °C, the oxidation is largest at the first air contact:

- The bed is then at approximately 85 °C. The rate, 1.52 × 10⁻⁶ 1/s, is near the value of the paper for a fresh sorbent at 85 °C (1.45 × 10⁻⁶ 1/s).
- The bed is slightly hotter than 85 °C, because it becomes warmer during pressurisation and CO₂ uptake.
- The feed cools the bed in approximately 15 minutes. 40 % of the loss of the cycle occurs in that short period. The paper reports approximately 40 % directly after cooling.
- The remainder is the slow oxidation at the feed temperature over the long adsorption step. That part does not change with the cooling end temperature.

At 47 °C, the peak rate is one order of magnitude lower, and the loss per cycle decreases by one third. The cooler cycle has these costs: a longer cooling step, 3.5 times the cooling duty, and 3 % less productivity with a fresh sorbent. The heat supplied does not change, because the long adsorption step brings the bed back to the feed temperature in the two cases.

Over the life, the cooler cycle keeps more capacity. At replacement, the bed has 0.70 of its CO₂ capacity, against 0.57. Thus the cooler cycle makes 4 % more CO₂ per kg of sorbent for 6.5 % less heat per kg. `core/test/integration/test_dac_tvsa_degradation.cpp` checks these orderings.

### Cost and net CO₂ removal over the life

!!! note "New in 0.20"
    The cost and net-removal part of the worked example, and `with_economics()` and `--lifetime` in `examples/illustrative_dac_tvsa_degradation.py`.

A cooler air contact keeps the sorbent longer, but it costs cycle time and cooling. Two questions follow. Does the cooler cycle make the captured CO₂ cheaper? Does it remove more CO₂ net of the emissions that it causes? The [lifetime cost](#lifetime-cost) and the lifetime [net CO₂ removal cost](performance-metrics.md#emissions-and-net-co2-removal) (NCRC) answer these questions.

The deck has no sorbent price and no emission factors (the engine supplies no factor values). Thus the example sets them. The values are those of Snackers et al. ([doi:10.1039/d6su00583g](https://doi.org/10.1039/d6su00583g), CC-BY 4.0), as [A worked set of factors](performance-metrics.md#a-worked-set-of-factors) cites them, where the paper gives them. Where the paper does not give a value, the table states the assumption.

| Setting | Value | Source |
|---|---|---|
| `cost.adsorbent[1].cost_per_kg` | 7.42 per kg | paper (the registry lists the path for each adsorbent, unset until you give it: *New in 0.20*) |
| `cost.discount_rate` | 0.07 | paper |
| `cost.plant_life_years` | 20 | paper |
| `cost.electricity_cost_per_kWh` | 0.075 (75 per MWh) | paper |
| `emissions.electricity` | 0.2 kg CO₂e/kWh | paper |
| `emissions.adsorbent[1]` | 3.48 + 1.38 = 4.86 kg CO₂e/kg | paper (production + end of life) |
| `emissions.construction` | 6 kg CO₂e/t × 4 kt/year × 20 years = 480 t CO₂e | paper (the factor and the 4 kt/year plant) |
| `emissions.heat` | 0.2 / 2.5 = 0.08 kg CO₂e/kWh | assumption: a heat pump with a COP of 2.5 (the main text of the paper gives no COP) |
| `emissions.cooling` | 0.2 / 10 = 0.02 kg CO₂e/kWh | assumption: a dry cooler whose fans use 1 kWh per 10 kWh removed |
| `cost.vessel_count` | 1 300 000 | assumption: the plant is copies of the 5 cm column, approximately 4 kt/year at 85 °C (3.1 kg per column per year) |
| `cost.adsorbent_replacement_years` | 1 | assumption: a new fill each year, as in the lifetime run above |
| `emissions.transport_storage` | unset (excluded) | the example does not model the compression |

The other cost data (the vessels, a compressor and a vacuum pump, labour) are the round numbers of the deck. The lifetime cost does not include a price for the heat ([Lifetime cost](#lifetime-cost)), but the NCRC counts its emissions. The currency is the currency of the deck. With the prices of the paper, read it as €.

The script does the same in `with_economics(sim)`, and `python examples/illustrative_dac_tvsa_degradation.py --lifetime` prints the numbers below.

<!-- long: two lifetime runs of 20 years (~30 s) -->
```python
def with_economics(sim):
    dac = skarstrom.Simulation(sim.to_json())       # a copy
    dac["cost.adsorbent[1].cost_per_kg"] = 7.42     # per kg
    dac.update({"cost.plant_life_years": 20, "cost.discount_rate": 0.07, "cost.electricity_cost_per_kWh": 0.075,
                "cost.adsorbent_replacement_years": 1, "cost.vessel_count": 1_300_000,
                "lifetime.max_activity_change": 0.05})
    dac.emissions.electricity = 0.2                 # kg CO2e/kWh
    dac.emissions.heat = 0.2 / 2.5                  # heat pump, COP 2.5 (assumed)
    dac.emissions.cooling = 0.2 / 10                # dry cooler, COP 10 (assumed)
    dac.emissions.construction = 6e-3 * 4e6 * 20    # kg CO2e: 6 kg/t, 4 kt/year, 20 years
    dac["emissions.adsorbent[1]"] = 3.48 + 1.38     # kg CO2e/kg sorbent
    return dac

lives = {}
for t_end in (85, 47):
    dac = with_economics(skarstrom.examples.Illustrative_DAC_TVSA_Degradation.load())
    dac["variable[T_cool_end]"] = u.Quantity(t_end, "degC")
    dac.run()
    k = dac.kpis()[-1]                              # the fresh sorbent (static rule: a fill a year)
    print(t_end, k.net_removal_efficiency, k.ncrc)
    lives[t_end] = life = dac.run_lifetime("interval")
    print(t_end, {n: life.kpis[n] for n in ("cost_per_kg_life", "cost_per_kg_life_undiscounted",
                                            "net_removal_efficiency_life", "ncrc_life", "ncrc_life_undiscounted")})
```

The cumulative series by year ([Lifetime cost](#lifetime-cost)):

<!-- long: uses the lifetime runs above -->
```python
import pandas as pd
print(pd.DataFrame({f"{t} C": life.yearly["ncrc_cumulative_undiscounted"] for t, life in lives.items()}))
```

| | 85 °C | 47 °C |
|---|---|---|
| Fresh sorbent: `net_removal_efficiency` / `ncrc` | 0.567 / 2.81 per kg | 0.547 / 3.01 per kg |
| `cost_per_kg_life` (discounted) | 1.964 per kg | 1.872 per kg (−4.7 %) |
| `cost_per_kg_life_undiscounted` | 1.981 per kg | 1.888 per kg (−4.7 %) |
| `net_removal_efficiency_life` | 0.477 | 0.488 |
| `ncrc_life` (discounted) | 4.18 per kg | 3.89 per kg (−6.9 %) |
| `ncrc_life_undiscounted` | 4.15 per kg | 3.87 per kg (−6.8 %) |

| Year | 1 | 2 | 5 | 6 | 10 | 15 | 20 |
|---|---|---|---|---|---|---|---|
| `cost_per_kg_cumulative`, 85 °C | 1.58 | 1.78 | 1.90 | 1.92 | 1.95 | 1.96 | 1.96 |
| `cost_per_kg_cumulative`, 47 °C | 1.50 | 1.70 | 1.82 | 1.83 | 1.85 | 1.87 | 1.87 |
| `ncrc_cumulative_undiscounted`, 85 °C | 4.35 | 4.23 | 4.18 | 4.17 | 4.16 | 4.16 | 4.15 |
| `ncrc_cumulative_undiscounted`, 47 °C | 3.97 | 3.91 | 3.89 | 3.88 | 3.88 | 3.87 | 3.87 |

With a fresh sorbent (the static view), the hot cycle removes CO₂ at a lower cost. Its cycle is shorter, it needs less cooling, and its net removal efficiency is higher.

Over the life, the order changes:

- The cooler cycle keeps more capacity ([above](#worked-example-cooling-before-air-contact)). Thus the same plant and the same fills capture 5 % more CO₂.
- The cooler cycle is 5 % cheaper per kg captured and 7 % cheaper per kg removed.
- The net removal efficiency over the life is a little higher for the cooler cycle (0.488 against 0.477). Its extra cooling emissions cancel most of the gain of its slower sorbent use per kg.
- Over the life, emissions use approximately half of the CO₂ captured: the yearly fills (approximately 0.28 kg CO₂e per kg captured, because this cycle captures only approximately 18 kg of CO₂ per kg of sorbent each year), the heat (approximately 0.17 kg/kg) and the vacuum pump (approximately 0.05 kg/kg).
- The cumulative cost increases with the years, because the sorbent ages. The first year has a fresh fill and no purchase.
- The cumulative NCRC decreases, because the year-0 emissions (the plant and the first fill) are spread over more product.

The two runs buy 19 replacements, one in each of the years 2 to 20. The first life of the 47 °C run is a whole number of cycles, 0.999718 years. But the engine puts each replacement at the cycle nearest to each year. Thus the schedule does not drift and no year has two replacements. `DacTvsaDegradationSlow.CoolerCycleRemovesCo2MoreCheaplyOverTheLife` in `core/test/integration/test_dac_tvsa_degradation.cpp` checks these orderings.

#### The degradation-aware optimum

A lifetime KPI can be the objective of the optimiser ([Lifetime objectives](parameterisation.md#lifetime-objectives)). This search finds the cooling end temperature with the lowest lifetime NCRC:

<!-- long: eight lifetime runs of 20 years (~2 min) -->
```python
from skarstrom import optimisation as opt

dac = with_economics(skarstrom.examples.Illustrative_DAC_TVSA_Degradation.load())
result = opt.optimise(dac, {"variable[T_cool_end]": (313.15, 363.15)},   # 40-90 C, in K
                      objectives=[opt.minimise("CarbonDioxide", "ncrc_life")],
                      lifetime={"replacement": "interval"}, evaluations=8)
print(result.x, result.cost)
```

The slow test `core/test/integration/test_dac_tvsa_lifetime_optimisation.cpp` does this search for `cost_per_kg_life` on the deck with a shorter life (2.5 years, a fill each year at 50 per kg, one column).

- With ageing, the optimum is 56.5 °C.
- Without ageing (the pre-exponential factor of the mechanism set to 0), the optimum is 89.5 °C, the hot bound. Then only the cycle time counts.

The search above gives the same result for the NCRC over 20 years: 65 °C with ageing (3.88 per kg in 8 runs), and the hot bound without ageing (2.76 per kg). Its objective has steps of a few per cent where the number of fills in the horizon changes (19 or 20, the drift above). Thus read the position of the optimum as a range, approximately 50–70 °C, not as a point.

Snackers et al. found a degradation-aware optimum of 46.8 °C. Their optimisation that included the degradation decreased the cumulative-average cost by 11 %. The direction is the same here: ageing moves the best cooling end temperature well below the hot end. The numbers are not comparable:

- The process model is different: no humidity, a round-number exchanger and rate constant, and a pressurisation step with dry air.
- The cost model of the deck is not the cost model of the paper: no price for heat or cooling, and round-number equipment.

The comparison is qualitative.
