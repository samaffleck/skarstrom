# Sorbent Degradation

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
sim.add_component("Oxygen")
-->

!!! note "New in 0.20"
    Degradation blocks can be edited: the registry paths `adsorbent[A].degradation[M].*` and `adsorbent[A].degradation.initial_activity[T]`, the `sim.edit` operations below and the deck view's `degradation` node.

A sorbent loses capacity as it ages: an amine oxidises, a zeolite is poisoned, a framework collapses. Skarstrom describes this with an **activity** $a \in [0, 1]$ (fresh = 1) that scales the equilibrium loading. Each adsorbent may carry a **degradation block**: a list of **mechanisms**, each a rate law that lowers the activity of one **target**, and the **initial activities** of the targets at the start of a run.

## The model

### Targets and the capacity factor

A target is the whole adsorbent (`"*"`) or one component that the adsorbent has an isotherm for. Component $i$ sees the capacity factor

$$
f_i = a_*\, a_i,
$$

the product of the activity of the whole adsorbent and the activity of the component. An activity that has no entry counts as 1. The factor multiplies the equilibrium loading $q^*_i$ in each cell, after the isotherm. Every isotherm kind is linear in its capacity parameters, so the factor is exact for each kind. With the IAST mixing rule the factor scales each pure isotherm (its loading and its spreading pressure) before the solve. With isotherm hysteresis it applies after the branch is chosen.

A run holds the activity constant. It comes from the adsorbent's initial activity, or per cell from a `CycleState` (its `activity` member) when a run starts from one. Later releases will add per-cycle results and lifetime runs, which change the activity between runs.

### Mechanisms

A mechanism lowers the activity of its target at the rate

$$
\frac{da}{dt} = -r(T, p, q)\, a^{n_a},
$$

with $n_a$ the **activity order** (`activity_order`, default 1) and $r$ a rate law in 1/s. Mechanisms with the same target add. The rate laws are the [reaction](reactions.md) rate laws without stoichiometry, evaluated at the solid temperature, the gas composition and pressure of the cell and the loadings of the cell on this adsorbent:

| Kind | Rate $r$ [1/s] |
|---|---|
| `power_law` | $r = A\, e^{-E/RT} \prod_i a_i^{n_i}$, with $a_i$ the partial pressure in bar (`partial_pressure`, the default basis) or the concentration in mol/m³ (`concentration`) |
| `lhhw` | the irreversible LHHW form: $r = A\, e^{-E/RT} \prod_i a_i^{n_i} / \prod_k \mathrm{DEN}_k^{m_k}$, $\mathrm{DEN}_k = 1 + \sum_j K_{kj}(T) \prod_i a_i^{e_{kji}}$ |
| `expression` | a formula of `T` [K], `P` [Pa], `c` [mol/m³], `p_<C>` [Pa], `c_<C>` [mol/m³], `y_<C>` [–], `q_<C>` (the loading of C on this adsorbent, mol/kg) and `a` (the activity of the target) |

The reversible power law cannot describe degradation and is not offered. An expression that names `a` must have the activity order 0, because the formula already holds the dependence on the activity. An expression does not bind `theta_<C>` or `theta_free`.

### Checks

The deck checks refuse a degradation block, on every adsorbent that a layer uses, when:

- a target or an order component is not a component of the deck (an order may not name an adsorbed species: use an expression with `q_<C>` for a loading);
- an initial activity is outside (0, 1] or cannot be evaluated;
- a pre-exponential factor is negative or not finite, or an activation energy is not finite;
- an activity order is negative or not finite;
- an `lhhw` rate is reversible, or the rate kind is not `power_law`, `lhhw` or `expression`;
- an expression cannot be evaluated, names a component that is not in the deck, or names `a` with a nonzero activity order.

## Worked case: oxidation of an amine sorbent

Snackers et al. (RSC Sustainability 2026, [doi:10.1039/d6su00583g](https://doi.org/10.1039/d6su00583g)) fit the oxidative degradation of a supported amine sorbent to a first-order law in O₂ and in the activity, with $A = 1364.97$ 1/s at 21 % O₂ and 1.01325 bar and $E = 61.5$ kJ/mol. Per bar of O₂ the pre-exponential factor is

$$
A = \frac{1364.97}{0.21 \times 1.01325} = 6414.86 \ \text{s}^{-1}\,\text{bar}^{-1}.
$$

At 85 °C in air at 1 atm ($p_{\mathrm{O_2}} = 0.2128$ bar) and $a = 1$ the rate is $1.4648 \times 10^{-6}$ 1/s, so the CO₂ capacity falls by about 12 % a day at that state.

## Editing a degradation block

The adsorbent object gives the short form. `add_degradation` makes the mechanism and sets its values (numbers in SI units, pint quantities or expression text) in one call:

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
| `add_degradation(name, target="*", kind="power_law", *, pre_exp_factor, activation_energy, orders, activity_order, basis, expression)` | A new mechanism with these values; returns its ID. |
| `remove_degradation(m)`, `rename_degradation(m, name)`, `set_degradation_kind(m, kind)`, `set_degradation_target(m, target)` | As the `sim.edit` operations below. |
| `set_degradation_order(m, component, order)` | Add or set an order; `None` erases it. |
| `set_initial_activity(target, a)`, `remove_initial_activity(target)` | The initial activity: a number, a quantity or an expression. |
| `degradation` | The block's values: `degradation.mechanisms[name]` (`basis`, `activity_order`, `rate.pre_exp_factor`, `rate.order[C]`, ...) and `degradation.initial_activity[target]`, readable and assignable. `degradation.describe()` lists the mechanisms (`id`, `name`, `target`, `kind`, `basis`). |

The structure of a block (which mechanisms exist, their names, targets, rate kinds, the components their orders name, the LHHW denominators and terms, and which targets have an initial activity) is changed with the edit operations of `sim.edit`. Each one is a cascade of the engine (`adsim/objects/deck_edit.h`): a refused edit raises `ValueError` with the reason and changes nothing. The values are then set through the [parameter registry](python.md#parameter-paths), as for every other value.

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
| `add_degradation(ads, name="", target="*", kind="power_law")` | A new mechanism at its defaults ($A = 1$, $E = 0$, no orders, $n_a = 1$, partial-pressure basis); returns its ID. A name the adsorbent has is made unique. |
| `remove_degradation(ads, m)`, `rename_degradation(ads, m, name)` | Remove or rename a mechanism (`m` is its ID or name). The other mechanisms keep their IDs. |
| `set_degradation_kind(ads, m, kind)` | A new rate law (`power_law`, `lhhw`, `expression`). The values the two kinds share (the Arrhenius constants, the orders) are kept. |
| `set_degradation_target(ads, m, target)` | `"*"` or a component that the adsorbent has an isotherm for. |
| `set_degradation_order(ads, m, component, order)`, `remove_degradation_order(ads, m, component)` | Add, set or erase the order of a gas component. A gas the deck does not have is accepted as named (a library mechanism may name one), and the deck checks report it. An expression rate has no orders. |
| `add_degradation_denominator`, `remove_degradation_denominator`, `add_degradation_adsorption_term`, `remove_degradation_adsorption_term` | The LHHW structure, numbered from 1 as in the paths (as for [reactions](reactions.md)). |
| `set_initial_activity(ads, target, a)`, `remove_initial_activity(ads, target)` | The activity of a target at the start of a run, in (0, 1]. A target without an entry is fresh. |
| `degradation_mechanisms(ads)` | The mechanisms: `id`, `name`, `target`, `kind`, `basis`. |

The rate kinds are also listed by `skarstrom.build_kinds()["degradation_rate"]`.

```python
sim.edit.set_degradation_kind("13X", "Oxidative", "expression")
sim["adsorbent[13X].degradation[Oxidative].rate.expression"] = "1e-6 * y_Oxygen"
sim.edit.set_degradation_kind("13X", "Oxidative", "power_law")
sim.edit.remove_initial_activity("13X", "CarbonDioxide")
sim.edit.remove_degradation("13X", "Oxidative")
```

### Registry paths

The values have the category `degradation` and the subcategory "*layer*, *adsorbent*, *mechanism*". The paths use the IDs; the aliases use the names (`adsorbent[13X].degradation[Oxidative].rate.activation_energy`).

| Path (`adsorbent[A].degradation[M].` + ...) | Description | Unit | Tunable |
|---|---|---|---|
| `basis` | `partial_pressure` or `concentration` | – | no |
| `activity_order` | $n_a$ | – | no |
| `rate.pre_exp_factor` | $A$ | 1/(s·activity$^{\sum n_i}$), not unit-checked | yes |
| `rate.activation_energy` | $E$ | J/mol | yes |
| `rate.order[C]` | $n_i$ | – | no |
| `rate.denominator[k].exponent`, `rate.denominator[k].adsorption[j].pre_exp_factor`, `.energy`, `.exponent[C]` | LHHW denominators (`lhhw` only) | as for reactions | no |
| `rate.expression` | the formula (`expression` only) | 1/s | no |

The initial activities are `adsorbent[A].degradation.initial_activity[T]` (–, 0 to 1), with `T` either `*` or a component. An adsorbent without a degradation block lists no degradation path, and its deck view has no `degradation` node.

### In the deck view

An adsorbent with a block has a `degradation` node in the [deck view](deck-view.md): `mechanisms` (each with `id`, `name`, `target`, `kind`, `basis`, `denominators` and `values`) and `initial_activity` (the values of the initial activities).

### In a deck

The block is stored on the adsorbent, and only when it is not empty, so a deck without degradation saves as before:

```json
"Degradation": {
  "Initial_Activity": [{"key": "CarbonDioxide", "value": {"Value": 0.9, "Expression": "0.9"}}],
  "Mechanisms": [{"ID": 1, "Name": "Oxidative", "Target": "CarbonDioxide", "Basis": 0,
                  "Activity_Order": {"Value": 1.0, "Expression": "1"},
                  "Rate": {"polymorphic_name": "adsim::PowerLawRate", "...": "..."}}]
}
```

A deck with a degradation block cannot be loaded by an engine older than 0.20.

## Lifetime runs

!!! note "New in 0.20"
    Lifetime runs: `sim.run_lifetime()`, `skarstrom lifetime`, the `lifetime.*` registry paths and the deck's `Lifetime` block.

A run holds the activity constant, so one run tells you what a cycle consumes (the per-cycle loss of [Performance Metrics](performance-metrics.md)) but not how the plant ages. A **lifetime run** advances the activity over the plant life, many cycles at a time, re-solves the cyclic steady state (CSS) warm after each update, and replaces the sorbent on a rule.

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

The run alternates between a CSS at a fixed activity and an **epoch** of $\Delta N$ cycles over which the activity moves:

1. Solve the CSS at the current activity $a_j$ (cell $j$), warm from the last state. The per-cycle result gives each cell's loss $L_{j,m}$ over one cycle for each mechanism $m$.
2. With $C_{j,m} = L_{j,m} / a_j^{n_m}$, integrate $da_j/dN = -\sum_m C_{j,m}\, a_j^{n_m}$ over $\Delta N$ cycles at that CSS: exactly for one order ($a \leftarrow a\, e^{-C \Delta N}$ for $n = 1$, the closed form otherwise), by RK4 when the mechanisms of a target have different orders. Then a cell's loss is split between the mechanisms by their bed-mean shares. An `expression` mechanism that names `a` has no separable order: its loss is held constant over the epoch ($n = 0$).
3. $\Delta N$ is the largest number of cycles for which no cell's activity changes by more than `lifetime.max_activity_change` $\delta$. An epoch lasts at most `lifetime.max_epoch_years` of operation, and it ends on a replacement and on the horizon.
4. **Heun** (`lifetime.integrator` = `heun`, the default): advance with $C$ of the start, solve the CSS at the predicted activity, then advance again with the mean of the start and end coefficients. The difference between the two predictions is the error estimate; an epoch whose estimate exceeds $\delta/10$ is rejected and $\Delta N$ halved. **Explicit** (`explicit`): advance with $C$ of the start (one CSS solve per epoch; first order in $\Delta N$, Heun is second order).
5. The CSS at the end activity starts the next epoch.

Only **operating** time ages the sorbent: $t = N\, t_\mathrm{cycle} / (\text{operating days per year} \times 86400\ \text{s})$, with the cycle time of each CSS (pressure-ended steps can change it). The horizon is `cost.plant_life_years` of operation. Each CSS solve uses the deck's CSS settings and number of cycles as its limit; a solve that stops at that limit before the CSS is reported in `notes`.

### Replacement

One rule (`lifetime.replacement_rule`) applies to every adsorbent of the bed that has degradation mechanisms; an adsorbent without mechanisms is never replaced.

| Rule | Replace |
|---|---|
| `interval` (default) | every `cost.adsorbent_replacement_years` of operation |
| `threshold` | when the solid-mass-weighted bed-mean activity of any target falls below `lifetime.capacity_threshold`; the epoch is shortened to end at the predicted crossing |
| `none` | never |

A replacement resets the replaced adsorbents' activities to the fresh fill (the deck's initial activities) and re-solves the CSS warm. With the `interval` rule every life equals the first (to the CSS tolerance), so the later lives are copied from the first instead of simulated (`reuse_lives=False` simulates them all). The k-th replacement is at the cycle nearest to k × `cost.adsorbent_replacement_years`, so the schedule does not drift when the interval is not a whole number of cycles. A life can differ from the first by one cycle. A replacement at the horizon (within one cycle) is not one, and each replacement is counted in the year that contains it.

!!! note "Changed in 0.20"
    Before, the copied lives had the length of the first life (a whole number of cycles), so the k-th replacement drifted by k × (rounded life − interval), and the fill count and the lifetime cost had steps.

### Results

`sim.run_lifetime()` returns a `LifetimeResult`; the simulation keeps the results of the last CSS solve.

| Member | Content |
|---|---|
| `status`, `ok`, `message`, `notes` | `completed`, `failed` or `cancelled`, and what happened; `notes` lists the solves that stopped before the CSS and the [run-health](run-health.md) warnings of the solves (once per check) |
| `epochs` | per epoch: `t` (start, end) [years], `cycles`, `cycle_time` [s], `life`, `replacement_before`, `copied`, `activity` and `activity_end` per target (the cells of `cells`), `mean_activity`, `kpis` (the CSS KPIs at the start), `loss_per_cycle` (mean, by step, by mechanism, per cell), `start` / `end` per-cycle product and energy, and the diagnostics `error_estimate`, `rejections`, `css_solves`, `css_cycles`, `css_reached`, `wall_time_s` |
| `replacements` | per replacement: `t`, `life`, `mean_activity`, `min_mean_activity` |
| `kpis` | lifetime totals over the horizon (below) |
| `yearly` | DataFrame, one row per year of operation: `product_kg`, `electrical_J`, `thermal_J`, `cost`, `cost_per_kg_cumulative`, `cost_per_kg_cumulative_undiscounted` (first tracked component; `"<component>.<name>"` for each; see [Lifetime cost](#lifetime-cost)), `replacements`, `activity:<target>` (time-weighted bed mean). An epoch that crosses a year boundary is split pro rata. |
| `activity(target=None)` | DataFrame: activity per cell at each epoch boundary (index: years) |
| `epoch_table` | DataFrame, one row per epoch |
| `stats` | `lives_simulated`, `lives_copied`, `css_solves`, `css_cycles`, `rejected_epochs`, `wall_time_s` |
| `as_dict()`, `to_json(path)` | the results file (`{"lifetime": {...}}`, NaN as `null`) |

The lifetime KPIs are ratios of totals; the per-cycle product and energy of an epoch are the trapezoid of its start and end CSS:

| KPI | Unit | Definition |
|---|---|---|
| `productivity_life` | kg/(kg s) | product / (adsorbent mass × operating time) |
| `energy_per_kg_life` | J/kg | electrical energy (compressors and pumps) / product |
| `thermal_per_kg_life` | J/kg | heat supplied / product |
| `product_kg` | kg | product over the horizon (per column) |
| `sorbent_used_kg` | kg | the first fill plus the degrading adsorbents of every replacement |
| `replacements` | – | replacements within the horizon |
| `mean_capacity_at_replacement` | – | mean over the replacements of the lowest bed-mean activity of the fill taken out (`NaN` without one) |
| `cost_per_kg_life` | 1/kg (currency per kg) | discounted levelised cost over the plant life ([Lifetime cost](#lifetime-cost)) |
| `cost_per_kg_life_undiscounted` | 1/kg (currency per kg) | total cost / total product over the plant life |

The first four and the two costs are given for the first tracked component, and as `"<component>.<name>"` for each.

`run_lifetime(replacement=None, *, integrator=None, progress=None, log_level="low", on_message=None, fixed_cycles=0, reuse_lives=True, max_epochs=100000)`: `replacement` and `integrator` override the deck for this run; `fixed_cycles` gives every epoch that many cycles (1 is the coupled model with a one-cycle lag, for checks); `progress` is called with `{t_years, horizon_years, epochs, css_solves, fraction}` and returning `False` cancels, as does Ctrl-C.

The CLI `skarstrom lifetime deck.json [--replacement RULE] [--integrator heun|explicit] [--set PATH=VALUE] [--out FILE] [--json] [-q]` prints the KPIs (or a JSON summary) and writes the full result with `--out`. The exit code is 0 when the run completes, 1 when it fails and 130 when it is interrupted.

From C++: `adsim::RunLifetime(sim, options)` (blocking) or the stepping class `adsim::Lifetime` (`Start()`, `Advance(max_time_ms)`, `Stop()`, `ProgressPercent()`, `Result()`) for hosts that must yield; see `adsim/solver/lifetime.h`.

### Lifetime cost

!!! note "New in 0.20"
    The lifetime cost KPIs `cost_per_kg_life` and `cost_per_kg_life_undiscounted`, and the yearly columns `cost`, `cost_per_kg_cumulative` and `cost_per_kg_cumulative_undiscounted`.

The static levelised cost (LCOC, the cost estimator) takes the production of one cycle and charges the sorbent replacement as a flat `fill cost / cost.adsorbent_replacement_years` each year. A lifetime run knows more: the production falls as the sorbent ages, and the fills are bought at real replacement events. The lifetime cost uses the run's own schedule. For each plant year $y$ (years of operation; an epoch that crosses a year boundary is split pro rata), for each tracked component:

- $m_y$: the product of the plant in year $y$ (the `product_kg` column times `cost.vessel_count` × `cost.train_count`).
- $C_y$: the plant cost of year $y$ [currency]:
    - the annualised CAPEX (the total CAPEX, with the first fill, times the capital recovery factor over `cost.plant_life_years` at `cost.discount_rate`), the maintenance, overhead and labour, as in the static estimator;
    - the electricity for the year's electrical energy (`electrical_J`) at `cost.electricity_cost_per_kWh`; the heat supplied is not priced, as in the static estimator;
    - the fills bought in year $y$: the fill cost of the replaced adsorbents for each replacement event in that year. The run replaces only adsorbents with degradation mechanisms (none with the `none` rule). An adsorbent without mechanisms keeps the static charge `fill cost / cost.adsorbent_replacement_years` per year.

A partial last year pays the yearly charges in proportion to its operating time. With $d_y = (1 + i)^{-y}$, $i$ = `cost.discount_rate` (end-of-year discounting):

$$
\text{cost\_per\_kg\_life} = \frac{\sum_y C_y\, d_y}{\sum_y m_y\, d_y}, \qquad
\text{cost\_per\_kg\_life\_undiscounted} = \frac{\sum_y C_y}{\sum_y m_y}
$$

The first is the discounted levelised cost. The second is the cumulative-average cost of the whole life, total cost over total product. The yearly table gives `cost` ($C_y$), and the same two ratios over the years $1..y$: `cost_per_kg_cumulative` (discounted) and `cost_per_kg_cumulative_undiscounted`. Plot them against the year for the cumulative-average cost. The last values of the series are the two KPIs. A ratio is `NaN` while the cumulative product is zero.

With no degradation (constant production) both KPIs equal the static LCOC. Degradation makes the lifetime cost higher than a static estimate at the fresh sorbent's production. Snackers et al. (RSC Sustainability, 2026, [doi:10.1039/d6su00583g](https://doi.org/10.1039/d6su00583g)) show this for a direct-air-capture TVSA with oxidative degradation of an amine sorbent: a cost estimate that ignored the degradation was 50 % too low, and an optimisation that included the degradation lowered the cumulative-average cost by 11 %.

```python
sim["cost.plant_life_years"] = 2
life = sim.run_lifetime()
print(life.kpis["cost_per_kg_life"], life.kpis["cost_per_kg_life_undiscounted"])   # currency per kg
print(life.yearly[["product_kg", "cost", "cost_per_kg_cumulative", "replacements"]])
```

In the results file (`--out`), the yearly columns are `yearly.cost`, `yearly.cost_per_kg_cumulative` and `yearly.cost_per_kg_cumulative_undiscounted` (per component), and the KPIs are `kpis.cost_per_kg_life` and `kpis.cost_per_kg_life_undiscounted`. In C++, the columns are in `LifetimeYearly`, and `CostEstimator::CalculateLifetimeCostBasis` gives the yearly charges.

### Settings

| Path | Default | Description |
|---|---|---|
| `lifetime.replacement_rule` | `interval` (0) | `interval` (0), `threshold` (1) or `none` (2) |
| `lifetime.capacity_threshold` | 0.7 | threshold rule: the bed-mean activity at which the sorbent is replaced |
| `lifetime.max_activity_change` | 0.02 | $\delta$: the largest change of any cell's activity over one epoch |
| `lifetime.max_epoch_years` | 0.5 | the longest epoch, in years of operation (the resolution of the yearly table) |
| `lifetime.integrator` | `heun` (1) | `explicit` (0) or `heun` (1) |
| `cost.plant_life_years` | 25 | the horizon [years of operation] |
| `cost.operating_days_per_year` | 330 | operating days per year |
| `cost.adsorbent_replacement_years` | 5 | interval rule: years between replacements |

The deck stores them in a `Lifetime` block, written only when a value differs from the default, so a deck without lifetime settings saves as before:

```json
"Lifetime": {"cereal_class_version": 0, "Replacement_Rule": 1, "Capacity_Threshold": 0.75,
             "Max_Activity_Change": 0.02, "Max_Epoch_Years": 0.5, "Integrator": 1}
```

A deck with a `Lifetime` block cannot be loaded by an engine older than 0.20.

## Worked example: cooling before air contact

!!! note "New in 0.20"
    The example deck `Illustrative_DAC_TVSA_Degradation` and its script `examples/illustrative_dac_tvsa_degradation.py`.

An amine sorbent oxidises fastest where hot sorbent meets oxygen. In a temperature-vacuum swing cycle for direct air capture (DAC) this happens when air is let back into the bed after desorption. Snackers et al. ([doi:10.1039/d6su00583g](https://doi.org/10.1039/d6su00583g)) show that the cooling end temperature, the bed temperature at which air is let in again, controls much of the loss. The example deck `Illustrative_DAC_TVSA_Degradation` shows this effect qualitatively. It is **not a reproduction** of the paper: the flow, the bed, the exchanger and the CO₂ rate constant are round numbers for the example, and the feed is dry.

The deck uses the library adsorbent Lewatit VP OC 1065 with its oxidative mechanism ([above](#worked-case-oxidation-of-an-amine-sorbent): first order in O₂ and in the CO₂ activity). The bed is 5 cm long with 10 cells, as in the paper. The cycle follows the paper's steps:

| Step | Time | Ends | Oxygen |
|---|---|---|---|
| Pressurisation | 1 min | bottom: dry air (21 % O₂, 400 ppm CO₂, N₂) to 1.01325 bar; top closed | the first air contact |
| Adsorption | 5.63 h | bottom: air at 0.05 m/s; top: 1.01325 bar | yes |
| Blowdown | 2 min | bottom: vacuum pump to 0.01 bar; top closed | no |
| Heating | 250 s | bottom: 0.01 bar (product); 100 °C medium in a jacket and an internal exchanger | no |
| Desorption | 4.84 h | as heating | no |
| Cooling | `(T_des - T_cool_end) / cool_rate + t_cool_hold` | both closed; the medium ramps from 100 °C to `T_cool_end` at `cool_rate` (0.02 K/s), then holds for `t_cool_hold` (5 min) | no |

Two differences from the paper:

- The engine has no step that ends on a temperature. The cooling step therefore ramps the medium down to the cooling end temperature, and its time is a formula of the deck variables. Thus a lower `T_cool_end` also costs cycle time.
- The paper lets air in directly at the start of adsorption. The bed is at 0.01 bar after cooling, so the deck adds a short pressurisation step with air before adsorption, as the other DAC TVSA examples do.

Set the cooling end temperature through its variable, then read the per-cycle result ([Performance Metrics](performance-metrics.md#sorbent-degradation-per-cycle)):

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

The lifetime run advances the activity over the plant life ([Lifetime runs](#lifetime-runs)). This run is 2.5 years of operation with a new fill every year:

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

The results at the CSS (5 cycles, about 1 s for each run) and of the lifetime runs above:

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

At 85 °C the oxidation peaks at the first air contact. The bed is then still at about 85 °C: the rate, 1.52 × 10⁻⁶ 1/s, is near the paper's 1.45 × 10⁻⁶ 1/s for a fresh sorbent at 85 °C. The bed is slightly hotter than 85 °C because it warms as it is pressurised and takes up CO₂. The feed cools the bed within about 15 minutes, and 40 % of the loss of the cycle falls in that short period (the paper reports about 40 % right after cooling). The rest is the slow oxidation at the feed temperature over the long adsorption step. That part does not change with the cooling end temperature.

At 47 °C the peak rate is an order of magnitude lower, and the loss per cycle falls by a third. The cost of the cooler cycle is a longer cooling step, 3.5 times the cooling duty, and 3 % less productivity with a fresh sorbent. The heat supplied does not change, because the long adsorption step brings the bed back to the feed temperature in both cases. Over the life, the cooler cycle keeps more capacity: at replacement the bed has 0.70 of its CO₂ capacity, against 0.57. Thus it makes 4 % more CO₂ per kg of sorbent for 6.5 % less heat per kg. `core/test/integration/test_dac_tvsa_degradation.cpp` checks these orderings.

### Cost and net CO₂ removal over the life

!!! note "New in 0.20"
    The cost and net-removal part of the worked example, and `with_economics()` and `--lifetime` in `examples/illustrative_dac_tvsa_degradation.py`.

A cooler air contact keeps the sorbent longer, but it costs cycle time and cooling. Does it make the captured CO₂ cheaper, and does it remove more CO₂ net of the emissions it causes? The [lifetime cost](#lifetime-cost) and the lifetime [net CO₂ removal cost](performance-metrics.md#emissions-and-net-co2-removal) (NCRC) answer this. The deck carries no sorbent price and no emission factors (the engine ships no factor values), so the example sets them. The values are those of Snackers et al. ([doi:10.1039/d6su00583g](https://doi.org/10.1039/d6su00583g), CC-BY 4.0) as [A worked set of factors](performance-metrics.md#a-worked-set-of-factors) cites them, where the paper gives them, and stated assumptions where it does not:

| Setting | Value | Source |
|---|---|---|
| `cost.adsorbent[1].cost_per_kg` | 7.42 per kg | paper (the path is listed for every adsorbent, unset until given: *New in 0.20*) |
| `cost.discount_rate` | 0.07 | paper |
| `cost.plant_life_years` | 20 | paper |
| `cost.electricity_cost_per_kWh` | 0.075 (75 per MWh) | paper |
| `emissions.electricity` | 0.2 kg CO₂e/kWh | paper |
| `emissions.adsorbent[1]` | 3.48 + 1.38 = 4.86 kg CO₂e/kg | paper (production + end of life) |
| `emissions.construction` | 6 kg CO₂e/t × 4 kt/year × 20 years = 480 t CO₂e | paper (the factor and the 4 kt/year plant) |
| `emissions.heat` | 0.2 / 2.5 = 0.08 kg CO₂e/kWh | assumption: a heat pump with a COP of 2.5 (the paper's main text gives no COP) |
| `emissions.cooling` | 0.2 / 10 = 0.02 kg CO₂e/kWh | assumption: a dry cooler whose fans use 1 kWh per 10 kWh removed |
| `cost.vessel_count` | 1 300 000 | assumption: the plant is copies of the 5 cm column, about 4 kt/year at 85 °C (3.1 kg per column per year) |
| `cost.adsorbent_replacement_years` | 1 | assumption: a new fill every year, as in the lifetime run above |
| `emissions.transport_storage` | unset (excluded) | the compression is not modelled |

The other cost data (the vessels, a compressor and a vacuum pump, labour) are the deck's round numbers. The lifetime cost does not price the heat ([Lifetime cost](#lifetime-cost)), but the NCRC counts its emissions. The currency is the deck's; with the paper's prices read it as €.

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
| `cost_per_kg_life` (discounted) | 1.964 per kg | 1.898 per kg (−3.4 %) |
| `cost_per_kg_life_undiscounted` | 1.981 per kg | 1.908 per kg (−3.7 %) |
| `net_removal_efficiency_life` | 0.477 | 0.474 |
| `ncrc_life` (discounted) | 4.18 per kg | 4.09 per kg (−2.2 %) |
| `ncrc_life_undiscounted` | 4.15 per kg | 4.02 per kg (−3.2 %) |

| Year | 1 | 2 | 5 | 6 | 10 | 15 | 20 |
|---|---|---|---|---|---|---|---|
| `cost_per_kg_cumulative`, 85 °C | 1.58 | 1.78 | 1.91 | 1.92 | 1.95 | 1.96 | 1.96 |
| `cost_per_kg_cumulative`, 47 °C | 1.50 | 1.70 | 1.82 | 1.89 | 1.89 | 1.90 | 1.90 |
| `ncrc_cumulative_undiscounted`, 85 °C | 4.35 | 4.24 | 4.18 | 4.17 | 4.16 | 4.16 | 4.15 |
| `ncrc_cumulative_undiscounted`, 47 °C | 3.97 | 3.91 | 3.89 | 4.44 | 4.19 | 4.08 | 4.02 |

With a fresh sorbent, the static view, the hot cycle removes CO₂ more cheaply: its cycle is shorter, it needs less cooling, and its net removal efficiency is higher. Over the life the order turns. The cooler cycle keeps more capacity ([above](#worked-example-cooling-before-air-contact)), so the same plant and the same fills capture 5 % more CO₂. It is 3–4 % cheaper per kg captured and 2–3 % cheaper per kg removed. The net removal efficiency over the life is almost the same in the two cases: the cooler cycle's extra cooling emissions cancel the gain of its slower sorbent use per kg. Over the life about half of the CO₂ captured is lost to emissions: the yearly fills (about 0.28 kg CO₂e per kg captured, as this cycle captures only about 18 kg of CO₂ per kg of sorbent each year), the heat (about 0.17 kg/kg) and the vacuum pump (about 0.05 kg/kg). The cumulative cost rises with the years because the sorbent ages, from a first year with a fresh fill and no purchase. The cumulative NCRC falls because the year-0 emissions (the plant and the first fill) are spread over more product.

The 47 °C run buys one fill more than the 85 °C run (20 against 19). Its lives are a whole number of cycles, slightly shorter than a year, so the replacements drift earlier and the last one starts 2 days before the end of the horizon. The same drift puts two replacements in year 6, which is the jump of its cumulative NCRC. The extra fill counts against the cooler cycle (about 1 % of its undiscounted cost and 3 % of its net removal), so the order holds. `DacTvsaDegradationSlow.CoolerCycleRemovesCo2MoreCheaplyOverTheLife` in `core/test/integration/test_dac_tvsa_degradation.cpp` checks these orderings.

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

The slow test `core/test/integration/test_dac_tvsa_lifetime_optimisation.cpp` does this search for `cost_per_kg_life` on the deck with a shorter life (2.5 years, a fill each year at 50 per kg, one column). With ageing, the optimum is 56.5 °C. Without ageing (the mechanism's pre-exponential factor set to 0), it is 89.5 °C, the hot bound: then only the cycle time counts. The search above gives the same picture for the NCRC over 20 years: 65 °C with ageing (3.88 per kg in 8 runs) and the hot bound without (2.76 per kg). Its objective has steps of a few per cent where the number of fills in the horizon changes (19 or 20, the drift above), so read the position of the optimum as a range, about 50–70 °C, not a point.

Snackers et al. found a degradation-aware optimum of 46.8 °C, and the optimisation that included the degradation lowered the cumulative-average cost by 11 %. The direction is the same here: ageing moves the best cooling end temperature well below the hot end. The numbers are not comparable. The process model differs (no humidity, a round-number exchanger and rate constant, a dry-air pressurisation step), and the deck's cost model is not the paper's (no priced heat or cooling, round-number equipment). The comparison is qualitative.
