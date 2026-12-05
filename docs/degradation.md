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
