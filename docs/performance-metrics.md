# Performance Metrics

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
sim.run()
-->

Skarstrom computes the standard PSA/TSA key performance indicators (KPIs) — purity, recovery, productivity, specific electrical energy, and production rate — for a chosen product component over a chosen cycle. These are what you use to compare designs and to drive the [parametric study](parameterisation.md) and the [optimiser](parameterisation.md).

> KPIs are only meaningful at [cyclic steady state](cyclic-steady-state.md). Evaluate them on a converged cycle.

## Configuring KPIs

Before KPIs can be computed, the solver needs to know where fresh feed enters and where product is collected. This is the deck's **KPI configuration**, stored with the cycle:

1. Tick the component (for example *CarbonDioxide*) to **track** it. Only tracked components appear in the results.
2. The table lists every **endpoint** of every step: each stream of a Flow boundary, and each Pressure boundary, with the end of the column it sits on (Top or Bottom). Closed boundaries have no endpoints. Tick **Feed** and/or **Product** on each.

- **Feed** endpoints count the moles of the component that *enter* the bed through them.
- **Product** endpoints count the **net** moles that *leave* the bed through them: gas leaving counts positive, gas entering counts negative.
- **Recycle** endpoints are inlets that return product to the bed, such as a purge or a [light-product pressurisation](light-product-pressurization.md) inlet fed from the product. They count the moles of the component that *enter* the bed through them.

**Recycled product.** Recycled gas is product the process uses itself, so it is subtracted from the product for recovery, productivity, production rate and specific energy: a *net* recovery, $(\text{product} - \text{recycled})/\text{feed}$. Purity is the purity of the gas collected at the product endpoints and does not depend on the recycle. In Python, pass the recycle endpoints to `sim.kpi.track(..., recycle=[...])`; in a deck they are the `Recycle_Endpoints` of the KPI configuration. The browser interface does not show the recycle role yet.

Do not tick a recycle inlet as **Product** as well: the signed sum would subtract it from the purity too, and when more gas is recycled than collected the "purity" becomes undefined (shown as —) or exceeds 100 %.

## The metrics

For a product component, integrating the molar fluxes over the relevant steps of a cycle gives:

**Purity** — the fraction of the collected product that is the product component:

$$
\text{Purity} = \frac{n_{\text{product component, out}}}{n_{\text{total, out}}}
$$

**Recovery** — the net product component collected as a fraction of that component fed:

$$
\text{Recovery} = \frac{n_{\text{product, out}} - n_{\text{product, recycled}}}{n_{\text{product, fed}}}
$$

where the recycled term is the product component entering through the recycle endpoints. Recovery can be negative if more product is recycled than is collected, and above 100 % if the product endpoints include gas that was not counted as feed.

**Productivity (mass)** — net product mass produced per unit mass of adsorbent per unit time:

$$
\text{Productivity}_{\text{mass}} = \frac{n_{\text{product}}\thinspace M}{t_{\text{cycle}}\thickspace m_{\text{adsorbent}}} \quad \left[\frac{\text{kg}}{\text{kg}\cdot\text{s}}\right]
$$

**Productivity (volume)** — the same but per unit volume of packed bed (its cells, without the ghost cells or void end cells):

$$
\text{Productivity}_{\text{vol}} = \frac{n_{\text{product}}\thinspace M}{t_{\text{cycle}}\thickspace V_{\text{bed}}} \quad \left[\frac{\text{kg}}{\text{m}^3\cdot\text{s}}\right]
$$

**Electrical Energy** (`electrical_energy`, also `energy_consumption`) — the specific electrical energy: total compressor and vacuum-pump work over the cycle per unit mass of net product:

$$
\text{Electrical Energy} = \frac{E_{\text{total}}}{n_{\text{product}}\thinspace M} \quad \left[\frac{\text{J}}{\text{kg}}\right]
$$

where $E_{\text{total}}$ is the sum over all steps and endpoints of the time-integrated compressor and vacuum-pump power, $\int W\,dt$, with $W$ the pump power of [Pumps: compressors and vacuum pumps](boundary-conditions.md#pumps-compressors-and-vacuum-pumps). Step [energy sources](energy-balance.md#energy-source-heating-cooling) (heaters and coolers, as in a TSA cycle) are **not** included: their heat is the thermal energy and cooling duty below.

`energy_consumption` is the original name of this KPI and keeps its meaning: it is the electrical energy, the same value as `electrical_energy`, in KPI records, sensitivity outputs (`Component.energy_consumption` or `Component.electrical_energy`), optimiser objectives and the cost estimate's electricity cost. Decks and scripts that use it are unchanged. It is undefined (`nan`) exactly when no net product is drawn.

**Thermal Energy** (`thermal_energy`) — the specific thermal energy: heat supplied to the bed over the cycle per unit mass of net product:

$$
\text{Thermal Energy} = \frac{\sum_{s} \left(Q^{+}_{s}\thinspace t_s + Q_{m,\text{in},s}\right)}{n_{\text{product}}\thinspace M} \quad \left[\frac{\text{J}}{\text{kg}}\right]
$$

where $Q^{+}_{s}$ is the total power of the step's heating [energy sources](energy-balance.md#energy-source-heating-cooling) (those with a positive power) and $t_s$ the step time. $Q_{m,\text{in},s}$ is the heat the step's [heating medium](wall-energy-balance.md#heating-medium-jacket) passed into the column, through the jacket and any internal heat exchanger, integrated over the step (the [medium duty](wall-energy-balance.md#medium-duty)). It is 0 for a step without a medium.

**Cooling Duty** (`cooling_duty`) — the heat removed by the cooling energy sources (negative power) and taken out by a heating medium over the cycle, per unit mass of net product. It is reported as a **positive** magnitude, with the same formula using $|Q^{-}_{s}|$ and $Q_{m,\text{out},s}$. It is for information: it is not subtracted from the thermal energy.

Both use the source powers and medium heat flows the solver applied, so a disabled source or medium counts nothing. Both are 0 in an isothermal run, where neither acts. They are defined and undefined exactly as the electrical energy (`nan` when no net product is drawn). Each record also has `step_thermal_energy` and `step_cooling_duty`, the share of every step in the deck's step order (they sum to the cycle values). The electrical energy, thermal energy and cooling duty are separate figures; none includes another.

**Production Rate** — the net molar rate of product:

$$
\text{Production Rate} = \frac{n_{\text{product, out}} - n_{\text{product, recycled}}}{t_{\text{cycle}}} \quad \left[\frac{\text{mol}}{\text{s}}\right]
$$

where $n_{\text{product}} = n_{\text{product, out}} - n_{\text{product, recycled}}$ is the net product, $M$ is the product molar mass, $t_{\text{cycle}}$ the cycle time, and $V_{\text{bed}}$ the volume of the packed bed. $m_{\text{adsorbent}}$ is the mass of **all** the solids in the bed:

$$
m_{\text{adsorbent}} = \sum_{\text{layers}} A\, L\, (1 - \varepsilon_b)\, \rho_{mix}
$$

with $A$ the bed cross-section, $L$ the layer length, $\varepsilon_b$ its void fraction (the open frontal area of a structured layer) and $\rho_{mix}$ its mixture solid density ([Mixed Adsorbent Layers](mixed-layers.md)). It includes inert solids: the diluent of a mixed layer (glass beads, for example) and every all-inert spacer layer. The space-time yield of the [reaction KPIs](#reaction-kpis) divides by the catalyst mass alone.

> **Electrical Energy requires compression power.** For the electrical energy KPI to be non-zero, enable **Calculate pump power** (or use a pump device) on the [boundary conditions](boundary-conditions.md#pumps-compressors-and-vacuum-pumps) that do work — pressurisation, blowdown, evacuation — and set their efficiency and energy models.

### Energy: the three figures and their units

| KPI | What it counts | Field | Unit |
|---|---|---|---|
| Electrical energy | compressor and vacuum-pump work | `electrical_energy` (also `energy_consumption`) | J/kg |
| Thermal energy | heat supplied by the heating energy sources and the heating medium | `thermal_energy` | J/kg |
| Cooling duty | heat removed by the cooling energy sources and the heating medium, positive | `cooling_duty` | J/kg |

All three are in **J per kg of net product**. They are separate: add them only if your comparison means to (electricity and heat are not worth the same, so a plant study usually weighs them, for example by converting heat to primary energy or cost). To convert:

| To | From J/kg | Note |
|---|---|---|
| MJ/kg | divide by 10⁶ | |
| GJ/t (GJ per tonne) | divide by 10⁶ | 1 GJ/t = 10⁹ J / 10³ kg = 1 MJ/kg, so the number is the same as in MJ/kg |
| kWh/t | divide by 3600 | 1 kWh/t = 3.6 × 10⁶ J / 10³ kg = 3600 J/kg |

For example, the [TSA tutorial](tsa-regeneration.md) heater gives a thermal energy of 6.07 × 10⁶ J/kg of CO₂: 6.07 MJ/kg, 6.07 GJ/t, or 1685 kWh/t.

```python
k = sim.kpis(cycle=-1)[0]
print(f"electrical {k.electrical_energy / 1e6:.3f} GJ/t, thermal {k.thermal_energy / 1e6:.3f} GJ/t, "
      f"cooling {k.cooling_duty / 1e6:.3f} GJ/t")
```

## Reaction KPIs

!!! note "New in 0.9"

For a deck with reactions (`adsorbent[ID].reaction[ID].*`), the KPI configuration also takes a **key reactant** A, the **products** P to report, and the **space-time yield basis**. In Python, `sim.kpi.track_reaction("Methane", products=["Hydrogen", "CarbonDioxide"], basis="catalyst_mass")`; through the registry, `kpi.reaction.key_reactant` (a choice: `none` or a component name), `kpi.reaction.product[C]` (true or false per component) and `kpi.reaction.basis` (`catalyst_mass` or `bed_volume`). In C++, `build::SetReactionKPI` (adsim/objects/deck_builder.h).

From the moles $G_i$ the reactions made of each component in the bed over the cycle (negative when consumed; the same generation the [mole balance](#how-the-kpis-are-integrated-and-the-mole-balance) and the [CSS check](cyclic-steady-state.md) count) and the moles of A fed, $F_{A,\text{in}}$:

| KPI | Field | Definition | Unit |
|---|---|---|---|
| Conversion | `conversion` | $X_A = -G_A / F_{A,\text{in}}$ | mol/mol |
| Selectivity | `selectivity` | $S_P = G_P / (-G_A)$ | mol/mol |
| Yield | `reaction_yield` | $Y_P = G_P / F_{A,\text{in}}$ | mol/mol |
| Space-time yield | `space_time_yield` | $G_P M_P / (t_{\text{cycle}}\thinspace m_{\text{cat}})$, or $/ (t_{\text{cycle}}\thinspace V_{\text{bed}})$ with the `bed_volume` basis | kg/(kg s) or kg/(m³ s) (`space_time_yield_unit`) |
| Peak temperature | `peak_temperature`, `peak_temperature_position`, `peak_temperature_time` | the highest bed temperature over the cycle (the solid temperature in an LTNE run), the centre of its cell from the bottom of the column and its time from the start of the cycle | K, m, s |
| Generation | `reaction_generation` | $G_i$ | mol per cycle |

- $F_{A,\text{in}}$ is the key reactant's **Feed** endpoints when it has a KPI configuration with some; otherwise every endpoint's inflow of A over the cycle (all streams that carry A into the bed, recycles included).
- The conversion uses the reactions' own consumption, so it equals $(F_{\text{in}} - F_{\text{out}}) / F_{\text{in}}$ at cyclic steady state and is meaningful before it.
- **No stoichiometric normalisation.** Selectivity and yield are plain molar ratios: moles of P made per mole of A consumed or fed. For a single main reaction A → ν_P P, multiply by $|\nu_A / \nu_P|$ to get the normalised figures (1 for complete selectivity).
- $m_{\text{cat}}$ is the mass of the solids that carry the reactions (in a mixed layer, the catalyst's mass fraction of it); $V_{\text{bed}}$ is the volume of the packed bed (its cells, without the ghost cells or void end cells). $F_{A,\text{in}}$ uses the reported (quadrature) stream integrals; there are no trapezoid variants of the reaction KPIs.
- The key reactant gets `conversion`, each product `selectivity`, `reaction_yield` and `space_time_yield`; both get `reaction_generation` and the peak temperature. These records exist even when the components are not tracked (their `valid` then says whether purity and recovery are configured), and they have `reaction_kpis` true. Every other record, and every record of a deck without reactions or without a key reactant, has `reaction_kpis` false and `nan` reaction fields.
- **Purity and recovery still apply.** A product that is not fed has no recovery: with $F_{\text{in}} = 0$ it is `nan` (not applicable), never a number.

```python
sim.kpi.track_reaction("CarbonDioxide", products=["Nitrogen"])
print(sim.describe()["reaction_kpi"])                 # key_reactant, products, basis
print([k.reaction_kpis for k in sim.kpis(cycle=-1)])  # [False]: this deck has no reactions
sim.kpi.track_reaction(None)                          # clear
```

The reaction KPIs are in `sim.kpis()`, `kpi_table()` (as columns, only when some record has them), the CLI's `--json` output (only on the records that carry them) and `kpis.csv`, whose reaction columns are appended only for a deck that has them, so the file of a deck without reactions is unchanged. The rate of each reaction along the bed is a [series](python.md#results): `sim.series("reaction_rate", reaction="SMR")`.

## Breakthrough KPIs of a liquid deck

!!! note "New in 0.19"
    The KPIs `bed_volumes_treated`, `bv10`, `bv50` and `carbon_use_rate` (with `trapezoid_bed_volumes_treated`), and the setting `kpi.breakthrough_fraction`.

A [liquid deck](equation-of-state.md#liquid-fluid) also gets the measures of a liquid-phase adsorber (an activated-carbon column, for example). They are `nan` (`null`) on a gas deck, and when the component's feed or product endpoints are not set. Purity and recovery stay defined on a liquid deck.

**Bed volumes treated** (`bed_volumes_treated`) — the liquid fed over the cycle, in volumes of the packed bed:

$$
BV = \frac{V_\text{feed}}{V_\text{bed}}, \qquad V_\text{feed} = \int_\text{cycle} \dot n_\text{in}\thinspace v(T, P)\thinspace dt
$$

summed over the KPI feed endpoints. $\dot n_\text{in}$ is the flow that enters through the endpoint, $v$ the molar volume of the liquid EOS at the temperature and pressure of the endpoint's logged sample, and $V_\text{bed}$ the volume of the packed bed (the same as for the productivity per volume). The reported value scales each feed endpoint's trapezoid over its samples to its [quadrature](#how-the-kpis-are-integrated-and-the-mole-balance) moles in (the flow-weighted mean molar volume times the quadrature moles); `trapezoid_bed_volumes_treated` is the trapezoid alone.

**Bed volumes to 10 % and 50 % breakthrough** (`bv10`, `bv50`) — the bed volumes fed from the start of the cycle when the outlet concentration of the component first reaches 10 % and 50 % of the feed's, $c_i / c_{i,\text{feed}} = x_\text{out} / x_\text{feed}$ (the liquid's $C$ does not depend on composition). $x_\text{out}$ is the logged composition at the KPI product endpoints, and $x_\text{feed}$ the component's share of the moles that entered through the feed endpoints over the cycle. The value is a crossing, not an integral: it interpolates linearly between the logged samples, so its precision follows the log interval. It is `nan` when the outlet does not reach the fraction in the cycle. The engine does not locate the crossing with a root function of the integrator.

**Carbon use rate** (`carbon_use_rate`) — the adsorbent used per volume of liquid treated to breakthrough:

$$
\text{CUR} = \frac{m_\text{solid}}{BV_x\thinspace V_\text{bed}} \quad \left[\frac{\text{kg}}{\text{m}^3}\right], \qquad m_\text{solid} = \sum_\text{layers} \rho_b V
$$

with $BV_x$ the bed volumes at the breakthrough fraction $x$ = `kpi.breakthrough_fraction` (default 0.1, so the rate uses `bv10`). It is `nan` when $BV_x$ is not reached.

For a single front, the 50 % breakthrough is near the stoichiometric bed volumes, $\varepsilon + \rho_b K$ for a Henry isotherm $q = K c$ (with $\varepsilon$ the total voidage and $\rho_b$ the bulk density of the engine's [conventions](model-conventions.md)); dispersion and the mass-transfer resistance spread the front about it.

!!! note "New in 0.19"
    `bed_volumes_treated`, `bv10`, `bv50` and `carbon_use_rate` are outputs like the other KPIs: columns of `kpis.csv` (appended after the existing ones; empty on a gas deck), `sensitivity` outputs (`Component.bv50`) and optimiser objectives and constraints (`opt.minimise("Phenol", "carbon_use_rate")`). `trapezoid_bed_volumes_treated` stays a diagnostic.

| Symbol | Description | Unit |
|---|---|---|
| $BV$ | Bed volumes treated | - |
| $V_\text{feed}$ | Liquid volume fed | m³ |
| $V_\text{bed}$ | Packed bed volume | m³ |
| $v$ | Molar volume of the liquid | m³ mol⁻¹ |
| $\dot n_\text{in}$ | Molar flow into the bed | mol s⁻¹ |
| $BV_x$ | Bed volumes to the breakthrough fraction $x$ | - |
| $m_\text{solid}$ | Mass of adsorbent in the bed | kg |
| CUR | Carbon use rate | kg m⁻³ |

```python
import skarstrom as sk
sim = sk.Simulation.new(title="liquid KPIs")
sim.add_component("Water")
sim.add_component("Methanol")
sim.fluid.phase = "liquid"
sim["kpi.breakthrough_fraction"] = 0.05    # the carbon use rate at 5 % breakthrough
print(sim.get("kpi.breakthrough_fraction"))
```

## Reading the results

After a run, `sim.kpis()` returns one record per tracked component per cycle of the run (every cycle, not only the logged ones: the solver records the KPIs when each cycle completes) with **purity**, **recovery**, **productivity_mass**, **productivity_volume**, **energy_consumption**, **production_rate**, **electrical_energy** (the same value as energy_consumption), **thermal_energy**, **cooling_duty**, **step_thermal_energy**, **step_cooling_duty** and the diagnostics **uncounted_inflow** and **uncounted_inflow_fraction**; `sim.kpis(cycle=-1)` keeps the last cycle and `sim.kpi_table()` returns a pandas DataFrame. `skarstrom run deck.json` prints the KPIs of the last cycle, and `--csv DIR` writes every cycle to `kpis.csv` (its `energy [J/kg]` column is the electrical energy; `electrical energy [J/kg]`, `thermal energy [J/kg]` and `cooling duty [J/kg]` columns are appended, and an `uncounted inflow fraction [mol/mol]` column last). Cycles are numbered from 0, so cycle 49 is the 50th, while the solver log counts from 1 (*CSS reached at cycle 50*). `uncounted_inflow` [mol per cycle] and `uncounted_inflow_fraction` [mol/mol] are diagnostics, not performance figures. They give the moles of the component that entered the bed in the cycle through external endpoints that are neither feed nor recycle endpoints of it (the gross inflow, for example a vent valve that backflows), and that amount over the counted feed. Connected endpoints (pressure equalisation, every connection) are excluded: their gas is internal and leaves again elsewhere. No other KPI changes. A nonzero value tells you that gas entered that purity and recovery do not count. The expected magnitude for a clean deck is 1e-7 to 1e-6 of the feed (the true gross inflow at a start-of-step reversal: Perez 2019 A, B and C1 give 6.5e-7, 9.1e-7 and 2.0e-6). Perez 2019 D1's vent valves backflow, but their gas is N2, so no CO2 enters there; with the vents' composition all zero the back-fed gas is the bed-end gas and D1 gives 0.42 % (see [Backflow through an outlet](boundary-conditions.md#backflow-through-an-outlet)). *New in 0.9.*

### Every KPI field and its unit

The units are those of the KPI manifest (`skarstrom.kpi_manifest()`, field `unit`), in SI. A fraction is a plain ratio, not a percentage. A test (`python/tests/test_kpi_units.py`) checks this table against the manifest.

| Field | KPI | Unit |
|---|---|---|
| `purity` | Purity | mol/mol |
| `recovery` | Recovery | mol/mol |
| `productivity_mass` | Productivity (per adsorbent mass) | kg/(kg s) |
| `productivity_volume` | Productivity (per bed volume) | kg/(m3 s) |
| `energy_consumption` | Specific energy | J/kg |
| `production_rate` | Production rate | mol/s |
| `electrical_energy` | Electrical energy | J/kg |
| `thermal_energy` | Thermal energy | J/kg |
| `cooling_duty` | Cooling duty | J/kg |
| `step_thermal_energy` | Thermal energy by step | J/kg |
| `step_cooling_duty` | Cooling duty by step | J/kg |
| `bed_volumes_treated` | Bed volumes treated | – (dimensionless) |
| `bv10` | Bed volumes to 10 % breakthrough | – (dimensionless) |
| `bv50` | Bed volumes to 50 % breakthrough | – (dimensionless) |
| `carbon_use_rate` | Carbon use rate | kg/m3 |
| `conversion` | Conversion | mol/mol |
| `selectivity` | Selectivity | mol/mol |
| `reaction_yield` | Yield | mol/mol |
| `space_time_yield` | Space-time yield | kg/(kg s) |
| `peak_temperature` | Peak temperature | K |
| `peak_temperature_position` | Peak temperature position | m |
| `peak_temperature_time` | Peak temperature time | s |
| `reaction_generation` | Reaction generation | mol |
| `cost_per_kg_life` | Lifetime cost per kg (a lifetime run only; *New in 0.20.*) | 1/kg (currency per kg) |
| `cost_per_kg_life_undiscounted` | Lifetime cost per kg, undiscounted (a lifetime run only; *New in 0.20.*) | 1/kg (currency per kg) |
| `trapezoid_purity` | Purity (trapezoid) | mol/mol |
| `trapezoid_recovery` | Recovery (trapezoid) | mol/mol |
| `trapezoid_productivity_mass` | Productivity per adsorbent mass (trapezoid) | kg/(kg s) |
| `trapezoid_productivity_volume` | Productivity per bed volume (trapezoid) | kg/(m3 s) |
| `trapezoid_energy_consumption` | Specific energy (trapezoid) | J/kg |
| `trapezoid_production_rate` | Production rate (trapezoid) | mol/s |
| `mass_balance_error` | Mole balance error | mol/mol |
| `trapezoid_mass_balance_error` | Mole balance error (trapezoid) | mol/mol |
| `energy_balance_error` | Energy balance error | J/J |
| `trapezoid_energy_balance_error` | Energy balance error (trapezoid) | J/J |
| `energy_in` | Enthalpy in | J |
| `energy_out` | Enthalpy out | J |
| `heat_exchanged` | Heat exchanged | J |
| `energy_conversion` | Energy conversion | J |
| `energy_stored_change` | Stored energy change | J |
| `uncounted_inflow` | Uncounted inflow | mol |
| `uncounted_inflow_fraction` | Uncounted inflow fraction | mol/mol |
| `trapezoid_bed_volumes_treated` | Bed volumes treated (trapezoid) | – (dimensionless) |

A KPI that is undefined for the run, for example a purity with no product drawn, is `nan` (`null` in JSON output).

`cost_per_kg_life` and `cost_per_kg_life_undiscounted` are **lifetime KPIs**: they are not fields of a cycle's record, and only a lifetime run gives them (`life.kpis`, see [Lifetime cost](degradation.md#lifetime-cost)). The manifest marks them `"lifetime": true`. Without a lifetime run, or with no product, they are undefined.

To see how a KPI evolves as the process approaches cyclic steady state, plot it against the cycle number:

```python
import matplotlib.pyplot as plt
rows = [k for k in sim.kpis() if k.component == "CarbonDioxide"]
plt.plot([k.cycle + 1 for k in rows], [k.purity for k in rows])
```

In C++ the same numbers come from `adsim::Simulation::KPIs` (adsim/simulation.h) or the lower-level `KPIParams` (adsim/solver/kpis.h).

## Step-end pressures

!!! note "New in 0.9"
    `sim.step_end_pressures()`, the `step[...]` outputs of a study and the `end_pressure_*` KPIs of the optimiser.

A design is often bounded by the pressure a step ends at: an evacuation must not go below the vacuum pump's floor, a pressurisation must reach the feed pressure. `sim.step_end_pressures(cycle=-1)` returns one record per step of a cycle, in cycle order, with the pressure at the step's last instant [Pa]:

| Field | Value |
|---|---|
| `bottom`, `top` | The bed-end pressure, the last value of the step in `sim.series("pressure", location="bottom")` (or `"top"`): the endpoint's face pressure where the step has an endpoint at that end, else the face value |
| `bed_min`, `bed_mean`, `bed_max` | Over the packed cells (no ghost or void cells); the mean is weighted by the cell widths |
| `step`, `step_id`, `step_name`, `cycle`, `time` | The step's index in the cycle, its deck ID and name, the cycle, and the step's end [s from the cycle start] |

```python
for r in sim.step_end_pressures():
    print(r.step_name, r.bottom, r.top, r.bed_min)
```

The solver records them when each cycle completes, with the KPIs, so every cycle of the run is available. The CLI's `--json` output lists the last cycle's records as `step_end_pressures`.

A [sensitivity study](sensitivity.md) and the [optimiser](python.md#optimisation) read them as outputs of a step reference, `step[<ID or name>]` (the deck ID, or the step's name), in place of a component: `end_pressure_bottom`, `end_pressure_top`, `end_pressure_min`, `end_pressure_mean` and `end_pressure_max` (`sa.step_output_names()`). For example, an evacuation that must end at 10 kPa or more:

<!-- no-run: an optimisation of the full deck is too slow for the docs runner -->
```python
from skarstrom import optimisation as opt
opt.optimise(sim, {"step[Evacuation].time": (60, 200)},
             objectives=[opt.maximise("CarbonDioxide", "recovery")],
             constraints=[opt.at_least("step[Evacuation]", "end_pressure_bottom", 1e4, penalty=1e-3)])
```

The violation of a constraint is in the KPI's unit, Pa here, so scale its `penalty` to it. In a study, the output `"step[Evacuation].end_pressure_bottom"` reads the same value.

## How the KPIs are integrated, and the mole balance

!!! note "Changed in 0.9"
    The reported KPIs come from the quadratures (they used the trapezoid over the logged samples), an outlet's component flow uses the face composition, and `productivity_volume` divides by the packed bed's volume without the two ghost cells. Reported KPIs move in the fourth significant figure or below (1e-7 to 2e-5 relative on Perez 2019 A–C), and `productivity_volume` rises by $(N+2)/N$ for $N$ cells. The trapezoid values are kept as the `trapezoid_*` fields.

The time integrals behind the KPIs (each endpoint's molar flow in and out per component, and its pump or compressor power) are integrated by the solver as **quadrature states** alongside the solution (IDAS `IDAQuadInit`). At every solver step it evaluates what the stream log records for each endpoint (and the flow-weighted temperature a buffer tank uses) and the species flux through the two bed faces, and integrates them with the integrator's own BDF formulas. Each step starts the integrals from zero. These integrals carry the integrator's accuracy, not the log's sampling, and they are what the **reported KPIs** use: purity, recovery, productivity, specific electrical energy, production rate, the mole-balance error and the reaction KPIs' moles fed.

**Outlet composition.** At an outlet, an endpoint's component flow is its molar flow times the mole fraction on the bed-end face, the value the species balance moves through that face (the upwind or higher-order face value of the [advection scheme](numerics.md)). The KPIs therefore count exactly the moles the species balance removes. Gas entering through an inlet carries the imposed composition. Gas leaving through an inlet, such as a brief back-flow at the start of a pressurisation, carries the face composition too. Gas entering through an endpoint that is not a feed endpoint, for example [backflow through an outlet](boundary-conditions.md#backflow-through-an-outlet), is not counted as feed. At a product endpoint it reduces the net product; the `uncounted_inflow` diagnostic above measures it. The logged stream composition (`stream_series(..., "mole_fraction", ...)`, and what a connected stream or buffer tank receives) is still sampled at the bed end, as the average of the ghost cell and the end cell. At an outlet that sample can differ from component flow / molar flow by the face-reconstruction difference (about 1e-5 for a sharp front).

**The trapezoid fallback.** The same KPIs integrated with the trapezoid rule over each endpoint's logged samples (at least `settings.max_log_points_per_step`, 200 by default, per step, plus every solver step) are kept beside them:

| Field | Same KPI as | Unit |
|---|---|---|
| `trapezoid_purity` | `purity` | mol/mol |
| `trapezoid_recovery` | `recovery` | mol/mol |
| `trapezoid_productivity_mass` | `productivity_mass` | kg/(kg s) |
| `trapezoid_productivity_volume` | `productivity_volume` | kg/(m3 s) |
| `trapezoid_energy_consumption` | `energy_consumption` (electrical energy) | J/kg |
| `trapezoid_production_rate` | `production_rate` | mol/s |

*New in 0.9.* The two sets agree to the trapezoid's error, the fourth significant figure or below. When the quadratures are turned off, or a step failed and its integrals were not kept, each endpoint falls back to the trapezoid, so the reported KPIs are always defined where the trapezoid ones are. Without the quadratures the reported KPIs equal the `trapezoid_*` ones.

Two more fields give the **cycle mole balance** of the component: `mass_balance_error` (quadrature flows) and `trapezoid_mass_balance_error` (trapezoid flows, *New in 0.9*). Each is the net moles that entered through every endpoint of every step, plus the moles the reactions made, minus the change of the column's gas and adsorbed inventory over the cycle, over the moles supplied: those that entered plus those the reactions made (*changed in 0.19*: before, the moles that entered alone, which made the balance of a product fed only as a trace read about a thousand times too large). Zero is exact conservation; the per-step balance of Glover, Papathanasiou & Pini (2026) is the benchmark for this kind of check. Since the outlet component flows use the face composition, `mass_balance_error` closes to the integrator's accuracy (1e-7 to 3e-7 on Perez 2019 A–C at cyclic steady state, against 1e-5 to 2e-5 with the bed-end composition, the same as the balance of the face fluxes). The [run-health check](run-health.md) `MASS_BALANCE_STUCK` reads it. All eight fields are in `sim.kpis()`, `kpi_table()` and the CLI's `--json` output (not in `kpis.csv`). The balances are `nan` (`null`) when the quadratures were not integrated, because the inventory is recorded with them.

**Cycle energy balance.** *New in 0.19.* Seven more fields give the [cycle energy balance](energy-balance.md#cycle-energy-balance) of the column (bed plus wall): `energy_balance_error` (quadrature endpoint enthalpy) and `trapezoid_energy_balance_error` (trapezoid) [-], and its terms over the cycle [J]: `energy_in` and `energy_out` (the enthalpy that the endpoints carried in and out, relative to 298.15 K), `heat_exchanged` (energy sources, heating medium, surroundings and wall ends), `energy_conversion` (heats of adsorption and condensation released, with the sensible enthalpy the moles carry between the phases) and `energy_stored_change`. The error is (`energy_in` − `energy_out` + `heat_exchanged` + `energy_conversion` − `energy_stored_change`) over the gross energy moved. The balance is one per cycle, not per component: every record of the cycle carries the same values. They are NaN (`null`) without the quadratures, in an isothermal run and for a deck with reactions. The [run-health check](run-health.md) `ENERGY_BALANCE` reads the error. Like the mole balance, they are in `sim.kpis()`, `kpi_table()` and the CLI's `--json` output (not in `kpis.csv`).

**Bed volume.** `productivity_volume` and the space-time yield on the bed-volume basis divide by the volume of the packed cells: no ghost cells and no void end cells.

The quadratures do not change the solution: their error control is off, so they take no part in the integrator's error test or step-size choice. Per step, the solver also compares the moles that crossed the endpoints with the change of the column inventory (the per-step accumulation form). For a step with one open end that is a cross-check of that end's flow. The discrepancy is in the solver log at the `High` level and, in C++, in `BoundaryLog::GetStepBalance` (adsim/solver/kpi_quadrature.h).

The C++ switches are transient solver settings (not saved with the deck): `IDASettings::kpi_quadratures_` (on) and `IDASettings::quadrature_error_control_` (off; on, the quadratures join the error test with `reltol` and `quadrature_abstol_`). Every KPI function of adsim/solver/kpis.h takes its integrals from `KPIParams::integration_`: `KPIIntegration::QUADRATURE` (the default, with the per-endpoint trapezoid fallback) or `KPIIntegration::TRAPEZOID`.

## Sorbent degradation per cycle

!!! note "New in 0.20"
    The degradation integrals, `Simulation.degradation()`, the `degradation_rate` series and `skarstrom run --degradation`.

When an adsorbent carries degradation mechanisms, the solver also integrates how much **activity** each cycle consumes. A run holds the activity constant (it is not a DAE unknown), so the loss of cell *j* over a step is the integral of its target's rate with the activity frozen at the value the run held:

$$
\Delta a_j = \int \sum_m r_m(T_j, p_j, q_j)\, a_j^{n_m}\, \mathrm{d}t
$$

with $T_j$ the cell's solid temperature (the gas temperature under local thermal equilibrium), $p_j$ and $y_j$ the bulk gas pressure and composition, and $q_j$ the cell's loadings on the adsorbent. These are more **quadrature states** of the KPI quadratures (one per cell and target, and one per mechanism for the bed mean), so they carry the integrator's accuracy and do not change the solution. The quadratures restart at zero in every step, so the split by step is exact. The frozen activity makes an error of order $\Delta a^2$ per cycle: about 1e-8 for a loss of 1e-4 per cycle. A deck without mechanisms has no such states, and its results do not change.

Here a temperature-only mechanism ([Sorbent degradation](degradation.md)) ages the adsorbent of the Perez 2019 deck:

```python
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
ads = sim.adsorbents[0]
ads.add_degradation("Thermal", target="*", kind="power_law", pre_exp_factor="1e-3", activation_energy=40e3)
sim.run(cycles=2)
d = sim.degradation()          # the last logged cycle; sim.degradation(cycle=0) for another
d.summary                      # per target: mean_loss, peak_rate, peak_cell, peak_z, peak_step_name, peak_time
d.by_step                      # per target and step: mean_loss and its share of the cycle
d.by_mechanism                 # per target and mechanism: mean_loss and share
d.loss_per_cell                # per target and cell: cell, z, activity, solid_mass, loss
d.loss_by_step                 # per target, step and cell
d.peak_rate                    # the largest logged rate: rate, cell, z, step, time
d.as_dict()                    # JSON-ready
```

| Result | Meaning | Unit |
|---|---|---|
| `mean_loss` | Activity lost over the cycle, averaged over the bed weighted by the adsorbent's solid mass in each cell | - |
| `loss_per_cell`, `loss_by_step` | The loss of each cell (absolute cell index, as `CycleState.activity`: the first bed cell is 1) over the cycle and over each step | - |
| `by_step`, `by_mechanism` | The bed mean split by step and by mechanism (mechanisms with the same name get ` #<id>`); each sums to `mean_loss` | - |
| `peak_rate`, `peak_cell`, `peak_step`, `peak_time` | The largest `degradation_rate` of the logged rows, its cell, step and time from the cycle start | 1/s, -, -, s |
| `activity`, `solid_mass` | The activity the run held and the adsorbent's solid mass, per cell | -, kg |

The loss is an activity fraction (fresh = 1). The results come from the step integrals that the solver keeps for the logged cycles (`settings.max_cycles_to_keep`), so they are cheap to read after each run. To advance the activity over many cycles, read the loss per cell after each cyclic steady state and set the new activity per cell in the `CycleState` of the next run.

The rate itself is the series `degradation_rate` [1/s], evaluated at the logged rows. Its `component` is the target (`"*"` for the whole adsorbent, or a component; leave it empty when there is only one target), and `adsorbent` selects the solid when more than one degrades:

```python
s = sim.series("degradation_rate", "*", location="top")   # at the top bed cell
p = sim.profile("degradation_rate", "*", step=1)          # every cell, every logged row of step 1
sim.save("deck.json")
```

On the command line, `--degradation` prints the per-cycle result of the last cycle (the loss per step with its share, and the peak rate), adds `degradation` (every logged cycle, as `as_dict()`) to the `--json` output and to `run.json`, and with `--csv` writes `degradation.csv` (per cycle, target and step, and a `cycle` total row with the peak) and `degradation_cells.csv` (per cycle, target, step and cell):

```bash
skarstrom run deck.json --degradation --json -q
```

In C++: `Simulation::Degradation(cycle)` returns a `DegradationCycleResult`, `Simulation::DegradationCycles()` one for every logged cycle, and the integrals are the degradation block of `KpiQuadratureLayout` (`solver/kpi_quadrature.h`).
