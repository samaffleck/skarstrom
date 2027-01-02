# Performance Metrics

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
sim.run()
-->

This page defines each key performance indicator (KPI) of a cycle: the equation, the field name, the unit and the source in the engine. It also describes the reaction, liquid, drying and plant-size KPIs, the emissions and net CO2 removal, the step-end pressures, how the solver integrates the KPIs, and the degradation integrals. Read [Boundary Conditions](boundary-conditions.md) and [Cyclic Steady State](cyclic-steady-state.md) first.

Skarstrom calculates the standard PSA/TSA KPIs for a product component over a cycle: purity, recovery, productivity, specific electrical energy and production rate. Use them to compare designs, and in the [parametric study](parameterisation.md#parametric-study), the [optimiser](parameterisation.md#optimisation) and the [sensitivity study](sensitivity.md).

> KPIs have a meaning only at [cyclic steady state](cyclic-steady-state.md). Calculate them on a converged cycle.

## Configuring KPIs

To calculate KPIs, the solver must know where fresh feed goes into the bed and where the product comes out. This is the **KPI configuration** of the deck, which the deck keeps with the cycle. In Python, use `sim.kpi.track(component, feed=[...], product=[...], recycle=[...])`.

1. **Track** the component (for example *CarbonDioxide*). The results show only tracked components.
2. Select the role of each **endpoint** of each step. An endpoint is a stream of a Flow boundary, or a Pressure boundary, at one end of the column (Top or Bottom). A closed boundary has no endpoints. The roles are **Feed**, **Product** and **Recycle**.

| Role | What it counts |
|---|---|
| **Feed** | The net moles of the component that go *into* the bed through the endpoint |
| **Product** | The **net** moles that *leave* the bed through the endpoint. Gas that leaves counts positive. Gas that goes in counts negative. |
| **Recycle** | The net moles of the component that go *into* the bed through an inlet that returns product to the bed. Examples are a purge, or a [light-product pressurisation](light-product-pressurization.md) inlet that the product supplies. |

The feed and recycle counts are net at each endpoint: gas that leaves through a feed endpoint decreases the feed (`EndpointComponentMolesIn` in `adsim/solver/kpis.h`). Only the `uncounted_inflow` diagnostic counts the gross inflow.

**Recycled product.** Recycled gas is product that the process uses itself. Thus, the KPIs subtract it from the product for recovery, productivity, production rate and specific energy. The recovery is thus a *net* recovery, $(\text{product} - \text{recycled})/\text{feed}$. Purity is the purity of the gas at the product endpoints, and the recycle has no effect on it. In a deck, the recycle endpoints are the `Recycle_Endpoints` of the KPI configuration. The browser interface does not show the recycle role yet.

Do not also make a recycle inlet a **Product** endpoint. The signed sum would then also subtract it from the purity. When the recycle is more than the product, the "purity" is undefined (shown as —) or more than 100 %.

## The metrics

The solver integrates the molar fluxes of the endpoints over the steps of a cycle. For a product component, the integrals give these KPIs. The symbols are in the table after the equations.

**Purity**: the fraction of the collected product that is the product component:

$$
\text{Purity} = \frac{n_{\text{product component, out}}}{n_{\text{total, out}}}
$$

**Recovery**: the net quantity of the product component that comes out, as a fraction of the quantity of that component in the feed:

$$
\text{Recovery} = \frac{n_{\text{product, out}} - n_{\text{product, recycled}}}{n_{\text{product, fed}}}
$$

The recycled term is the product component that goes in through the recycle endpoints. The recovery is negative if the recycle is more than the product. It is more than 100 % if the product endpoints include gas that the feed does not count. It is `nan` when the feed is 0.

**Productivity (mass)**: the net product mass for each unit of adsorbent mass and each unit of time:

$$
\text{Productivity}_{\text{mass}} = \frac{n_{\text{product}}\thinspace M}{t_{\text{cycle}}\thickspace m_{\text{adsorbent}}} \quad \left[\frac{\text{kg}}{\text{kg}\cdot\text{s}}\right]
$$

**Productivity (volume)**: the same, but for each unit volume of the packed bed (its cells, without the ghost cells and the void end cells):

$$
\text{Productivity}_{\text{vol}} = \frac{n_{\text{product}}\thinspace M}{t_{\text{cycle}}\thickspace V_{\text{bed}}} \quad \left[\frac{\text{kg}}{\text{m}^3\cdot\text{s}}\right]
$$

**Electrical Energy** (`electrical_energy`, also `energy_consumption`): the specific electrical energy. It is the total compressor and vacuum-pump work over the cycle, for each unit mass of net product:

$$
\text{Electrical Energy} = \frac{E_{\text{total}}}{n_{\text{product}}\thinspace M} \quad \left[\frac{\text{J}}{\text{kg}}\right]
$$

$E_{\text{total}}$ is the sum, over all steps and endpoints, of the compressor and vacuum-pump power integrated over time, $\int W\,dt$. $W$ is the pump power of [Pumps: compressors and vacuum pumps](boundary-conditions.md#pumps-compressors-and-vacuum-pumps). The electrical energy does **not** include the step [energy sources](energy-balance.md#energy-source-heating-cooling) (heaters and coolers, as in a TSA cycle). Their heat is the thermal energy and the cooling duty below.

`energy_consumption` is the original name of this KPI, and its meaning does not change. It is the electrical energy, the same value as `electrical_energy`. This applies in the KPI records, the sensitivity outputs (`Component.energy_consumption` or `Component.electrical_energy`), the optimiser objectives and the electricity cost of the cost estimate. Decks and scripts that use it do not change. It is undefined (`nan`) exactly when the cycle has no net product.

**Thermal Energy** (`thermal_energy`): the specific thermal energy. It is the heat that goes into the bed and into its heated inlet gas over the cycle, for each unit mass of net product:

$$
\text{Thermal Energy} = \frac{\sum_{s} \left(Q^{+}_{s}\thinspace t_s + Q_{m,\text{in},s} + Q_{h,\text{in},s}\right)}{n_{\text{product}}\thinspace M} \quad \left[\frac{\text{J}}{\text{kg}}\right]
$$

- $Q^{+}_{s}$ is the total power of the heating [energy sources](energy-balance.md#energy-source-heating-cooling) of step $s$ (the sources with a positive power). The solver reads the power at the start of the step.
- $t_s$ is the logged duration of the step: from its first logged time to the start of the next step, or to the end of the cycle (`LoggedStepDuration` in `adsim/solver/kpis.h`). For a step that ends on a pressure, it is the actual length of the step.
- $Q_{m,\text{in},s}$ is the heat that the [heating medium](wall-energy-balance.md#heating-medium-jacket) of the step put into the column, through the jacket and each internal heat exchanger. It is the trapezoid integral over the logged points of the step (the [medium duty](wall-energy-balance.md#medium-duty)). It is 0 for a step without a medium.
- $Q_{h,\text{in},s}$ is the heat that the [heaters of the buffer-tank inlets](boundary-conditions.md#heater-on-a-buffer-tank-inlet) of the step put into the inlet gas. It is the trapezoid integral over the logged points of the step. It is 0 for a step without such a heater. *New in 0.29.*

The thermal energy does not include the heat of other hot inlet gas. If you calculate a regeneration heat from the inlet streams, do not add the thermal energy to it: the heat of the buffer-tank heaters is in both.

**Cooling Duty** (`cooling_duty`): the heat that the cooling energy sources (negative power), the heating medium and the heaters of the buffer-tank inlets remove over the cycle, for each unit mass of net product. The KPI is a **positive** magnitude, with the same formula with $|Q^{-}_{s}|$, $Q_{m,\text{out},s}$ and $Q_{h,\text{out},s}$. It is for information only: the thermal energy does not subtract it.

Rules for the thermal energy and the cooling duty (`StepHeatDuty` in `core/src/solver/log.cpp`):

- They use the source powers and medium heat flows that the solver applied. Thus, a disabled source or medium counts nothing.
- They are 0 in an isothermal run, because a source, a medium and an inlet heater have no effect.
- They are defined and undefined exactly as the electrical energy (`nan` when the cycle has no net product).
- Each record also has `step_thermal_energy` and `step_cooling_duty`: the share of each step, in the step order of the deck. Their sums are the cycle values.
- The electrical energy, the thermal energy and the cooling duty are separate values. None includes another.

**Production Rate**: the net molar rate of product:

$$
\text{Production Rate} = \frac{n_{\text{product, out}} - n_{\text{product, recycled}}}{t_{\text{cycle}}} \quad \left[\frac{\text{mol}}{\text{s}}\right]
$$

| Symbol | Meaning | Unit |
|---|---|---|
| $n_{\text{product component, out}}$, $n_{\text{total, out}}$ | The net moles of the product component, and of all components, that leave through the product endpoints over the cycle | mol |
| $n_{\text{product, fed}}$ | The moles of the product component that go in through the feed endpoints | mol |
| $n_{\text{product, recycled}}$ | The moles of the product component that go in through the recycle endpoints | mol |
| $n_{\text{product}}$ | The net product, $n_{\text{product, out}} - n_{\text{product, recycled}}$ | mol |
| $M$ | The molar mass of the product component | kg/mol |
| $t_{\text{cycle}}$ | The cycle time (see below) | s |
| $V_{\text{bed}}$ | The volume of the packed bed | m³ |
| $m_{\text{adsorbent}}$ | The mass of **all** the solids in the bed (see below) | kg |
| $E_{\text{total}}$ | The compressor and vacuum-pump work over the cycle | J |

**Cycle time.** $t_{\text{cycle}}$ is the sum of the step times. A step of the deck can end on a pressure (a step end condition). The cycle time is then a result. The solver records the measured duration of each cycle and uses it (`CycleTime` in `adsim/solver/log.h`). The productivity, the production rate, the space-time yield and the net removal rate use this cycle time.

**Adsorbent mass.** $m_{\text{adsorbent}}$ is the mass of **all** the solids in the bed (`adsorbent_mass` in `adsim/solver/log.h`):

$$
m_{\text{adsorbent}} = \sum_{\text{layers}} A\, L\, (1 - \varepsilon_b)\, \rho_{mix}
$$

$A$ is the bed cross-section, $L$ the layer length, $\varepsilon_b$ the void fraction of the layer (the open frontal area of a structured layer) and $\rho_{mix}$ the mixture solid density of the layer ([Mixed Adsorbent Layers](mixed-layers.md)). The mass includes inert solids: the diluent of a mixed layer (for example glass beads) and each layer that is fully inert. The space-time yield of the [reaction KPIs](#reaction-kpis) divides by the catalyst mass only.

> **Electrical Energy needs compression power.** If you want a non-zero electrical energy, enable **Calculate pump power** (or use a pump device) on the [boundary conditions](boundary-conditions.md#pumps-compressors-and-vacuum-pumps) that do work: pressurisation, blowdown and evacuation. Set their efficiency and energy models.

### Energy: the three figures and their units

| KPI | What it counts | Field | Unit |
|---|---|---|---|
| Electrical energy | compressor and vacuum-pump work | `electrical_energy` (also `energy_consumption`) | J/kg |
| Thermal energy | heat supplied by the heating energy sources, the heating medium and the heaters of buffer-tank inlets | `thermal_energy` | J/kg |
| Cooling duty | heat removed by the cooling energy sources, the heating medium and the heaters of buffer-tank inlets, positive | `cooling_duty` | J/kg |

The three are in **J per kg of net product**. They are separate. Add them only if your comparison needs the sum. Electricity and heat do not have the same value. Thus, a plant study usually gives them weights, for example it converts heat to primary energy or to cost. To convert:

| To | From J/kg | Note |
|---|---|---|
| MJ/kg | divide by 10⁶ | |
| GJ/t (GJ per tonne) | divide by 10⁶ | 1 GJ/t = 10⁹ J / 10³ kg = 1 MJ/kg, so the number is the same as in MJ/kg |
| kWh/t | divide by 3600 | 1 kWh/t = 3.6 × 10⁶ J / 10³ kg = 3600 J/kg |

For example, the heating medium of the [TSA tutorial](tsa-regeneration.md) gives a thermal energy of 1.094 × 10⁷ J/kg of CO₂: 10.94 MJ/kg, 10.94 GJ/t or 3039 kWh/t.

```python
k = sim.kpis(cycle=-1)[0]
print(f"electrical {k.electrical_energy / 1e6:.3f} GJ/t, thermal {k.thermal_energy / 1e6:.3f} GJ/t, "
      f"cooling {k.cooling_duty / 1e6:.3f} GJ/t")
```

## Reaction KPIs

For a deck with reactions (`adsorbent[ID].reaction[ID].*`), the KPI configuration also takes a **key reactant** A, the **products** P to report and the **space-time yield basis**:

| Interface | How to set it |
|---|---|
| Python | `sim.kpi.track_reaction("Methane", products=["Hydrogen", "CarbonDioxide"], basis="catalyst_mass")` |
| Registry | `kpi.reaction.key_reactant` (a choice: `none` or a component name), `kpi.reaction.product[C]` (true or false for each component) and `kpi.reaction.basis` (`catalyst_mass` or `bed_volume`) |
| C++ | `build::SetReactionKPI` (`adsim/objects/deck_builder.h`) |

The KPIs use two quantities:

- $G_i$: the moles of component $i$ that the reactions make in the bed over the cycle. It is negative for a component that the reactions consume. The [mole balance](#how-the-kpis-are-integrated-and-the-mole-balance) and the [CSS check](cyclic-steady-state.md) count the same generation.
- $F_{A,\text{in}}$: the moles of A in the feed.

| KPI | Field | Definition | Unit |
|---|---|---|---|
| Conversion | `conversion` | $X_A = -G_A / F_{A,\text{in}}$ | mol/mol |
| Selectivity | `selectivity` | $S_P = G_P / (-G_A)$ | mol/mol |
| Yield | `reaction_yield` | $Y_P = G_P / F_{A,\text{in}}$ | mol/mol |
| Space-time yield | `space_time_yield` | $G_P M_P / (t_{\text{cycle}}\thinspace m_{\text{cat}})$, or $/ (t_{\text{cycle}}\thinspace V_{\text{bed}})$ with the `bed_volume` basis | kg/(kg s) or kg/(m³ s) (`space_time_yield_unit`) |
| Peak temperature | `peak_temperature`, `peak_temperature_position`, `peak_temperature_time` | the highest bed temperature over the cycle (the solid temperature in an LTNE run), the centre of its cell from the bottom of the column and its time from the start of the cycle | K, m, s |
| Generation | `reaction_generation` | $G_i$ | mol per cycle |

- $F_{A,\text{in}}$ uses the **Feed** endpoints of the key reactant, if its KPI configuration has feed endpoints. If not, it uses the inflow of A through each endpoint over the cycle (all streams that carry A into the bed, recycles included).
- The conversion uses the consumption of the reactions. Thus, it is equal to $(F_{\text{in}} - F_{\text{out}}) / F_{\text{in}}$ at cyclic steady state, and it has a meaning before cyclic steady state too.
- **No stoichiometric normalisation.** Selectivity and yield are plain molar ratios: the moles of P made for each mole of A consumed or fed. For one main reaction A → ν_P P, multiply by $|\nu_A / \nu_P|$ to get the normalised values (1 for complete selectivity).
- $m_{\text{cat}}$ is the mass of the solids that carry the reactions. In a mixed layer, it is the mass fraction of the catalyst times the mass of the layer. $V_{\text{bed}}$ is the volume of the packed bed (its cells, without the ghost cells and the void end cells).
- $F_{A,\text{in}}$ uses the reported (quadrature) stream integrals. The reaction KPIs have no trapezoid variants.
- The key reactant gets `conversion`. Each product gets `selectivity`, `reaction_yield` and `space_time_yield`. The two get `reaction_generation` and the peak temperature.
- These records exist also when the components are not tracked. Their `valid` then tells if purity and recovery are configured. These records have `reaction_kpis` true. All other records, and all records of a deck without reactions or without a key reactant, have `reaction_kpis` false and `nan` reaction fields.
- **Purity and recovery still apply.** A product that is not in the feed has no recovery: with $F_{\text{in}} = 0$, the recovery is `nan` (not applicable), never a number.

```python
sim.kpi.track_reaction("CarbonDioxide", products=["Nitrogen"])
print(sim.describe()["reaction_kpi"])                 # key_reactant, products, basis
print([k.reaction_kpis for k in sim.kpis(cycle=-1)])  # [False]: this deck has no reactions
sim.kpi.track_reaction(None)                          # clear
```

Where the reaction KPIs are:

- `sim.kpis()`,
- `kpi_table()`, as columns, only when a record has them,
- the `--json` output of the CLI, only on the records that have them,
- `kpis.csv`. The reaction columns are added at the end only for a deck that has reactions. Thus, the file of a deck without reactions does not change.

The rate of each reaction along the bed is a [series](python.md#results): `sim.series("reaction_rate", reaction="SMR")`.

## Breakthrough KPIs of a liquid deck

A [liquid deck](equation-of-state.md#liquid-fluid) also gets the KPIs of a liquid-phase adsorber, for example an activated-carbon column. They are `nan` (`null`) on a gas deck, and when the feed or product endpoints of the component are not set. Purity and recovery stay defined on a liquid deck.

**Bed volumes treated** (`bed_volumes_treated`): the liquid fed over the cycle, in volumes of the packed bed:

$$
BV = \frac{V_\text{feed}}{V_\text{bed}}, \qquad V_\text{feed} = \int_\text{cycle} \dot n_\text{in}\thinspace v(T, P)\thinspace dt
$$

The sum is over the KPI feed endpoints. $\dot n_\text{in}$ is the flow that goes in through the endpoint. $v$ is the molar volume of the liquid EOS at the temperature and pressure of the logged sample of the endpoint. $V_\text{bed}$ is the volume of the packed bed (the same as for the productivity per volume). The reported value scales the trapezoid integral of each feed endpoint over its samples to the [quadrature](#how-the-kpis-are-integrated-and-the-mole-balance) moles that go in. It is the flow-weighted mean molar volume times the quadrature moles. `trapezoid_bed_volumes_treated` is the trapezoid integral only.

**Bed volumes to 10 % and 50 % breakthrough** (`bv10`, `bv50`): the bed volumes fed from the start of the cycle when the outlet concentration of the component first gets to 10 % and 50 % of the feed concentration, $c_i / c_{i,\text{feed}} = x_\text{out} / x_\text{feed}$. (The $C$ of the liquid does not depend on the composition.)

- $x_\text{out}$ is the logged composition at the KPI product endpoints.
- $x_\text{feed}$ is the share of the component in the moles that went in through the feed endpoints over the cycle.
- The value is a crossing, not an integral. The engine interpolates linearly between the logged samples, so the log interval sets its precision. The engine does not find the crossing with a root function of the integrator.
- It is `nan` when the outlet does not get to the fraction in the cycle.

**Carbon use rate** (`carbon_use_rate`): the adsorbent used for each volume of liquid treated to breakthrough:

$$
\text{CUR} = \frac{m_\text{solid}}{BV_x\thinspace V_\text{bed}} \quad \left[\frac{\text{kg}}{\text{m}^3}\right], \qquad m_\text{solid} = \sum_\text{layers} \rho_b V
$$

$BV_x$ is the bed volumes at the breakthrough fraction $x$ = `kpi.breakthrough_fraction` (default 0.1, range 0.001 to 0.999). With the default, the rate uses `bv10`. It is `nan` when the outlet does not get to $x$.

For one front, the 50 % breakthrough is near the stoichiometric bed volumes, $\varepsilon + \rho_b K$ for a Henry isotherm $q = K c$. $\varepsilon$ is the total voidage and $\rho_b$ the bulk density of the engine [conventions](model-conventions.md). Dispersion and the mass-transfer resistance spread the front around it.

`bed_volumes_treated`, `bv10`, `bv50` and `carbon_use_rate` are outputs, as the other KPIs are: columns of `kpis.csv` (added after the other columns, empty on a gas deck), `sensitivity` outputs (`Component.bv50`) and optimiser objectives and constraints (`opt.minimise("Phenol", "carbon_use_rate")`). `trapezoid_bed_volumes_treated` stays a diagnostic.

| Symbol | Description | Unit |
|---|---|---|
| $BV$ | Bed volumes treated | - |
| $V_\text{feed}$ | Liquid volume fed | m³ |
| $V_\text{bed}$ | Packed bed volume | m³ |
| $v$ | Molar volume of the liquid | m³ mol⁻¹ |
| $\dot n_\text{in}$ | Molar flow into the bed | mol s⁻¹ |
| $BV_x$ | Bed volumes to the breakthrough fraction $x$ | - |
| $m_\text{solid}$ | Mass of adsorbent in the bed | kg |
| $\rho_b$ | Bulk density of a layer | kg m⁻³ |
| $V$ | Volume of a layer | m³ |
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

## Drying KPIs

!!! note "New in 0.31"
    The seven KPIs of this section, the stream variables `water_ppmv`, `dew_point` and `dew_point_atm`, the optimiser limits `dew_point` and `water_ppmv`, and the step summary fields `max_product_dew_point` and `max_product_water_ppmv`.

A gas deck that has the component `Water` also gets the water content and the dew point of the product gas. The KPIs are in the record of each tracked component. They describe the gas that leaves through the KPI product endpoints of that component. For a dryer, track the dry gas (for example nitrogen), not the water.

| KPI | Meaning | Pressure |
|---|---|---|
| `product_water_ppmv` | The mixed product of the cycle: $10^6\thinspace y_\text{mix}$, with $y_\text{mix} = N_{w} / N$ | - |
| `product_dew_point` | The dew point of the mixed product | Line |
| `product_dew_point_atm` | The dew point of the mixed product | 1 atm |
| `dew_point_mean` | The time average of the outlet dew point over the product steps | Line |
| `dew_point_mean_atm` | The time average of the outlet dew point over the product steps | 1 atm |
| `dew_point_max` | The highest outlet dew point over the product steps | Line |
| `dew_point_max_atm` | The highest outlet dew point over the product steps | 1 atm |

$N_w$ and $N$ are the moles of water and of all the gas that leave through the product endpoints. They are the net [quadrature](#how-the-kpis-are-integrated-and-the-mole-balance) moles, as for the purity.

- **Line pressure.** This is the pressure at the bed end of the product endpoint. With a valve, it is the pressure upstream of the valve. `dew_point_mean` and `dew_point_max` use the pressure at the same instant as the water content. `product_dew_point` uses the flow-weighted mean line pressure.
- **1 atm.** The names that end in `_atm` are for the gas expanded to 101325 Pa. The dew point at 1 atm is lower than the dew point at a higher line pressure.
- **Curve.** At and above 0.01 °C, the value is the dew point over liquid water. Below it, the value is the frost point, over ice. Refer to [Humidity](humidity.md#saturation-curves).
- **Floor.** A KPI counts each dew point below −100 °C (173.15 K) as −100 °C, also for a gas without water. Below this value, the solver tolerances set the water content. The stream series have no floor.
- **Backflow.** Times at which gas goes into the bed through the product endpoint do not count in the average and the maximum.
- **Precision.** The average is the trapezoid integral over the logged samples, and the maximum is the highest logged sample. Thus the log interval sets their precision.
- The values are `nan` when the product gas log has no water, when the component has no feed or product endpoint, and on a liquid deck.

**The time average is not the dew point of the mixed product.** The saturation pressure is almost exponential in the temperature. Thus a short wet period at the end of the step sets the water content of the mixed product, but changes the time average by a few degrees only. Example at 1 atm: a gas at −60 °C for 75 % of the step and at −20 °C for 25 % has a time average of −50 °C. The mixed product has a frost point of −33.4 °C. A reported average also depends on the lower limit of the hygrometer. Before you compare with a measured or published dew point, find out which of the values it is, its pressure and its curve.

The stream series give the same quantities against time, for each endpoint and not only for the product:

<!-- long: one cycle of the humid-air deck -->
```python
import skarstrom
from skarstrom import humidity

sim = skarstrom.examples.Illustrative_Humid_DAC_TVSA.load()
sim.run(cycles=1)
k = sim.kpis(cycle=-1)[0]
print(k.component, k.product_water_ppmv, k.product_dew_point, k.dew_point_mean_atm)
s = sim.streams()[0]
ppmv = sim.stream_series(s["step"], s["name"], "water_ppmv")       # [ppmv]
line = sim.stream_series(s["step"], s["name"], "dew_point")        # [K] at the line pressure
atm = sim.stream_series(s["step"], s["name"], "dew_point_atm")     # [K] at 1 atm
```

To hold the product to a specification in an optimisation:

- `opt.limit("dew_point", u.Quantity(-40, "degC"))` and `opt.limit("water_ppmv", 100)` bound the highest value over the product steps ([Operating limits and the optimisation problem](parameterisation.md#operating-limits-and-the-optimisation-problem)).
- `opt.at_most("Nitrogen", "product_water_ppmv", 100)` bounds the mixed product. `opt.at_most` accepts each KPI of this section.

## Plant size

!!! note "New in 0.32"
    The `kpi.plant.*` inputs (`sim.kpi_settings.plant`) and the eight `plant_*` KPIs of this section.

A deck simulates one bed. These KPIs scale that bed to the plant that treats a given feed: trains, vessels and bed volume. The engine calculates them from the log after the cycle (`core/src/solver/plant_size.cpp`). They do not change the simulation, the cost estimate or the other KPIs.

The inputs are optional. They are values of the deck, and a deck file has only the inputs that are set.

| Path | Symbol | Meaning | Unit | Default |
|---|---|---|---|---|
| `kpi.plant.feed_flow` | $F_\text{plant}$ | The feed of the plant: all components together | mol/s | unset |
| `kpi.plant.max_diameter` | $D_\text{max}$ | The largest inner diameter of a vessel | m | unset |
| `kpi.plant.min_length_to_diameter` | $(L/D)_\text{min}$ | The smallest ratio of bed length to vessel diameter | – | unset |
| `kpi.plant.beds_per_train` | $N_\text{bed}$ | The beds of one train. The engine rounds the value to a whole number. | – | unset: `cost.vessel_count` |

Set `feed_flow` and one or both of the two diameter limits. Without them, there are no plant KPIs: the values are `nan`, and `as_dict()`, the CLI table and `kpis.csv` do not list them.

- **Why a molar flow.** The KPIs count the feed in moles. Thus the value needs no reference pressure or temperature. For a volumetric flow $\dot V$ at $P$ and $T$, use $P \dot V / (R T)$.
- **Beds per train.** A train is the group of beds that share one schedule. For a cycle with more than one bed, set the number of beds that the schedule staggers, for example 2 for a twin-tower Skarstrom cycle, or the cycle time divided by the feed time if one bed is always on feed.

### The equations

The vessel has the largest diameter that the limits permit at the simulated bed length $L$:

$$
D = \min\left(D_\text{max},\thinspace \frac{L}{(L/D)_\text{min}}\right), \qquad s = \frac{\pi D^2 / 4}{A}
$$

$A$ is the inner cross-section of the simulated bed, and $s$ is the number of simulated beds that have the area of one vessel. The trains follow from the mean feed of one train:

$$
N_\text{train} = \frac{F_\text{plant}}{N_\text{bed}\thinspace s\thinspace \bar f}, \qquad \bar f = \frac{1}{t_\text{cycle}} \sum_\text{feed endpoints} N_\text{in}
$$

$N_\text{in}$ is the net moles of all components that go into the bed through a KPI feed endpoint of the tracked component in the cycle. The installed plant has a whole number of trains, $\lceil N_\text{train} \rceil$, and $N_\text{vessel} = N_\text{bed} \lceil N_\text{train} \rceil$ vessels.

| KPI | Value |
|---|---|
| `plant_trains` | $N_\text{train}$, a real number |
| `plant_trains_installed` | $\lceil N_\text{train} \rceil$ |
| `plant_vessel_diameter` | $D$ |
| `plant_vessels` | $N_\text{vessel}$ |
| `plant_bed_volume` | $N_\text{vessel}\thinspace s\thinspace V_\text{bed}$: the packed volume, with all layers and voids |
| `plant_adsorbent_mass` | $N_\text{vessel}\thinspace s\thinspace m$, with the mass $m$ of the solids that adsorb or react |
| `plant_inert_mass` | $N_\text{vessel}\thinspace s\thinspace m$, with the mass $m$ of the solids that have only `Inert` isotherms and no reactions |
| `plant_footprint` | $N_\text{vessel}\thinspace \pi D^2 / 4$ |

Use `plant_trains` for an optimisation. The rounded values change in steps.

### Assumptions

- **Equal velocity.** Each vessel has the same flow for each unit of area as the simulated bed, and the same bed length, layers and cycle. Thus it has the same pressure drop, purity and recovery.
- **No maldistribution.** The flow is uniform over the cross-section of each vessel. The wall heat transfer of the simulated column also applies to the plant. For a large vessel, simulate a column with the applicable wall (for example an adiabatic wall), not a laboratory column with heat loss.
- **Full diameter.** Each vessel has the diameter $D$. The engine does not decrease the diameter after it rounds the trains up. Thus the installed plant has a spare capacity of $\lceil N_\text{train} \rceil / N_\text{train} - 1$.
- **Footprint.** The value is the inner cross-section only. It does not include the vessel walls, the space between vessels, or the machines.
- **Tapered bed.** $D$ is the diameter of the larger end. The vessel keeps the ratio of the two end diameters.
- **Radial-flow bed.** The KPIs are `nan`. The area of the flow changes with the radius, and this scaling does not apply.
- **Cost.** The [cost estimate](degradation.md#lifetime-cost) does not use these KPIs. It uses `cost.vessel_count` and `cost.train_count`.

The same scaling (vessels of a fixed $L/D$, trains from the plant feed over the feed of one train, rounded up) is in Liao, Wright and Li (2025), [doi:10.69997/sct.147467](https://doi.org/10.69997/sct.147467). The test `core/test/unit/test_plant_size.cpp` compares the KPIs with their 188 trains of 4 columns. The paper does not give the feed of its plant. Thus the test uses the trains of their other designs to find the feed, and it agrees with the 188 trains to 3 %.

```python
import skarstrom
from skarstrom import ureg as u

sim = skarstrom.examples.Perez2019_A.load()
plant = sim.kpi_settings.plant
plant.feed_flow = 2 * u.kmol / u.s
plant.max_diameter = 4.0                    # [m]
plant.min_length_to_diameter = 1.0
plant.beds_per_train = 4
sim.run(cycles=3)
k = next(k for k in sim.kpis(cycle=-1) if k.component == "CarbonDioxide")
print(k.plant_trains, k.plant_trains_installed, k.plant_vessels, k.plant_vessel_diameter)
print(k.plant_bed_volume, k.plant_adsorbent_mass, k.plant_footprint)
```

On the command line: `skarstrom run deck.json --set kpi.plant.feed_flow=2000 --set kpi.plant.max_diameter=4`. In an optimisation: `opt.minimise("CarbonDioxide", "plant_trains")`, or `opt.at_most("CarbonDioxide", "plant_trains", 10)` as a limit.

## Reading the results

After a run, `sim.kpis()` gives one record for each tracked component and each cycle of the run. It gives all cycles, not only the logged cycles, because the solver records the KPIs at the end of each cycle. A record has the fields of [the table below](#every-kpi-field-and-its-unit), for example **purity**, **recovery**, **productivity_mass**, **productivity_volume**, **energy_consumption**, **production_rate**, **electrical_energy** (the same value as energy_consumption), **thermal_energy**, **cooling_duty**, **step_thermal_energy**, **step_cooling_duty** and the diagnostics **uncounted_inflow** and **uncounted_inflow_fraction**.

- `sim.kpis(cycle=-1)` gives only the last cycle. `sim.kpi_table()` gives a pandas DataFrame.
- `skarstrom run deck.json` prints the KPIs of the last cycle.
- `--csv DIR` writes all cycles to `kpis.csv`. Its `energy [J/kg]` column is the electrical energy. The columns `electrical energy [J/kg]`, `thermal energy [J/kg]` and `cooling duty [J/kg]` come after it, then the liquid, net-removal, drying, plant-size and reaction columns. The drying columns are there only when a record has a value, and the plant-size columns only when their inputs are set. The `uncounted inflow fraction [mol/mol]` column is the last.
- **Cycle numbers.** `sim.kpis()` starts the cycle numbers at 0, thus cycle 49 is the 50th cycle. The `cycle` column of `kpis.csv`, the CLI text and the solver log start at 1 (*CSS reached at cycle 50*).

**Uncounted inflow.** `uncounted_inflow` [mol per cycle] and `uncounted_inflow_fraction` [mol/mol] are diagnostics, not performance values.

- `uncounted_inflow` is the gross moles of the component that went into the bed in the cycle through external endpoints that are not feed or recycle endpoints of the component. An example is a vent valve with backflow. `uncounted_inflow_fraction` is that quantity divided by the counted feed.
- The diagnostic does not include connected endpoints (pressure equalisation, all connections). Their gas is internal, and it leaves again at a different endpoint.
- The diagnostic does not change other KPIs. A nonzero value tells you that gas went in that purity and recovery do not count.
- For a clean deck, the usual value is 1e-7 to 1e-6 of the feed. This is the true gross inflow at a flow reversal at the start of a step: Perez 2019 A, B and C1 give 6.5e-7, 9.1e-7 and 2.0e-6.
- The vent valves of Perez 2019 D1 have backflow. Their gas is N2, so no CO2 goes in there. With all vent compositions zero, the gas that flows back is the gas at the bed end, and D1 gives 0.42 % (refer to [Backflow through an outlet](boundary-conditions.md#backflow-through-an-outlet)).

### Every KPI field and its unit

The units are the units of the KPI manifest (`skarstrom.kpi_manifest()`, field `unit`), in SI. The manifest is `KpiDefinitions()` in `core/src/objects/manifests.cpp`. A fraction is a plain ratio, not a percentage. A test (`python/tests/test_kpi_units.py`) compares this table with the manifest. The currency values are in the currency of the deck: the KPI manifest writes them as `1/kg`.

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
| `net_removal_efficiency` | Net removal efficiency (*New in 0.20.*) | – (dimensionless) |
| `net_removal_rate` | Net removal rate (*New in 0.20.*) | kg/s |
| `ncrc` | Net CO2 removal cost (*New in 0.20.*) | 1/kg (currency per kg) |
| `product_water_ppmv` | Product water content (*New in 0.31.*) | ppmv |
| `product_dew_point` | Product dew point (*New in 0.31.*) | K |
| `product_dew_point_atm` | Product dew point (1 atm) (*New in 0.31.*) | K |
| `dew_point_mean` | Mean dew point (*New in 0.31.*) | K |
| `dew_point_mean_atm` | Mean dew point (1 atm) (*New in 0.31.*) | K |
| `dew_point_max` | Maximum dew point (*New in 0.31.*) | K |
| `dew_point_max_atm` | Maximum dew point (1 atm) (*New in 0.31.*) | K |
| `plant_trains` | Plant trains (*New in 0.32.*) | – (dimensionless) |
| `plant_trains_installed` | Plant trains (installed) (*New in 0.32.*) | – (dimensionless) |
| `plant_vessel_diameter` | Plant vessel diameter (*New in 0.32.*) | m |
| `plant_vessels` | Plant vessels (*New in 0.32.*) | – (dimensionless) |
| `plant_bed_volume` | Plant bed volume (*New in 0.32.*) | m3 |
| `plant_adsorbent_mass` | Plant adsorbent mass (*New in 0.32.*) | kg |
| `plant_inert_mass` | Plant inert mass (*New in 0.32.*) | kg |
| `plant_footprint` | Plant footprint (*New in 0.32.*) | m2 |
| `conversion` | Conversion | mol/mol |
| `selectivity` | Selectivity | mol/mol |
| `reaction_yield` | Yield | mol/mol |
| `space_time_yield` | Space-time yield | kg/(kg s) |
| `peak_temperature` | Peak temperature | K |
| `peak_temperature_position` | Peak temperature position | m |
| `peak_temperature_time` | Peak temperature time | s |
| `reaction_generation` | Reaction generation | mol |
| `cost_per_kg_life` | Lifetime cost per kg (a lifetime run only. *New in 0.20.*) | 1/kg (currency per kg) |
| `cost_per_kg_life_undiscounted` | Lifetime cost per kg, undiscounted (a lifetime run only. *New in 0.20.*) | 1/kg (currency per kg) |
| `net_removed_kg_life` | Lifetime net removal (a lifetime run only. *New in 0.20.*) | kg |
| `net_removal_efficiency_life` | Lifetime net removal efficiency (a lifetime run only. *New in 0.20.*) | – (dimensionless) |
| `ncrc_life` | Lifetime net CO2 removal cost (a lifetime run only. *New in 0.20.*) | 1/kg (currency per kg) |
| `ncrc_life_undiscounted` | Lifetime net CO2 removal cost, undiscounted (a lifetime run only. *New in 0.20.*) | 1/kg (currency per kg) |
| `productivity_life` | Lifetime productivity (a lifetime run only. In the manifest *New in 0.21.*) | kg/(kg s) |
| `energy_per_kg_life` | Lifetime electrical energy per kg of product (a lifetime run only. In the manifest *New in 0.21.*) | J/kg |
| `thermal_per_kg_life` | Lifetime thermal energy per kg of product (a lifetime run only. In the manifest *New in 0.21.*) | J/kg |
| `product_kg` | Lifetime product of one column (a lifetime run only. In the manifest *New in 0.21.*) | kg |
| `sorbent_used_kg` | Lifetime sorbent used by one column (a lifetime run only. In the manifest *New in 0.21.*) | kg |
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

A KPI that is undefined for the run is `nan` (`null` in JSON output). An example is a purity when the cycle has no product.

A record also has these fields, which are not KPIs: `cycle`, `component`, `valid`, `reaction_kpis`, `plant_kpis` (true when the [plant size](#plant-size) inputs are set. *New in 0.32.*), `space_time_yield_unit`, `emissions_missing` and `emissions_excluded`.

**Lifetime KPIs.** `cost_per_kg_life`, `cost_per_kg_life_undiscounted`, `net_removed_kg_life`, `net_removal_efficiency_life`, `ncrc_life`, `ncrc_life_undiscounted`, `productivity_life`, `energy_per_kg_life`, `thermal_per_kg_life`, `product_kg` and `sorbent_used_kg` are **lifetime KPIs**.

- They are not fields of the record of a cycle. Only a lifetime run gives them (`life.kpis`, refer to [Lifetime cost](degradation.md#lifetime-cost) and [Emissions and net CO2 removal](#emissions-and-net-co2-removal)).
- The manifest marks them `"lifetime": true`.
- Without a lifetime run, they are undefined.
- With no product, `energy_per_kg_life`, `thermal_per_kg_life` and the cost and NCRC values are undefined. `product_kg` and `productivity_life` are then 0. `sorbent_used_kg` is always defined.

To see how a KPI changes as the process approaches cyclic steady state, plot it against the cycle number:

```python
import matplotlib.pyplot as plt
rows = [k for k in sim.kpis() if k.component == "CarbonDioxide"]
plt.plot([k.cycle + 1 for k in rows], [k.purity for k in rows])
```

In C++, the same values come from `adsim::Simulation::KPIs` (`adsim/simulation.h`) or the lower-level `KPIParams` (`adsim/solver/kpis.h`).

## Emissions and net CO2 removal

!!! note "New in 0.20"
    The deck's `emissions.*` factors, the per-cycle KPIs `net_removal_efficiency`, `net_removal_rate` and `ncrc`, the lifetime KPIs `net_removed_kg_life`, `net_removal_efficiency_life`, `ncrc_life` and `ncrc_life_undiscounted`, and the yearly columns `net_removal_kg`, `ncrc_cumulative`, `ncrc_cumulative_undiscounted` and `cooling_J`.

A capture plant removes CO2 only net of the emissions that it causes. The electricity of the compressors and vacuum pumps, the heat, the cooling, the sorbent that it buys and the plant itself all emit CO2. The **net removal** subtracts these emissions from the CO2 captured. The **net CO2 removal cost** (NCRC) is the levelised cost for each kg of net removal, not for each kg captured.

### The emission factors

The deck holds one emission factor for each source. The factors are registry paths in the category `emissions`. You can change them as other values:

| Path | Unit | Meaning |
|---|---|---|
| `emissions.electricity` | kg CO2e/kWh | Electrical energy: compressors and vacuum pumps (the `electrical_energy` KPI) |
| `emissions.heat` | kg CO2e/kWh | Heat delivered to the process (the `thermal_energy` KPI). For a fuel or a heat pump, fold the route into the factor, for example the electricity factor / the heat-pump COP |
| `emissions.cooling` | kg CO2e/kWh | Cooling duty (the `cooling_duty` KPI), for example the electricity factor / the chiller COP |
| `emissions.adsorbent[A]` | kg CO2e/kg | Embodied emissions of adsorbent A, for each kg bought: the first fill and each replacement. It is the production of A. Add its end of life if you want it. |
| `emissions.construction` | kg CO2e | Embodied emissions of the plant, once at year 0 (a boundary term) |
| `emissions.transport_storage` | kg CO2e/kg | Transport, compression and storage of each kg of CO2 captured (a boundary term) |

The deck keeps the energy factors in kg/kWh. The engine converts a value with a unit (`"200 [kg/MWh]"` gives 0.2). In the unit manifest, their category is `emission_factor` (SI unit kg/J). In Python, `sim.emissions` gives the same values (`sim.emissions.electricity`, `sim.emissions.adsorbent`).

**Data rules.**

- Each factor is optional, and it is **unset** (`nan`) by default. Unset is not 0. An explicit 0 is data, for example a dedicated renewable supply. To unset a factor, set it to `nan`.
- The engine ships no default values. Give a factor only with a citation.
- A net KPI is defined only when **each factor that the process uses is set**:
    - a nonzero electrical energy needs `electricity`,
    - a nonzero heat supplied needs `heat`,
    - a nonzero cooling duty needs `cooling`,
    - each priced adsorbent (a positive `cost.adsorbent[A].cost_per_kg` and mass in the bed) needs `adsorbent[A]`.

    If a factor is missing, the net KPIs are `nan`, and the result names the missing factors.
- The **boundary terms** `construction` and `transport_storage` count 0 when they are unset. The result lists them as excluded, so that a reader sees the system boundary.
- The net removal counts only when the KPI product component is `CarbonDioxide` (1 kg captured = 1 kg CO2e removed). For each other component the net KPIs are `nan`.
- The deck writes an `Emissions` block only when a factor is set.

### Per cycle

Over one cycle, with $m$ the CO2 captured and $E_\text{el}$, $E_\text{th}$, $E_\text{c}$ the electrical energy, the heat supplied and the cooling duty, and $f$ the emission factors (`ComputeCycleNetRemoval` in `core/src/solver/emissions.cpp`):

$$
e_\text{proc} = f_\text{el} E_\text{el} + f_\text{th} E_\text{th} + f_\text{c} E_\text{c} + f_\text{ts}\, m
$$

$$
m_\text{net} = m - e_\text{proc} - e_\text{sorb} - e_\text{cons}
$$

- $e_\text{sorb}$ is the sorbent bought each year with the static rule (one fill each `cost.adsorbent_replacement_years`), times its factor, pro rata for each cycle.
- $e_\text{cons}$ is `construction` divided over `cost.plant_life_years`, pro rata.
- A year has `cost.operating_days_per_year` days of operation. The plant has `cost.vessel_count` × `cost.train_count` columns.

The KPIs of the CO2 record are:

| Field | Definition | Unit |
|---|---|---|
| `net_removal_efficiency` | $m_\text{net} / m$ | - |
| `net_removal_rate` | $m_\text{net}$ per second of cycle, one column | kg/s |
| `ncrc` | (annualised CAPEX + annual OPEX) / annual $m_\text{net}$: the static LCOC of the cost estimate (`cost.*`) with $m_\text{net}$ in place of $m$ | 1/kg (currency per kg) |

Rules:

- A deck without degradation also gives the net removal.
- The NCRC is `nan` when $m_\text{net} \le 0$. The efficiency is then negative. The NCRC is also `nan` when the cost estimate is undefined.
- The record also gives `emissions_missing` (the unset factors that make the KPIs undefined) and `emissions_excluded` (the unset boundary terms).
- The three KPIs are outputs, as the other per-cycle KPIs are: columns of `kpis.csv` (added at the end), `sensitivity` outputs (`CarbonDioxide.ncrc`) and optimiser objectives and constraints (`opt.minimise("CarbonDioxide", "ncrc")`).
- `skarstrom run` shows their columns when a value is defined. It names the missing factors when the deck sets some factors.

### Over the life

A [lifetime run](degradation.md#lifetime-runs) gives the net removal year by year. For each plant year $y$:

$$
m_{\text{net},y} = m_y (1 - f_\text{ts}) - f_\text{el} E_{\text{el},y} - f_\text{th} E_{\text{th},y} - f_\text{c} E_{\text{c},y} - \sum_A f_{s,A} M_{A,y}
$$

- $M_{A,y}$ is the mass of adsorbent A bought in year $y$. It is each replacement in the year that it occurs. For the adsorbents that the run does not replace, it is the static rule (one fill each `cost.adsorbent_replacement_years`, pro rata to the operating time).
- The first fill and the construction term are a year-0 emission, $m_{\text{net},0} = -(\sum_A f_{s,A} M_A + \text{construction})$.
- The lifetime cost holds the first fill in the CAPEX. The present value of that annuity is the fill at year 0. Thus, year 0 is not discounted.

With $C_y$ the yearly cost of the [lifetime cost](degradation.md#lifetime-cost), $i$ the interest rate and $d_y = (1 + i)^{-y}$ (`ComputeLifetimeEmissions` in `core/src/solver/emissions.cpp`):

$$
\text{ncrc\_life} = \frac{\sum_y C_y d_y}{\sum_y m_{\text{net},y} d_y}, \qquad
\text{ncrc\_life\_undiscounted} = \frac{\sum_y C_y}{\sum_y m_{\text{net},y}}
$$

- The sums of $m_{\text{net}}$ include year 0.
- `net_removed_kg_life` is $\sum_y m_{\text{net},y}$. `net_removal_efficiency_life` is that sum divided by the CO2 captured.
- The yearly table gives `net_removal_kg` ($m_{\text{net},y}$, without year 0). It also gives the two NCRC forms up to year $y$, `ncrc_cumulative` and `ncrc_cumulative_undiscounted`. Their cost sums are over the years $1..y$. Their net-removal sums also include the year-0 emission.
- If the cumulative net removal is not positive, the NCRC values are `nan`, and `net_removed_kg_life` is negative.
- With all factors 0, `ncrc_life` is equal to `cost_per_kg_life`.
- `life.emissions` gives the missing factors and the reason for each component, the excluded terms and `year0_kg`.

### A worked set of factors

Snackers et al. (RSC Sustainability, 2026, [doi:10.1039/d6su00583g](https://doi.org/10.1039/d6su00583g), CC-BY 4.0) give the net CO2 removal cost of a direct-air-capture TVSA plant with an amine sorbent that degrades (Lewatit VP OC 1065). Their system boundary has these parts: the plant, its cooling (a dry cooler), the compression of the CO2 on site, permanent storage (no transport, no leakage) and the energy supply. These values are an example. They are not defaults of the engine:

| Factor | Value | Source in the paper |
|---|---|---|
| `electricity` | 0.2 kg CO2e/kWh (range 0.087–0.288) | Grid electricity, Germany, projection for 2030–2040 (200 kg CO2e/MWh) |
| `heat` | 0.2 / COP kg CO2e/kWh | A high-temperature heat pump, fully electric. The main text does not give the COP: it is your input |
| `adsorbent[A]` | 4.86 kg CO2e/kg | Production 3.48 (ecoinvent 3.5, RoW "anion exchange resin production") + end of life 1.38 (municipal incineration) |
| `construction` | 480 000 kg CO2e | 6 kg CO2e per t CO2 captured for a 4 kt/year plant over 20 years (6 × 4000 × 20) |
| `transport_storage` | excluded | The paper counts the compression power as electricity. Skarstrom does not model the compression, so this example leaves the term out (it is listed as excluded). To include it, give the compression work per kg times the electricity factor |

The paper divides the emissions of each sorbent batch over its life. Skarstrom puts them in the year of the purchase. The undiscounted lifetime total is the same. In the paper:

- the net mass is $m_\text{net} = m_\text{cap} - CC$ (its eq. 9),
- the NCRC is $C / m_\text{net}$ (eq. 8),
- the cumulative-average NCRC is $\sum C_i / \sum m_{\text{net},i}$ (eq. 14), the form of `ncrc_life_undiscounted`,
- the economics are a CapEx of 7 M€, 7 % interest, a plant life of 20 years, electricity at 75 €/MWh and the sorbent at 7.42 €/kg.

This example uses the Haghpanah 2013 VSA deck. It is a laboratory column with a vacuum pump. Thus, the construction term of a 4 kt/year plant does not apply to it, and the example does not set it:

```python
import skarstrom
sim = skarstrom.examples.Haghpanah2013_Fig5Benchmark.load()
sim.run(cycles=3)
k = sim.kpis(cycle=-1)[0]
print(k.component, k.net_removal_efficiency, k.emissions_missing)   # nan ['electricity']: the pump needs a factor

cop = 2.5                                   # heat-pump COP: your input (not given in the paper's main text)
f = 0.2                                     # kg CO2e/kWh
sim.emissions.electricity = f
sim.emissions.heat = f / cop
sim.emissions.cooling = 0.0                 # the paper's dry-cooler fans: give your own factor
for a in sim.adsorbents:                    # every adsorbent of the bed is bought
    sim[f"emissions.adsorbent[{a.id}]"] = 4.86
k = sim.kpis(cycle=-1)[0]                   # recomputed from the deck's current factors
print(k.net_removal_efficiency, k.net_removal_rate, k.ncrc)
print("missing:", k.emissions_missing, "excluded:", k.emissions_excluded)
```

In C++: `adsim::EmissionFactors` (the deck block `UserData::emissions`), `ComputeCycleNetRemoval`, `CalculateLifetimeEmissionBasis` and `ComputeLifetimeEmissions` (`adsim/solver/emissions.h`), and `CostEstimator::CalculateCostFromRates`.

## Step-end pressures

The pressure at the end of a step frequently limits a design. For example, an evacuation must not go below the minimum pressure of the vacuum pump, and a pressurisation must get to the feed pressure. `sim.step_end_pressures(cycle=-1)` gives one record for each step of a cycle, in cycle order. The record gives the pressure at the last instant of the step [Pa] (`StepEndPressure` in `adsim/solver/step_end_pressure.h`):

| Field | Value |
|---|---|
| `bottom`, `top` | The bed-end pressure, the last value of the step in `sim.series("pressure", location="bottom")` (or `"top"`): the endpoint's face pressure where the step has an endpoint at that end, else the face value |
| `bed_min`, `bed_mean`, `bed_max` | Over the packed cells (no ghost or void cells). The mean uses the cell widths as weights. |
| `step`, `step_id`, `step_name`, `cycle`, `time` | The index of the step in the cycle, its deck ID and name, the cycle, and the end of the step [s from the cycle start] |
| `duration` | The length of the step [s]. It is a result when the step ends on a pressure. |
| `triggered` | True when the step ended on its end pressure, not at its maximum time |

```python
for r in sim.step_end_pressures():
    print(r.step_name, r.bottom, r.top, r.bed_min)
```

The solver records them at the end of each cycle, with the KPIs. Thus, all cycles of the run are available. The `--json` output of the CLI lists the records of the last cycle as `step_end_pressures`.

A [sensitivity study](sensitivity.md) and the [optimiser](python.md#optimisation) read them as outputs of a step reference, `step[<ID or name>]` (the deck ID, or the name of the step), in place of a component. The outputs are `end_pressure_bottom`, `end_pressure_top`, `end_pressure_min`, `end_pressure_mean` and `end_pressure_max` (`sa.step_output_names()`). Example: an evacuation that must end at 10 kPa or more:

<!-- no-run: an optimisation of the full deck is too slow for the docs runner -->
```python
from skarstrom import optimisation as opt
opt.optimise(sim, {"step[Evacuation].time": (60, 200)},
             objectives=[opt.maximise("CarbonDioxide", "recovery")],
             constraints=[opt.at_least("step[Evacuation]", "end_pressure_bottom", 1e4, penalty=1e-3)])
```

The violation of a constraint is in the unit of the KPI, here Pa. Thus, scale its `penalty` to that unit. In a study, the output `"step[Evacuation].end_pressure_bottom"` reads the same value.

## How the KPIs are integrated, and the mole balance

The KPIs use time integrals: the molar flow in and out of each component at each endpoint, and the pump or compressor power of the endpoint. The solver integrates them as **quadrature states** together with the solution (IDAS `IDAQuadInit`, in `adsim/solver/kpi_quadrature.h`):

1. At each solver step, the solver evaluates what the stream log records for each endpoint. It also evaluates the flow-weighted temperature that a buffer tank uses, and the species flux through the two bed faces.
2. It integrates these values with the BDF formulas of the integrator.
3. Each step starts the integrals from zero.

These integrals have the accuracy of the integrator, not of the log samples. The **reported KPIs** use them: purity, recovery, productivity, specific electrical energy, production rate, the mole-balance error and the moles fed of the reaction KPIs.

**Outlet composition.**

- At an outlet, the component flow of an endpoint is its molar flow times the mole fraction on the bed-end face. This is the value that the species balance moves through that face: the upwind or higher-order face value of the [advection scheme](numerics.md). Thus, the KPIs count exactly the moles that the species balance removes.
- Gas that goes in through an inlet has the imposed composition. Gas that leaves through an inlet also has the face composition, for example a short back-flow at the start of a pressurisation.
- Gas that goes in through an endpoint that is not a feed endpoint is not counted as feed. An example is [backflow through an outlet](boundary-conditions.md#backflow-through-an-outlet). At a product endpoint, it decreases the net product. The `uncounted_inflow` diagnostic above measures it.
- The logged stream composition (`stream_series(..., "mole_fraction", ...)`, and what a connected stream or buffer tank receives) is still a sample at the bed end: the average of the ghost cell and the end cell. At an outlet, that sample can be different from the component flow divided by the molar flow. The difference is the face-reconstruction difference, approximately 1e-5 for a sharp front.

**The trapezoid fallback.** The record also keeps the same KPIs integrated with the trapezoid rule over the logged samples of each endpoint. The log has at least `settings.max_log_points_per_step` samples for each step (default 200), plus each solver step:

| Field | Same KPI as | Unit |
|---|---|---|
| `trapezoid_purity` | `purity` | mol/mol |
| `trapezoid_recovery` | `recovery` | mol/mol |
| `trapezoid_productivity_mass` | `productivity_mass` | kg/(kg s) |
| `trapezoid_productivity_volume` | `productivity_volume` | kg/(m3 s) |
| `trapezoid_energy_consumption` | `energy_consumption` (electrical energy) | J/kg |
| `trapezoid_production_rate` | `production_rate` | mol/s |

The two sets agree to the error of the trapezoid rule, in the fourth significant figure or below. On Perez 2019 A–C, the relative difference is 1e-7 to 2e-5.

- When the quadratures are off, or when a step failed and the solver did not keep its integrals, each endpoint uses the trapezoid rule. Thus, the reported KPIs are always defined where the trapezoid KPIs are defined.
- Without the quadratures, the reported KPIs are equal to the `trapezoid_*` KPIs.

**Cycle mole balance.** Two more fields give the cycle mole balance of the component: `mass_balance_error` (quadrature flows) and `trapezoid_mass_balance_error` (trapezoid flows). Each is:

$$
\frac{N_\text{in} + G - \Delta N_\text{column}}{N_\text{in} + G}
$$

| Symbol | Meaning |
|---|---|
| $N_\text{in}$ | The net moles that went in through each endpoint of each step |
| $G$ | The moles that the reactions made |
| $\Delta N_\text{column}$ | The change of the gas and adsorbed inventory of the column over the cycle |

- The denominator is the moles supplied. Thus, the balance of a product that the feed has only as a trace does not become too large.
- Zero is exact conservation. The per-step balance of Glover, Papathanasiou & Pini (2026) is the benchmark for this type of check.
- The outlet component flows use the face composition. Thus, `mass_balance_error` closes to the accuracy of the integrator: 1e-7 to 3e-7 on Perez 2019 A–C at cyclic steady state. With the bed-end composition, it is 1e-5 to 2e-5, the same as the balance of the face fluxes.
- The [run-health check](run-health.md) `MASS_BALANCE_STUCK` reads it.
- The balances are `nan` (`null`) when the solver did not integrate the quadratures, because the solver records the inventory with them.

All eight fields (the six trapezoid KPIs and the two balances) are in `sim.kpis()`, `kpi_table()` and the `--json` output of the CLI. They are not in `kpis.csv`.

**Cycle energy balance.** Seven more fields give the [cycle energy balance](energy-balance.md#cycle-energy-balance) of the column (bed plus wall):

| Field | Meaning | Unit |
|---|---|---|
| `energy_balance_error` | The error, with the quadrature endpoint enthalpy | J/J |
| `trapezoid_energy_balance_error` | The error, with the trapezoid endpoint enthalpy | J/J |
| `energy_in`, `energy_out` | The enthalpy that the endpoints carried in and out, relative to 298.15 K | J |
| `heat_exchanged` | Energy sources, heating medium, surroundings and wall ends | J |
| `energy_conversion` | The heats of adsorption and condensation released, with the sensible enthalpy that the moles carry between the phases | J |
| `energy_stored_change` | The change of the stored energy over the cycle | J |

- The error is (`energy_in` − `energy_out` + `heat_exchanged` + `energy_conversion` − `energy_stored_change`) divided by the gross energy moved.
- There is one balance for each cycle, not one for each component. Each record of the cycle has the same values.
- They are NaN (`null`) without the quadratures, in an isothermal run and for a deck with reactions.
- The [run-health check](run-health.md) `ENERGY_BALANCE` reads the error.
- As for the mole balance, they are in `sim.kpis()`, `kpi_table()` and the `--json` output of the CLI, and not in `kpis.csv`.

**Real gas.** With a [cubic equation of state](equation-of-state.md#real-gas-cubic-equation-of-state) *(new in 0.21)*, the balances use the real gas everywhere:

- The column inventory uses $c_i = y_i C$ with the real $C$ of each cell.
- The face fluxes, and the flows that the solver calculates again from the log, use the face concentration $C_f$ of the balances ([Mass balance](mass-balance.md#real-gas-cubic-equation-of-state)).
- The stored gas energy is $\epsilon_t(C\tilde h - P)$ with $\tilde h = h^{ig} + h^R$.
- The endpoint enthalpy is $h_c^{ig} + \bar h_c^R$ at the state of the endpoint.

The cycle mole and energy balances then close as for an ideal gas.

**Bed volume.** `productivity_volume` and the space-time yield on the bed-volume basis divide by the volume of the packed cells: no ghost cells and no void end cells.

**Effect on the solution.** The quadratures do not change the solution. Their error control is off. Thus, they are not part of the error test or the step-size selection of the integrator. For each step, the solver also compares the moles that went through the endpoints with the change of the column inventory (the per-step accumulation form). For a step with one open end, this is a cross-check of the flow at that end. The difference is in the solver log at the `High` level. In C++, it is `BoundaryLog::GetStepBalance` (`adsim/solver/log.h`; the `StepBalance` struct is in `adsim/solver/kpi_quadrature.h`).

**C++ switches.** These are transient solver settings. The deck does not keep them.

| Setting | Default | Meaning |
|---|---|---|
| `IDASettings::kpi_quadratures_` | on | Integrate the KPI quadratures |
| `IDASettings::quadrature_error_control_` | off | When on, the quadratures are part of the error test, with `reltol` and `quadrature_abstol_` |
| `KPIParams::integration_` | `KPIIntegration::QUADRATURE` | The integrals that each KPI function of `adsim/solver/kpis.h` uses: `QUADRATURE` (with the trapezoid fallback for each endpoint) or `TRAPEZOID` |

## Sorbent degradation per cycle

!!! note "New in 0.20"
    The degradation integrals, `Simulation.degradation()`, the `degradation_rate` series and `skarstrom run --degradation`.

When an adsorbent has degradation mechanisms, the solver also integrates the **activity** that each cycle consumes. A run keeps the activity constant: it is not a DAE unknown. Thus, the loss of cell *j* over a step is the integral of the rate of its target, with the activity fixed at the value of the run:

$$
\Delta a_j = \int \sum_m r_m(T_j, p_j, q_j)\, a_j^{n_m}\, \mathrm{d}t
$$

| Symbol | Meaning | Unit |
|---|---|---|
| $\Delta a_j$ | The activity lost by cell $j$ over the step | – |
| $r_m$ | The rate of mechanism $m$ | 1/s |
| $n_m$ | The activity order of mechanism $m$ | – |
| $T_j$ | The solid temperature of the cell (the gas temperature with local thermal equilibrium) | K |
| $p_j$, $y_j$ | The bulk gas pressure and composition of the cell | Pa, – |
| $q_j$ | The loadings of the cell on the adsorbent | mol/kg |
| $a_j$ | The activity of the cell, fixed during the run | – |

- These integrals are more **quadrature states** of the KPI quadratures: one for each cell and target, and one for each mechanism for the bed mean. Thus, they have the accuracy of the integrator, and they do not change the solution.
- The quadratures start again at zero in each step. Thus, the split by step is exact.
- The fixed activity causes an error of the order of $\Delta a^2$ for each cycle: approximately 1e-8 for a loss of 1e-4 for each cycle.
- A deck without mechanisms has no such states, and its results do not change.

In this example, a mechanism that depends only on temperature ([Sorbent degradation](degradation.md)) ages the adsorbent of the Perez 2019 deck:

```python
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
ads = sim.adsorbents[0]
ads.add_degradation("Thermal", target="*", kind="power_law", pre_exp_factor="1e-3", activation_energy=40e3)
sim.run(cycles=2)
d = sim.degradation()          # the last logged cycle; sim.degradation(cycle=0) for another
d.summary                      # per target: mean_loss, peak_rate, peak_cell, peak_z, peak_step, peak_step_name, peak_time, valid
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
| `by_step`, `by_mechanism` | The bed mean split by step and by mechanism (mechanisms with the same name get ` #<id>`). Each split sums to `mean_loss`. | - |
| `peak_rate`, `peak_cell`, `peak_step`, `peak_time` | The largest `degradation_rate` of the logged rows, its cell, step and time from the cycle start | 1/s, -, -, s |
| `activity`, `solid_mass` | The activity the run held and the adsorbent's solid mass, per cell | -, kg |

- The loss is a fraction of the activity (fresh = 1).
- The results come from the step integrals that the solver keeps for the logged cycles (`settings.max_cycles_to_keep`, default 1). Thus, they are cheap to read after each run.
- To move the activity forward over many cycles, read the loss of each cell after each cyclic steady state. Then set the new activity of each cell in the `CycleState` of the next run. A [lifetime run](degradation.md#lifetime-runs) does this for you.

The rate itself is the series `degradation_rate` [1/s], evaluated at the logged rows. Its `component` is the target: `"*"` for the full adsorbent, or a component. Leave it empty when there is only one target. `adsorbent` selects the solid when more than one solid degrades:

```python
s = sim.series("degradation_rate", "*", location="top")   # at the top bed cell
p = sim.profile("degradation_rate", "*", step=1)          # every cell, every logged row of step 1
sim.save("deck.json")
```

On the command line, `skarstrom run --degradation` does these tasks:

- It prints the result of the last cycle: the loss of each step with its share, and the peak rate.
- It adds `degradation` (each logged cycle, as `as_dict()`) to the `--json` output and to `run.json`.
- With `--csv`, it writes `degradation.csv` (for each cycle, target and step, and a `cycle` total row with the peak) and `degradation_cells.csv` (for each cycle, target, step and cell).

```bash
skarstrom run deck.json --degradation --json -q
```

In C++, `Simulation::Degradation(cycle)` gives a `DegradationCycleResult`, and `Simulation::DegradationCycles()` gives one for each logged cycle. The integrals are the degradation block of `KpiQuadratureLayout` (`adsim/solver/kpi_quadrature.h`).
