# Matching Another Model

<!-- doc-setup
import skarstrom as sk
sim = sk.examples.Perez2019_A.load()
step = sim.steps["Blowdown"]
sim.add_adsorbent("Glass beads", solid_density=2500, heat_capacity=840, thermal_conductivity=1.0, particle_void_fraction=0.0)
sim.layers[0].set_composition({"13X": 0.7, "Glass beads": 0.3})
sim.save("blend.json")
-->

This page is for an agent or a developer that compares Skarstrom with another simulator or with the model of a paper. It lists the conventions where codes often differ. For each convention, it gives the formula that the engine evaluates, the parameter that you set and the source file. Read [Governing Equations](equations.md) first for the map of the model. [Python and the Command Line](python.md) tells how to set a parameter.

- The page gives the Python name (`sim.adsorbents[0].solid_density`) and the registry path (`adsorbent[1].solid_density`) of each parameter.
- All values are in SI units, unless the text gives a unit (`2 * u.min`, `"2 [min]"`).
- Before you compare numbers, do the [checklist](#checklist-settings-that-most-often-differ) at the end of the page.

## Densities and voidages

### Bulk density and `solid_density`

`solid_density` is the **particle (pellet) density** $\rho_s$. It is the mass of an adsorbent particle divided by its volume, with the pores included. It is **not** the skeletal (crystal) density. It is not the bulk density of the bed. The bulk density is the mass of adsorbent in 1 m³ of bed:

$$
\rho_b = (1 - \epsilon_b)\thinspace \rho_s
$$

$\epsilon_b$ is the voidage between the particles of the layer, `layer[ID].bed_void_fraction`. $\rho_b$ multiplies each loading rate in the [mass](mass-balance.md) and [energy](energy-balance.md) balances. Thus the loading $q$ (mol kg⁻¹) is per kg of particle, with the binder included. The registry bounds of `solid_density` are 100 to 5000 kg m⁻³.

To convert the density that a paper gives, use this table:

| The source gives | Set `solid_density` to |
|---|---|
| particle / pellet / apparent density $\rho_p$ | $\rho_p$ |
| bulk (packing) density $\rho_b$ | $\rho_b / (1 - \epsilon_b)$ |
| skeletal / crystal / true density $\rho_{cr}$ | $(1 - \epsilon_p)\thinspace \rho_{cr}$ |

Example: a column packed with 13X at a bulk density of 660 kg m⁻³ and $\epsilon_b = 0.41$:

```python
sim.layers[0].bed_void_fraction = 0.41
sim.adsorbents["13X"].solid_density = 660 / (1 - 0.41)    # 1118.6 kg/m3 of particle
```

A layer of several adsorbents has the mass fractions $w_k$ of its `composition`. It uses the mixture particle density $\rho_s = 1 / \sum_k (w_k / \rho_{s,k})$. The bulk density of adsorbent $k$ is $\rho_{b,k} = (1-\epsilon_b)\thinspace \rho_s\thinspace w_k$ (`MixedAdsorbentLayer::GetAdsorbentBulkDensities`).

Rules for the mass fractions (`CheckLayerComposition` in `porous_media.h`; `sim.check()` and each run apply them):

- The mass fractions of a layer must sum to 1, within $10^{-6}$. No fraction can be negative. If a rule fails, the deck checks refuse the deck.
- The engine does not renormalise the fractions.
- A solid at mass fraction 0 is permitted. It has no effect on the run, and a run-start warning tells you.
- A solid whose components all use the Inert isotherm is a valid member of a blend (an inert diluent or packing).
- You cannot remove a solid from the deck while a blend layer (a layer that also holds another solid) contains it. First remove it from the composition of that layer.
- The blend edits of `deck_edit.h` (`AddSolidToLayer`, `SetLayerMassFraction`, `RemoveSolidFromLayer`) keep the sum at 1. They rescale the other solids in proportion. They apply only to fractions that are numbers (see below).

**Varying a fraction in a study.** Each mass fraction is an expression: a number, or a formula of the deck variables. If you change the fraction of one solid alone, the sum is not 1, and the deck checks refuse the deck. Thus, write the fractions as functions of one variable:

1. Define a deck variable $x$.
2. For two solids, set the fractions to `x` and `1 - x`.
3. Vary `variable[x]` in a sweep or a sensitivity study.

The engine checks the sum after it evaluates the expressions. Thus the sum is 1 for each $x$ in $[0, 1]$. In Python:

```python
import skarstrom as sk

sim = sk.Simulation("blend.json")           # one layer of "13X" and "Glass beads"
sim.add_variable("x", 0.7)
sim.layers[0].set_composition({"13X": "x", "Glass beads": "1 - x"})
sim.save("blend_x.json")
for x in (0.6, 0.7, 0.8, 0.9):
    sim["variable[x]"] = x
    result = sim.run()
    print(x, result.status, sim.kpis(cycle=-1))
```

The parameter paths do the same: `sim["layer[1].mass_fraction[2]"] = "1 - x"`. To get the IDs, run `skarstrom params blend.json --search mass_fraction`. When the deck has the variable and the expressions, use the command line:

<!-- long: the sensitivity study runs 50 or more cycle simulations -->
```bash
skarstrom run blend_x.json --set "variable[x]=0.8" --json -q
skarstrom sensitivity blend_x.json --input "variable[x]=0.6:0.9" --json
```

- A fraction that is a formula is not tunable, as for each other expression field. The study varies the variable.
- The blend edits of `deck_edit.h` refuse a layer that has a formula in its fractions, because a rescale cannot keep the meaning of a formula. Set each fraction directly, or change the fractions to numbers first.
- Fractions that are numbers work in all locations. For example, `--set "layer[1].mass_fraction[1]=0.7" --set "layer[1].mass_fraction[2]=0.3"` sets a blend for one run.

For a structured layer (monolith or laminate), the open frontal area of the channels replaces the bed void fraction in these formulas ([Momentum Balance](momentum-balance.md#structured-layers-laminar-flow-in-channels)).

### Total voidage

The gas in the bed (the accumulation terms of the mass and energy balances) uses the **total voidage**:

$$
\epsilon_t = \epsilon_b + (1 - \epsilon_b)\thinspace \epsilon_p
$$

$\epsilon_p$ is the `particle_void_fraction` of the adsorbent (`adsorbent[ID].particle_void_fraction`, bounds 0 to 0.8). For a mixed layer, it is the average weighted by the solid volume fractions. The model assumes that the gas in the macropores has the composition of the gas between the particles. The engine has no separate balance for the pore gas.

Three voidages occur in different locations:

| Parameter | Symbol | Used in |
|---|---|---|
| `layer[ID].bed_void_fraction` | $\epsilon_b$ | $\rho_b$, $\epsilon_t$, the axial dispersion term ($\epsilon_b D_{ax}$), the momentum balance |
| `adsorbent[ID].particle_void_fraction` | $\epsilon_p$ | $\epsilon_t$ only |
| `adsorbent[ID].kinetics[C].macropore_void_fraction` | $\epsilon_p$ in the rate | the macropore rate coefficients only (see [Kinetic Models](kinetic-models.md)) |

The last two are **separate parameters**. A change to one does not change the other. If the source model uses one particle porosity in the two locations, set the two parameters.

**When the other code has no particle porosity.** Its gas accumulation term uses $\epsilon_b$ alone, or it writes $\epsilon$ for the two voidages. Do these steps:

1. Set `particle_void_fraction` to zero. Then $\epsilon_t = \epsilon_b$.
2. Keep the macropore voidage of the rate model.

```python
ads = sim.adsorbents["13X"]
ads.particle_void_fraction = 0.0                   # eps_t = eps_b
ads.kinetics["CO2"].macropore_void_fraction = 0.35  # still used by the macropore k
```

Examine the density of the other model at the same time. If its solid term is $(1-\epsilon)\rho_s$, and $\epsilon$ is its only voidage, its $\rho_s$ is a particle density as defined above.

**Where in the code:** `MixedAdsorbentLayer::GetBulkDensity`, `GetTotalVoidFraction`, `GetEffectiveSolidDensity` and `GetEffectiveParticleVoidFraction` (`core/include/adsim/objects/porous_media.h`, `core/src/objects/porous_media.cpp`).

## Heat of adsorption sign

Enter `adsorbent[ID].heat_of_adsorption[C]` (Python `sim.adsorbents[0].heat_of_adsorption["CO2"]`) as a **positive number for exothermic adsorption**. The value is the heat released per mole adsorbed, in J mol⁻¹. Its registry bounds are 0 to 10⁶. The energy balance adds this source:

$$
S = \sum_k \sum_i \Delta H^{\mathrm{eff}}_{k,i}\thinspace \rho_{b,k}\thinspace \frac{\partial q_{k,i}}{\partial t} \quad [\mathrm{W\,m^{-3}}]
$$

The source heats the bed. Thus a bed that adsorbs ($\partial q/\partial t > 0$) becomes warmer, and a bed that desorbs becomes cooler. `fluid.heat_of_adsorption_convention` sets how the engine calculates $\Delta H^{\mathrm{eff}}$ from the stored value (`AdsorptionHeat`):

| `fluid.heat_of_adsorption_convention` | The stored value is | $\Delta H^{\mathrm{eff}}$ |
|---|---|---|
| `"isosteric"` (default) | the isosteric heat $q_{st} = -\Delta H_{ads}$ | stored value |
| `"internal_energy"` | the heat of the energy balance of Haghpanah et al. (2013) | stored value $+ (C_{p,i} - C_{pa,i})\thinspace T$ |
| `"isosteric_rt"` | $-\Delta U_{ads}$ | stored value $+ R\thinspace T$ |
| `"isosteric_rt_sensible"` | $-\Delta U_{ads}$ (Ward & Pini 2022, Eq. A4) | stored value $+ R\thinspace T + (\tilde C_{p,g} - C_{pa,i})\thinspace T$ |

The symbols of the table:

- $T$ is the temperature of the adsorbed phase: the bed temperature in LTE, the solid temperature in LTNE.
- $C_{pa,i}$ is the molar heat capacity of the adsorbed phase. `fluid.adsorbed_heat_capacity_mode` is `"constant"` (the default; the value is `fluid.adsorbed_heat_capacity[C]`) or `"gas_phase"` (the gas-phase value of the component). In the constant mode, a component that `add_component` adds starts at its ideal-gas $C_{p0,i}$ at 25 °C. A deck without a value uses 0.
- $C_{p,i}$ is the molar heat capacity of the component in the fluid phase.
- $\tilde C_{p,g}$ is the molar heat capacity of the gas mixture in the cell.

If $C_{pa,i} = C_{p,i}$, `internal_energy` gives the same result as `isosteric` ([Energy Balance](energy-balance.md#heat-of-adsorption-convention)). *Changed in 0.19.1:* before, the effective heat was the stored value $- C_{pa,i}\thinspace T$. `isosteric_rt` is an ideal-gas relation: the deck checks refuse it on a liquid deck (`fluid.phase = liquid`).

**Worked sign example.** A paper gives the adsorption enthalpy of CO₂ on 13X as $\Delta H = -37$ kJ mol⁻¹. The negative sign means exothermic. Enter the magnitude:

```python
sim.adsorbents["13X"].heat_of_adsorption["CO2"] = 37e3     # J/mol, positive
sim.fluid.heat_of_adsorption_convention = "isosteric"       # the default
```

If the bed adsorbs CO₂ at $\partial q/\partial t = 10^{-3}$ mol kg⁻¹ s⁻¹ and $\rho_b = 660$ kg m⁻³, the source is $37\,000 \times 660 \times 10^{-3} = 24.4$ kW m⁻³ of heating.

Another paper gives $\Delta U = -35$ kJ mol⁻¹ in an energy balance with the term $-(\Delta U - RT)$. For this paper, enter `35e3` with `"isosteric_rt"`. At 300 K, $\Delta H^{\mathrm{eff}} = 35\,000 + 8.314 \times 300 = 37\,494$ J mol⁻¹. A negative value would make adsorption cool the bed.

The heat of a [reaction](reactions.md) has the opposite sign. `heat_of_reaction` is the enthalpy change $\Delta H_r$ per mole of extent. It is **negative for an exothermic reaction** ([Energy Balance](energy-balance.md#heat-of-reaction)).

**Heat from the isotherm.** By default, the energy balance uses the stored value. It does not calculate a heat of adsorption from the temperature dependence of the isotherm. If the isotherm has its own energy parameter (for example, the exponent of a temperature-dependent affinity), set the two values separately. Make them agree, and use the sign convention of the isotherm formula on the [Isotherms](isotherms.md) page.

To use the isosteric heat of the isotherm, set `adsorbent[ID].heat_of_adsorption_mode[C]` to `"isotherm"` ([Energy Balance](energy-balance.md#heat-of-adsorption-from-the-isotherm)). The engine then calculates the isosteric heat in each cell at each residual evaluation (`AdsorptionSource::UpdateHeatOfAdsorption`). The stored value is only the fallback where the isosteric heat cannot be calculated.

!!! warning "Use `isosteric` with the `isotherm` mode"
    The energy residuals apply `fluid.heat_of_adsorption_convention` to the heat from the isotherm in the same way as to a stored value (`AdsorptionHeat`). Thus a convention other than `isosteric` adds its term to the isosteric heat. The run-start warning of `deck_warnings.cpp` says that the convention applies only to constant heats; the residual code does not do this. Keep `fluid.heat_of_adsorption_convention = "isosteric"` when a component uses the `isotherm` mode. A liquid deck does not accept the `isotherm` mode.

**Where in the code:** `AdsorptionHeat` and the energy residuals in `core/src/equations/adsorbent_equations.cpp`; `HeatOfAdsorptionConvention` in `core/include/adsim/objects/fluid.h`; `HeatOfAdsorptionMode` in `core/include/adsim/objects/porous_media.h`.

## Composition used by the rate models

Each cell has one gas phase. Each rate model calculates the equilibrium loading $q_i^*$ from the isotherm at these values of the cell:

- the mole fractions $y$ and the pressure $P$ of the **bulk gas**. On the fugacity basis (`isotherm_pressure_basis[C] = "fugacity"`, real gas only), the isotherm reads $f_i = \phi_i y_i P$ in place of $y_i P$;
- the temperature of the adsorbed phase (the solid temperature).

The engine has no separate macropore or surface concentration.

The **capacity-factor** macropore rate is the `macropore_capacity` preset of the series-resistance coefficient model (`set_rate_model(C, "ldf", "macropore_capacity", ...)`: the macropore term with the `secant` capacity-factor mode). For spherical particles:

$$
k_i = \frac{15\thinspace \epsilon_p D_{m,i}}{\tau\thinspace r_p^2}\left(\epsilon_p + \frac{\rho_s\thinspace q_i^*}{c_i}\right)^{-1},
\qquad c_i = \frac{y_i P}{R T}
$$

The terms of the formula:

- $c_i$ is the bulk gas concentration of component $i$ in the cell. For the ideal gas, it is $y_i P/(RT)$, with the gas temperature $T$. For a cubic equation of state, it is $y_i C$, with the cell concentration $C$. The engine applies the floor `kinetics[C].concentration_floor` (default 10⁻³ mol m⁻³) to it.
- $q_i^*$ is the isotherm at the same cell. The engine replaces $y_i$ with its floored value and keeps each other component at its actual value. Under the IAST mixing rule, $q_i^*$ is the IAST mixture loading at that state. A degradation capacity factor multiplies it.
- $\rho_s$ is the `solid_density` of the adsorbent (the particle density above).
- $\epsilon_p$ is `kinetics[C].macropore_void_fraction`, not `particle_void_fraction`.
- $D_{m,i}$ is the molecular diffusivity of the component in the mixture, or `kinetics[C].molecular_diffusion_coefficient` if that value is above 0.
- The $\epsilon_p$ in the bracket is the gas in the macropores ([Capacity-factor modes](kinetic-models.md#capacity-factor-modes)). Many papers use $\rho_s q_i^*/c_i$ alone. The difference is small when $\rho_s q_i^*/c_i$ is much larger than $\epsilon_p$.
- For a cylindrical particle, $15/r_p^2$ becomes $8/r_f^2$. For a structured layer (slab), it becomes $3/l^2$ (`MixedAdsorbentLayer::GetDiffusionGeometry`).

Thus the engine does not calculate the rate at the feed composition or at a pore-gas composition. It uses the local bulk gas of each cell at each instant.

**Where in the code:** `MassTransferCoefficientSeriesResistance::UpdateMacroporeSecant` (`core/src/equations/mass_transfer_model.cpp`). Decks that store the former `macropore_capacity` class load as this preset (`mass_transfer_legacy.h`).

## Boundary-value profiles

Each flow, inlet temperature and pressure at a step end can follow a profile in time. The symbols are:

- $t$: the time since the start of the step;
- $v_0$: the start value;
- $v_1$: the end value;
- $t_r$: the ramp time.

| Kind (`sk.<kind>`) | Formula | After $t_r$ |
|---|---|---|
| `constant(v)` | $v(t) = v$ | — |
| `linear(end, start=, time=)` | $v_0 + (v_1 - v_0)\thinspace \min(t, t_r)/t_r$ | held at $v_1$ |
| `exponential(end, start=, time=, factor=)` | $v_1 + (v_0 - v_1)\thinspace F^{-t/t_r} = v_1 + (v_0 - v_1)\thinspace e^{-\ln(F)\thinspace t/t_r}$ | keeps approaching $v_1$ |
| `log_linear(end, start=, time=)` | $v_0\thinspace (v_1/v_0)^{\min(t, t_r)/t_r}$ (linear if $v_0 \le 0$ or $v_1 \le 0$) | held at $v_1$ |
| `double_exponential(end, rate_1, rate_2, weight, start=)` | $v_1 + (v_0 - v_1)\left[w\thinspace e^{-r_1 t} + (1-w)\thinspace e^{-r_2 t}\right]$ | keeps approaching $v_1$ |

- $F$ is the **exponential factor** (`..._exponential_factor`, default 100). It must be more than 1. At $t_r$, the change that remains is $1/F$ of the initial change. Thus $F = 100$ completes 99 % of the change.
- A ramp time of zero is an immediate step to $v_1$.
- In `double_exponential`, the engine clamps $w$ to $[0, 1]$ and sets a negative rate to 0.
- To match a model of the form $v_1 + (v_0 - v_1)e^{-t/\tau}$, keep a $t_r$ and set $F = e^{t_r/\tau}$. For example, $\tau = 5$ s and $t_r = 20$ s give $F = e^4 = 54.6$.

**Flows and inlet temperatures** use the start value and the ramp time that you give (`endpoint[ID].velocity_linear_start`, `..._linear_end`, `..._linear_time`, and so on).

**Pressures** (a pressure boundary, or the set pressure of a valve) are different in two ways:

- The start value is the **bed pressure at the bed-end face at the start of the step**: the mean of the end cell and the ghost cell. There is no start parameter.
- The ramp time is the **step time**, unless `endpoint[ID].pressure_<kind>_use_step_time` is false. In that case, the ramp time is `endpoint[ID].pressure_<kind>_time`, which must not be more than the step time. Thus, by default, the exponential reaches $1/F$ of the change at the end of the step.

```python
step.top.set_pressure("outlet", sk.exponential(1e4, factor=50))            # 1e4 Pa approached, 98 % by the step end
step.top.set_pressure("outlet", sk.exponential(1e4, time=10, factor=100))  # 99 % after 10 s
sim["endpoint[3].pressure_exponential_factor"] = 50                         # the same through the registry
```

**Where in the code:** `core/src/boundary_conditions/boundary_value.cpp` (the formulas); `PressureBoundaryCondition::Initialise` (`core/src/boundary_conditions/boundary_conditions.cpp`) and `core/src/boundary_conditions/boundary_stream.cpp` (the pressure start value and ramp time). [Boundary Conditions](boundary-conditions.md#time-varying-profiles) describes each profile in more detail.

## Velocity, volumetric and molar feeds

The `velocity` of a flow boundary is the **superficial** velocity: the flow divided by the cross-section of the empty column. The engine converts a velocity or a volumetric flow to a molar flow with the fluid concentration $C_f$ **at the bed-end face**, at its current pressure and temperature:

$$
\dot n = u\thinspace A\thinspace C_f, \qquad P_f = \tfrac12 (P_{\text{ghost}} + P_{\text{end cell}}), \quad T_f = \tfrac12 (T_{\text{ghost}} + T_{\text{end cell}})
$$

| Fluid | $C_f$ (`Equations::FaceConcentration`) |
|---|---|
| ideal gas (default) | $P_f/(R\thinspace T_f)$ |
| cubic equation of state | the vapour root of the cubic at $P_f$, $T_f$ and the mean composition of the two cells |
| liquid (`fluid.phase = liquid`) | the liquid equation of state at $P_f$, $T_f$ |

Thus a velocity or a volumetric feed is an *actual* volumetric flow at the bed inlet, not a flow at standard conditions. Its molar flow changes when the bed pressure changes during the step. The engine divides a mass flow by the molar mass of the ghost cell (the boundary composition). If the other model gives a molar flow, or a volumetric flow at standard conditions, use `sk.molar_flow`, not `sk.velocity`. First convert a standard flow to mol s⁻¹.

**Where in the code:** `GetMolarFace` in `core/src/boundary_conditions/flow_boundary_value.cpp`.

## Where profile values sit

The engine divides the bed into finite volumes. Each layer has `layer[ID].cells` equal cells. $z$ starts at the bottom of the column ($z = 0$) and ends at the top ($z = L$).

- **Cell variables** (pressure, temperature, mole fraction, loading) are cell averages at the **cell centres**: `sim.profile(...).z`, the same as `sim.positions`. The first centre is half a cell above the bottom, not at $z = 0$.
- **Face variables** (velocity, volumetric and molar flow, approach to fluidisation) are at the cell faces, from 0 to $L$ (`sim.face_positions`).
- **The bed ends**: use `sim.series(var, location="bottom")` or `location="top"`. For pressure, temperature and mole fraction, this is the logged value of the step endpoint. At an inlet, it is the value that the boundary sets (feed composition and temperature, set pressure). At an outlet, it is the value at the bed-end face. A closed end, and each other variable, gives the face value.
- **Any position**: `sim.series(var, z=0.15)` interpolates linearly between the cell centres. In the last half cell at each end, it interpolates between the end cell and the bed-end value above.

```python
p = sim.profile("mole_fraction", "CarbonDioxide", step=0)
p.z[0]         # 0.5 * L / cells for a single layer: not the inlet
y_out = sim.series("mole_fraction", "CarbonDioxide", location="top")   # outlet value
```

Some codes have nodes at the bed ends (a finite-difference or collocation grid with a node at $z = 0$ and $z = L$). To compare with such a code:

1. Compare its end nodes with `series(..., location=...)`.
2. Compare its interior nodes with `series(z=...)` at the same $z$. Do not use `profile(...).values[:, 0]`.

**Where in the code:** `Simulation::Positions`, `FacePositions` and `Series` (`core/include/adsim/simulation.h`); `core/src/solver/bed_series.cpp`.

## Ideal gas or real gas

!!! note "New in 0.21"
    `fluid.equation_of_state` and `adsorbent[ID].isotherm_pressure_basis[C]` are new in 0.21.

Most published PSA and TSA models use the ideal gas. The default of Skarstrom is also the ideal gas. Thus the two models agree when you set them up in the same way. Before you compare numbers, find which gas model the other model uses.

**When the ideal gas is sufficient.** The difference between the real gas and the ideal gas is first order in the pressure (the engine test `RealGasPhysics.DepartureHalvesWithThePressure` checks this).

- For N₂ and O₂ near ambient temperature, $|Z - 1|$ is small at a few bar.
- A gas with strong interactions, such as CO₂, moves away from the ideal gas at lower pressures. Peng–Robinson gives $Z \approx 0.9$ at 20 bar and 30 °C.

Do these steps:

1. Calculate $Z$ at the highest pressure of the cycle.
2. If $Z$ is within a few per cent of 1 and the other model uses the ideal gas, keep the ideal gas. It matches that model and it is faster.
3. Use a cubic equation of state at high pressure (more than approximately 10 bar), for a dense or near-critical gas, or when the other model uses a real-gas equation of state.

**How to change to a real gas.**

1. Set `fluid.equation_of_state` to `"peng_robinson"` or `"soave_redlich_kwong"` ([Equation of State](equation-of-state.md#real-gas-cubic-equation-of-state)). Use the equation of state of the other model. Use the same binary parameters (`fluid.binary_interaction[A][B]`, default 0, bounds −0.2 to 0.2). `fluid.equation_of_state` is not tunable: a study or an optimiser cannot vary it.
2. Set each isotherm on the basis of its fit. `adsorbent[ID].isotherm_pressure_basis[C]` is `"partial_pressure"` (the default, for a fit to $p_i = y_i P$) or `"fugacity"` (for a fit to $f_i = \phi_i y_i P$) ([Isotherms](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis)). A library fit to partial pressures stays on the default.
3. Enter a velocity or a volumetric flow at the actual conditions of the boundary. The real-gas concentration at the face sets the molar flow ([above](#velocity-volumetric-and-molar-feeds)).

```python
sim.fluid.equation_of_state = "peng_robinson"
print(sim.get("fluid.equation_of_state"))
sim.fluid.equation_of_state = "ideal_gas"          # back to the default
```

**The heat of adsorption on a real gas.** The conventions of [the table above](#heat-of-adsorption-sign) are ideal-gas definitions from the source papers. The engine applies the convention to the stored value. Then it applies a rule that depends on the isotherm basis (`RealGasEnergyTerms::HeatReleased`). $\bar Z_i$ is the partial molar compressibility and $\bar h_i^R$ is the partial molar residual enthalpy of the gas in the cell:

| Isotherm basis | The stored heat is | $\Delta H^{\mathrm{eff}}$ released per mole adsorbed |
|---|---|---|
| `partial_pressure` | $q_{st,p} = R T^2(\partial \ln p_i/\partial T)_q$ | $\bar Z_i\thinspace q_{st,p}$ |
| `fugacity` | $q_{st,f} = R T^2(\partial \ln f_i/\partial T)_q$ | $q_{st,f} + \bar h_i^R$ |

With the ideal gas, $\bar Z_i = 1$ and $\bar h_i^R = 0$. Thus the two rules give the stored value.

A **calorimetric** heat is already $\bar h_i - \tilde h_a$, the heat released in the cell. Do not enter it without a change:

- On the partial-pressure basis, store it divided by $\bar Z_i$ at the state of the measurement.
- On the fugacity basis, store it minus $\bar h_i^R$ at that state.

Then the engine releases the measured heat at the measured state. [Energy Balance](energy-balance.md#real-gas-cubic-equation-of-state) gives the derivation and a worked CO₂ example.

**What stays ideal.** The transport correlations, the condensation terms and the reaction activities do not use the real gas. Refer to the list in [Equation of State](equation-of-state.md#real-gas-cubic-equation-of-state). A real-gas run takes more time than an ideal-gas run ([Performance](equation-of-state.md#performance-of-the-real-gas-model)).

## Checklist: settings that most often differ

Examine these settings before you decide that two models disagree.

| Setting | Skarstrom default | Parameter |
|---|---|---|
| Advection scheme for the species balance | WENO with a scaled ε, `"weno_scaled"` (*Changed in 0.28:* it was `"weno"`) | `settings.advection_scheme`: `"upwind"`, `"weno"`, `"van_leer"`, `"weno_scaled"` |
| Number of cells | per layer | `layer[ID].cells` |
| Gas heat capacity | ideal-gas $C_{p0,i}(T)$ per component (NASA polynomials), at the local temperature ([Equation of State](equation-of-state.md#gas-heat-capacity)) | `fluid.gas_heat_capacity_mode` (`"ideal_gas"`, `"constant"`), `fluid.gas_heat_capacity[C]` in J mol⁻¹ K⁻¹ |
| Gas viscosity | mole-fraction average of pure-component $\mu_i(T)$ polynomials | `fluid.viscosity_mode` (`"polynomial"`, `"constant"`), `fluid.viscosity` in Pa s |
| Gas thermal conductivity | mole-fraction average of pure-component $k_i(T)$ polynomials | `fluid.thermal_conductivity_mode` (`"polynomial"`, `"constant"`), `fluid.thermal_conductivity` in W m⁻¹ K⁻¹ (*New in 0.27*) |
| Heat-of-adsorption form | isosteric | `fluid.heat_of_adsorption_convention` (`"isosteric"`, `"internal_energy"`, `"isosteric_rt"`, `"isosteric_rt_sensible"`; see [above](#heat-of-adsorption-sign)) |
| Heat of adsorption value | the stored constant of each component | `adsorbent[ID].heat_of_adsorption_mode[C]` (`"constant"`, `"isotherm"`: the isosteric heat of the isotherm in each cell; [Energy Balance](energy-balance.md#heat-of-adsorption-from-the-isotherm)) |
| Adsorbed-phase heat capacity | constant: a component that `add_component` adds starts at its ideal-gas $C_{p0,i}$ at 25 °C; a deck without a value uses 0 J mol⁻¹ K⁻¹ | `fluid.adsorbed_heat_capacity_mode` (`"constant"`, `"gas_phase"`), `fluid.adsorbed_heat_capacity[C]` |
| Feed specification | as built | `sk.velocity` (actual flow at the bed face) vs `sk.molar_flow` (see [above](#velocity-volumetric-and-molar-feeds)) |
| Particle porosity in the gas hold-up | $\epsilon_t = \epsilon_b + (1-\epsilon_b)\epsilon_p$ | `adsorbent[ID].particle_void_fraction` (0 for $\epsilon_t = \epsilon_b$) |
| Density basis | particle density | `adsorbent[ID].solid_density` |
| Equation of state | ideal gas | `fluid.equation_of_state` (`"ideal_gas"`, `"peng_robinson"`, `"soave_redlich_kwong"`; see [above](#ideal-gas-or-real-gas)) |
| Isotherm pressure basis | partial pressure | `adsorbent[ID].isotherm_pressure_basis[C]` (`"partial_pressure"`, `"fugacity"`) |
| Energy balance | non-isothermal, LTE | `energy_balance.energy_balance_mode` (`"non_isothermal"`, `"isothermal"`), `bed.thermal_equilibrium_mode` (`"lte"`, `"ltne"`) |
| Valve bed-side pressure | the bed-end face | `settings.valve_bed_pressure` (`"face"`, `"end_cell"`) |

Notes on the rows:

- **Advection scheme and cells.** Upwind spreads the fronts. It needs several hundred cells to get the recovery within 0.1 percentage point. WENO gets the same on tens of cells ([Numerics](numerics.md#advection-schemes)). A reference code with first-order upwinding on 10-30 cells has numerical dispersion that the default of Skarstrom (`"weno_scaled"`) does not have. For a reference code with the WENO scheme of Jiang and Shu, set `"weno"`. To reproduce it, set `"upwind"` and the same number of cells, or refine the two grids. The scheme also sets the convective face temperature of the energy balance.
- **Gas heat capacity.** In each cell, the engine mixes the component values on a molar basis: $C_{p,g} = \sum_i y_i M_i C_{p,i} / \sum_i y_i M_i$ (J kg⁻¹ K⁻¹). Many papers use a constant molar value (for example, 30.7 J mol⁻¹ K⁻¹ for each component). For such a paper, set `"constant"` and that value for each component.
- **Viscosity.** The engine uses a constant `fluid.viscosity` (default 1.8×10⁻⁵ Pa s, bounds 10⁻⁶ to 10⁻⁴) in each cell, at all temperatures and compositions.
- **Gas thermal conductivity.** The wall heat-transfer correlations (Leva, Dixon and others) are proportional to it. Hydrogen conducts heat much better than CO₂: at 25 °C, the mixture rule gives approximately 0.1 W m⁻¹ K⁻¹ for a 50/50 mixture. A paper that prints one value (for example, 0.04 W m⁻¹ K⁻¹ in Schell et al. 2013) thus gets a smaller coefficient from the same correlation. Set `"constant"` and the value of the paper (default 0.025 W m⁻¹ K⁻¹, bounds 10⁻³ to 1).
- **Dispersion.** The dispersive flux is $\epsilon_b D_{ax}\thinspace C\thinspace \partial y/\partial z$. If a model multiplies $D_{ax}$ by $\epsilon_t$, or by no voidage, rescale its $D_{ax}$. No dispersive flux goes through the bed-end faces (Danckwerts inlet; [Mass Balance](mass-balance.md#inlet-and-outlet-conditions)).
    - Most models use one $D_{ax}$ for all components. This is frequently Ruthven's $0.7 D_m + 0.5\,d_p u/\epsilon_b$ with one printed $D_m$.
    - The dispersion correlations of Skarstrom (Ruthven, Taylor–Aris, Edwards–Richardson, Wakao–Funazkri) use the mixture-averaged $D_{m,i}$ of each component. $D_{m,i}$ changes as $T^{3/2}/P$ ([Transport Correlations](transport-correlations.md#molecular-diffusivity-of-each-component)).
    - To reproduce the single coefficient of a paper, use the Constant model with the $D_{ax}$ of the paper.
    - A model with a coefficient per component and no correction (or with a dispersion term in its overall balance) is also different. In Skarstrom, the sum of the fluxes is zero ([Mass Balance](mass-balance.md#dispersion-with-a-coefficient-per-component)).

```python
sim.settings.advection_scheme = "upwind"
sim.layers[0].cells = 30
sim.fluid.gas_heat_capacity_mode = "constant"
for c in ("CO2", "N2"):
    sim.fluid.gas_heat_capacity[c] = 30.7          # J/(mol K)
sim.fluid.viscosity_mode = "constant"
sim.fluid.viscosity = 1.72e-5                      # Pa s
sim.fluid.thermal_conductivity_mode = "constant"
sim.fluid.thermal_conductivity = 0.04              # W/(m K)
```

Then run the deck again on twice the cells. If a disagreement changes with the grid, it is a numerical disagreement.
