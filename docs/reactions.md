## Reactions

A **reaction** lives on an adsorbent (a solid), beside its isotherm and rate model. A catalyst is a solid with reactions, usually with an inert isotherm. Mix a catalyst and a sorbent in one layer by mass fraction to get a sorption-enhanced reactor. No other machinery is needed.

Each rate law gives the intrinsic rate $r$ per kilogram of the solid that carries the reaction, in mol of reaction extent per kg per second. Component $i$ is produced at $\nu_i\,\eta\, r$ per kg of that solid ($\nu_i < 0$ for a reactant, $> 0$ for a product; $\eta$ is the [effectiveness factor](#effectiveness-factor)). The rate laws other than `expression` are written in activities $a_i$: partial pressures $a_i = y_i P$ in **bar** (`partial_pressure`, the default) or concentrations $a_i = y_i P/(RT)$ in mol/m³ (`concentration`).

| Rate law | Rate |
|---|---|
| `power_law` | $r = k(T) \prod_i a_i^{n_i}$ |
| `reversible_power_law` | $r = k(T) \prod_i a_i^{n_i} (1 - Q / K(T))$, $Q = \prod_i a_i^{\nu_i}$ |
| `lhhw` | $r = k(T) \prod_i a_i^{n_i} (1 - Q/K(T)) / \prod_k \mathrm{DEN}_k^{m_k}$, $\mathrm{DEN}_k = 1 + \sum_j K_{kj}(T) \prod_i a_i^{e_{kji}}$ |
| `expression` | a user expression of `T`, `P`, `c` and `p_<C>`, `c_<C>`, `y_<C>` (and `q_<C>`, `theta_<C>`, `theta_free`, see [Adsorbed species](#adsorbed-species)) |

The temperature-dependent constants all have the Arrhenius form:

$$
k(T) = A\, e^{-E/RT}, \qquad K(T) = A_K\, e^{-E_K/RT}, \qquad K_{kj}(T) = A_{kj}\, e^{-E_{kj}/RT}
$$

| Symbol | Parameter (`adsorbent[ID].reaction[ID].rate.*`) | Description | Unit |
|---|---|---|---|
| $A$, $E$ | `pre_exp_factor`, `activation_energy` | Rate constant | mol kg⁻¹ s⁻¹ (activity)$^{-\sum_i n_i}$; J mol⁻¹ |
| $n_i$ | `order[C]` | Reaction order; defaults to $-\nu_i$ for reactants and 0 for products | – |
| $A_K$, $E_K$ | `equilibrium_pre_exp_factor`, `equilibrium_energy` | Equilibrium constant (entered; there is no thermochemistry table) | (activity)$^{\sum_i \nu_i}$; J mol⁻¹ |
| $m_k$ | `denominator[k].exponent` | Exponent of LHHW denominator $k$ (default 1) | – |
| $A_{kj}$, $E_{kj}$ | `denominator[k].adsorption[j].pre_exp_factor`, `denominator[k].adsorption[j].energy` | Adsorption constant of term $j$ of denominator $k$ | (activity)$^{-\sum_i e_{kji}}$; J mol⁻¹ |
| $e_{kji}$ | `denominator[k].adsorption[j].exponent[C]` | Exponent of component $i$ in term $j$ of denominator $k$ | – |

With $K_{kj} = A_{kj} e^{-E_{kj}/RT}$, an adsorption constant that falls with temperature has $E_{kj} < 0$ (an adsorption enthalpy). An `lhhw` rate has the switch `rate.reversible` (default on). With it off, the factor $(1 - Q/K)$ is dropped and the rate is $k \prod_i a_i^{n_i} / \prod_k \mathrm{DEN}_k^{m_k}$.

**Several denominators.** An `lhhw` rate has one denominator per kind of site, numbered from 1. A new rate has one, with exponent 1 and no terms ($\mathrm{DEN}_1 = 1$). A two-site Langmuir–Hinshelwood rate, for example a steam-reforming rate on a metal site and a support site, is a product of two site balances, $r = k f(p) / (\mathrm{DEN}_1^{m_1}\, \mathrm{DEN}_2^{m_2})$. Give it two denominators (`rx.add_denominator()`, or `denominators=[4, 2]` in `add_reaction`). The alternative, one denominator that holds every cross term of the product, is exact but long: 4 + 2 site terms expand to 14 terms. With one denominator the rate is computed exactly as before several were allowed, bit for bit. Each denominator's activities have the same floor as the rest of the rate, so a two-site rate with $p_{\mathrm{H_2}}^{-1}$ in a support-site term stays finite at zero hydrogen.

!!! note "New in 0.14"
    Several denominators: `denominator[k].exponent` and `denominator[k].adsorption[j].*`. The paths of the single-denominator layout, `rate.denominator_exponent` and `rate.adsorption[j].*`, still resolve to denominator 1, and decks saved with one denominator load unchanged.

The reversible factor is evaluated as the difference of two monomials, $k\,[\prod_i a_i^{n_i} - K^{-1}\prod_i a_i^{n_i + \nu_i}]$, never through $Q$, so a zero product activity gives a finite rate. Each activity is clipped at 0, and an activity raised to a negative power is floored (see [Start-up of fast reactions](#start-up-of-fast-reactions)); the two forms agree wherever no activity is clipped or floored.

**The `expression` rate** gives $r$ in mol kg⁻¹ s⁻¹ directly and ignores the rate basis. Its variables are `T` [K], `P` [Pa], `c` = $P/(RT)$ [mol/m³] and, for each component, `p_<C>` = $y_C P$ in **Pa** (not bar), `c_<C>` [mol/m³] and `y_<C>` [–]. A partial-pressure law fitted in bar needs `p_<C>/1e5`.

**Temperature and composition.** Every rate is evaluated with the gas composition and pressure of the cell, at the catalyst temperature: the solid temperature under [local thermal non-equilibrium](energy-balance.md#local-thermal-non-equilibrium-ltne), the gas temperature otherwise.

### Effectiveness factor

The effectiveness factor $\eta$ multiplies the intrinsic rate. It is `constant` (the `effectiveness` value, default 1) or `thiele`. The `thiele` model computes $\eta$ in each cell from the generalised (Aris–Bischoff) Thiele modulus of a key reactant A, for an isothermal sphere without film resistance:

$$
\phi = \frac{R}{3}\,\frac{\rho_p\,|\nu_A|\,|r_s|}{\sqrt{2\,D_\text{eff}\displaystyle\int_{C_{A,\text{eq}}}^{C_{A,s}} \rho_p\,|\nu_A|\, r\, dC_A}}, \qquad
\eta = \frac{1}{\phi}\left[\frac{1}{\tanh 3\phi} - \frac{1}{3\phi}\right], \qquad
D_\text{eff} = \frac{\varepsilon_p}{\tau}\, D_{m,A}
$$

| Symbol | Description | Unit |
|---|---|---|
| $R$ | Particle radius, half the layer's `particle_diameter` | m |
| $\rho_p$ | Particle density of the solid (`solid_density`) | kg m⁻³ |
| $r_s$ | Intrinsic rate at the cell's gas state (the particle surface) | mol kg⁻¹ s⁻¹ |
| $C_{A,s}$ | Concentration of A in the cell's gas | mol m⁻³ |
| $\varepsilon_p$ | The adsorbent's `particle_void_fraction` | – |
| $\tau$ | The reaction's `tortuosity` (default 3) | – |
| $D_{m,A}$ | Molecular diffusivity of A in the cell's gas ([Equation of State](equation-of-state.md)) | m² s⁻¹ |
| $r_p$ | The adsorbent's `pore_structure.pore_radius` (default 0 = not set) | m |

Inside the particle the other components follow the stoichiometric line $C_j = C_{j,s} + (\nu_j/\nu_A)(C_A - C_{A,s})$ (clipped at 0): every component diffuses with the same effective diffusivity, and temperature and pressure are those of the surface. $C_{A,\text{eq}}$ is the concentration of A on that line where the rate is zero (the equilibrium, found by regula falsi) or, for a rate that does not change sign, where a concentration on the line reaches zero. The integral uses 8-point Gauss–Legendre quadrature. The key reactant is `key_component` when it is a reactant of the reaction, else the first reactant. The particle is a sphere of radius $d_p/2$ also in a layer of cylinders or a structured layer. Where the modulus cannot be formed (no reactant, $r_s = 0$, a non-positive $R$, $\rho_p$ or $D_\text{eff}$), $\eta = 1$.

!!! note "New in 0.19"
    The adsorbent leaf `adsorbent[A].pore_structure.pore_radius` (m). Python: `adsorbent.pore_structure.pore_radius`, or `pore_radius=` in `add_adsorbent`.

Pores of 5–50 nm are partly in the Knudsen regime, and the molecular diffusivity alone gives an $\eta$ that is too high. When the solid's `pore_structure.pore_radius` $r_p$ is above 0, the diffusivity in $D_\text{eff}$ is the Bosanquet mean of the Knudsen and molecular values, in each cell at the catalyst temperature $T$:

$$
\frac{1}{D} = \frac{1}{D_{K,A}} + \frac{1}{D_{m,A}}, \qquad
D_{K,A} = \frac{2}{3}\, r_p \sqrt{\frac{8 R_g T}{\pi M_A}}, \qquad
D_\text{eff} = \frac{\varepsilon_p}{\tau}\, D
$$

$M_A$ is the molar mass of the key reactant. The pore radius belongs to the solid, so all the reactions of the solid use it. The tortuosity stays the reaction's own `tortuosity`. A radius of 0 (the default) is "not set": $D = D_{m,A}$, the model above, with identical results. A negative or non-finite radius is a deck error. A radius on a solid whose reactions have constant effectiveness is not used. The search range of the leaf is 0 to 10 µm.

The molecular diffusivity $D_{m,A}$ is the Wilke mixture value of the cell. The model has no stoichiometric counter-diffusion.

### Source terms and heat of reaction

The reactions of solid $k$ act at that solid's bulk density $\rho_{b,k}$ (its mass per bed volume, see [Mixed Adsorbent Layers](mixed-layers.md)). Component $i$ gains, per unit bed volume,

$$
S_i = \sum_k \rho_{b,k} \sum_r \nu_{r,i}\, \eta_{k,r}\, r_{k,r} \qquad [\text{mol m}^{-3}\,\text{s}^{-1}]
$$

$S_i$ enters the [component balance](mass-balance.md) of $i$, and the net $\sum_i S_i$ enters the overall mole balance, so a mole-changing reaction drives the velocity field as adsorption does. Each reaction also releases

$$
Q_\text{rxn} = \sum_k \rho_{b,k} \sum_r \left(-\Delta H_r(T)\right) \eta_{k,r}\, r_{k,r} \qquad [\text{W m}^{-3}]
$$

into the [energy balance](energy-balance.md) (the solid's under LTNE), with $T$ the catalyst temperature; it is 0 in an isothermal run. $\Delta H_r$ is per mol of extent, negative for an exothermic reaction. Two modes (`heat_mode`):

- `kirchhoff` (the default): $\Delta H_r(T) = \Delta H_\text{ref} + \sum_i \nu_i \int_{T_\text{ref}}^{T} C_{p,i}\, dT$, with the gas molar heat capacities the energy balance uses;
- `constant`: $\Delta H_r = \Delta H_\text{ref}$ at every temperature.

$\Delta H_\text{ref}$ is `heat_of_reaction` [J mol⁻¹] and $T_\text{ref}$ is `heat_reference_temperature` (default 298.15 K). Under the default mode, enter the heat of reaction at $T_\text{ref}$, not at the operating temperature.

### Adsorbed species

!!! note "New in 0.19"
    Adsorbed species in reactions (`"<Component>*"`), the reference capacities `adsorbent[ID].reference_capacity[C]`, the expression names `q_<C>`, `theta_<C>` and `theta_free`, the log series `"<C> Reaction Loading Source (<solid>)"` and `Simulation.coverage`.

A reaction can consume and produce the **adsorbed phase** of its own solid. Write the species as the component name with a trailing `*`: `"CarbonDioxide*"` is CO₂ adsorbed on the solid that carries the reaction. An adsorbed species stays on that solid: a mixed layer has no spillover between solids. A component name cannot end in `*`.

An adsorbed species is a source in the loading balance of its solid $k$:

$$
\frac{\partial q_{k,C}}{\partial t} = J_{k,C} + R_{k,C}, \qquad R_{k,C} = \sum_r \nu_{r,C^*}\, \eta_{k,r}\, r_{k,r} \qquad [\text{mol kg}^{-1}\,\text{s}^{-1}]
$$

$J$ is the transfer flux of the pair's rate model and isotherm (see [Kinetic Models](kinetic-models.md)). When the isotherm of the pair is `inert`, there is no transfer flux ($J = 0$): the loading changes only through the reactions (a **reaction-only loading**). Such a pair is an unknown of the run only when a reaction of the solid names its adsorbed species, and its rate model is then ignored. The registry then lists none of its `kinetics[<C>].*` entries, and the deck view shows none. With another isotherm, $J$ and $R$ add: physisorption and the reaction run in parallel, which the deck checks report as a warning.

The source of component $i$ in the gas balances becomes its net generation over both phases,

$$
S_i = \sum_k \rho_{b,k} \sum_r \left(\nu_{r,i} + \nu_{r,i^*}\right) \eta_{k,r}\, r_{k,r},
$$

so the gas sees $-\rho_b J + \rho_b \nu_{\text{gas}}\, \eta\, r$. The reaction KPIs, the logged `reaction_source`, the reaction generation and the mass-balance CSS tests read $S_i$, which now counts what the reactions put on the solid. The element balance treats $C^*$ as $C$. A reaction such as $\mathrm{CO_2^* \rightarrow CO_2}$ is valid: a reactant and a product in either phase are enough.

**Rates.** In the `power_law`, `reversible_power_law` and `lhhw` kinds the activity of $C^*$ is its **coverage** $\theta_C = q_C / q_{\text{ref},C}$ on either basis (clipped at 0, and floored at $10^{-10}$ when raised to a negative power). The orders and exponents of adsorbed species are ordinary registry leaves: `rate.order[CarbonDioxide*]`, `nu[CarbonDioxide*]`, `rate.denominator[k].adsorption[j].exponent[CarbonDioxide*]`. The rate constant's unit sums the gas orders only. These kinds have no vacancy species: write a rate with $(1 - \sum \theta)$ with the `expression` kind, whose extra variables are, for each adsorbed species of the solid,

| Variable | Description | Unit |
|---|---|---|
| `q_<C>` | Loading of C on the reaction's solid | mol kg⁻¹ |
| `theta_<C>` | Coverage $q_C / q_{\text{ref},C}$ | – |
| `theta_free` | $\max(0,\ 1 - \sum_C \theta_C)$ over the solid's adsorbed species | – |

A user variable with the same name takes precedence. An expression that names `q_<C>` or `theta_<C>` of a component no reaction of the solid has as an adsorbed species is a deck error.

**Reference capacity.** Each adsorbed species of a solid has a reference capacity $q_{\text{ref},C}$, `adsorbent[ID].reference_capacity[C]` [mol kg⁻¹] (default 1, tunable). The first reaction of the solid that names $C^*$ creates it, and it goes when the last one stops naming it. It is an expression, so a temperature-dependent capacity can be a user variable. A non-positive capacity of a species whose coverage a rate reads is a deck error.

**Effectiveness.** The Thiele modulus has no meaning for an adsorbed reactant: a reaction with an adsorbed species takes the `constant` effectiveness only.

**Heat.** Enter $\Delta H_r$ per mol of extent with the adsorbed species in their adsorbed state, $\Delta H_r(\text{ads}) = \Delta H_r(\text{gas}) + \sum_C \nu_{C^*} \Delta H_{\text{ads},C}$. The heat of adsorption multiplies the transfer flux $J$ only, so a reaction that consumes $C^*$ is not charged a desorption heat as well. Under `kirchhoff`, an adsorbed species takes the adsorbed-phase heat capacity of the energy balance, $\Delta C_p = \sum_i \nu_i C_{p,i} + \sum_C \nu_{C^*} C_{pa,C}$ (`fluid.adsorbed_heat_capacity_mode`).

**Outputs.** Each (solid, adsorbed species) pair logs $R_{k,C}$ as `"<C> Reaction Loading Source (<solid>)"` (a CSV file of `save_logs`). The loading itself is the usual adsorbed concentration of the solid, and `sim.coverage(adsorbent, component)` divides it by the reference capacity.

A dual-function material (DFM) for CO₂ capture and methanation, after the coverage form of its literature model: CO₂ adsorbs at $k_1 C_\mathrm{CO_2} \theta_\text{free}$, and the adsorbed CO₂ reacts with hydrogen. The solid has no isotherm, so every change of its coverage is a reaction.

```python
import skarstrom as sk

dfm_sim = sk.Simulation.new(title="DFM capture and methanation")
for c in ("Nitrogen", "CarbonDioxide", "Hydrogen", "Methane", "Water"):
    dfm_sim.add_component(c)
dfm = dfm_sim.add_adsorbent("DFM", solid_density=1500, heat_capacity=900,
                            thermal_conductivity=0.5, particle_void_fraction=0.4)
dfm_sim.bed.set_shape("cylinder", diameter=0.02)
dfm_sim.wall.set_material("ss316l")
dfm_sim.wall.set_boundary("zero_flux")
dfm_sim.add_layer("DFM bed", composition={"DFM": 1.0}, momentum="kozeny_carman", length=0.05,
                  cells=10, bed_void_fraction=0.4, particle_diameter=1e-3)
dfm_sim.initial_conditions.pressure = 1e5
dfm_sim.initial_conditions.temperature = 593
dfm_sim.initial_conditions.y["Nitrogen"] = 1.0
capture = dfm_sim.add_step("Capture", time=10)
capture.bottom.set_streams("inlet", [sk.Stream("Flue gas", flow=sk.velocity(0.05),
                                               y={"Nitrogen": 0.9, "CarbonDioxide": 0.1}, temperature=593)])
capture.top.set_pressure("outlet", 1e5)
hydro = dfm_sim.add_step("Hydrogenation", time=10)
hydro.bottom.set_streams("inlet", [sk.Stream("Hydrogen", flow=sk.velocity(0.05),
                                             y={"Hydrogen": 1.0}, temperature=593)])
hydro.top.set_pressure("outlet", 1e5)

uptake = dfm.add_reaction("Uptake", {"CarbonDioxide": -1, "CarbonDioxide*": 1}, kind="expression",
                          heat_of_reaction=-4e4)
uptake.rate.expression = "2e-2 * c_CarbonDioxide * theta_free"
sabatier = dfm.add_reaction("Surface Sabatier",
                            {"CarbonDioxide*": -1, "Hydrogen": -4, "Methane": 1, "Water": 2},
                            kind="power_law", basis="concentration")
sabatier.rate.pre_exp_factor = 1e-4      # r = k theta_CO2 c_H2 [mol/(kg s)]
sabatier.rate.order["Hydrogen"] = 1.0
dfm.reference_capacity["CarbonDioxide"] = 0.5   # [mol/kg]

dfm_sim.settings.advection_scheme = "upwind"
result = dfm_sim.run(cycles=1)
theta = dfm_sim.coverage("DFM", "CarbonDioxide", location="bottom")
print(result.status, round(float(theta.values.max()), 3))
```

To add an adsorbed entry one at a time, pass `phase="adsorbed"` (or the `*` key) to `sim.edit.set_stoichiometric_coefficient`. In C++, `SetStoichiometricCoefficient` takes a `Phase` (`Phase::Gas` or `Phase::Adsorbed`). The deck view writes each stoichiometry entry with its `"phase"` (`"gas"` or `"adsorbed"`) and the plain component name.

### Reactions in some steps only

!!! note "New in 0.19"
    The step scope of a reaction is new in 0.19.

By default a reaction runs in every step of the cycle. A reaction can instead run in a list of steps. Outside these steps its rate is 0 for every rate kind. It adds no generation, no heat and no loading source there, and its logged rate is 0.

Use this when the literature model changes the rate expression from step to step. A dual-function material for capture and methanation is an example. CO2 uptake runs only in adsorption, the Temkin desorption only in the purge, and the hydrogen-assisted release only in the hydrogenation. If the uptake stays on in the hydrogenation step, it can cancel a large part of the release.

The scope holds step IDs, not names or positions. A rename or a reorder of the steps does not change it. `RemoveStep` removes the ID from every scope. `DuplicateStep` adds the copy to each scope that lists the original. A scope that lists no step gives the warning "reaction X is active in no step".

The integrator restarts at each step boundary, so the switch is not a discontinuity inside one integration. In cycle 0 the Jacobian pattern is learned again in each step. A reaction that starts in a later step thus gets its couplings in that step.

The scope is structural. It is not a registry value, and it has no `--set` path. Change it with the cascades `SetReactionStepScope` (`set_reaction_step_scope`) and `SetReactionStepActive` (`set_reaction_step_active`), or with `rx.set_steps` in Python. The first switches between `all` and `listed`. From `all`, `listed` lists every step, so the run does not change. The second adds or removes one step and makes the scope `listed`. Both are refused for an unknown step, reaction or solid, and then they leave the deck unchanged. The deck view gives each reaction `"step_scope"` (`"all"` or `"listed"`) and `"steps"` (the step IDs).

!!! warning "Older engines"
    An engine older than 0.19 does not know the scope. It drops the scope when it loads the deck, and the reaction then runs in every step. Do not run a scoped deck with an older engine.

### Building reactions in Python

!!! note "New in 0.9"
    `Adsorbent.add_reaction`, the `Reaction` setters and `sim.describe()["adsorbents"][i]["reactions"]`. `sk.to_script` writes them.

Create the structure with `ads.add_reaction(name, nu, kind=, basis=, effectiveness=, key_component=, adsorption_terms=, denominators=)`. Then set every value through the returned `Reaction` object. The values are the registry paths `adsorbent[ID].reaction[ID].*`.

```python
import skarstrom as sk

sim = sk.Simulation.new(title="reformer")
for c in ("Methane", "Water", "CarbonMonoxide", "Hydrogen", "CarbonDioxide"):
    sim.add_component(c)
ni = sim.add_adsorbent("Ni catalyst", solid_density=2000, heat_capacity=900,
                       thermal_conductivity=0.5, particle_void_fraction=0.4)
sim.add_adsorbent("Sorbent", solid_density=1500, heat_capacity=900,
                  thermal_conductivity=0.5, particle_void_fraction=0.4)
sim.bed.set_shape("cylinder", diameter=0.05)
sim.wall.set_material("ss316l")
sim.wall.set_boundary("zero_flux")
sim.add_layer("Layer 1", composition={"Ni catalyst": 0.3, "Sorbent": 0.7},
              momentum="kozeny_carman", length=0.2, cells=10,
              bed_void_fraction=0.4, particle_diameter=3e-3)
sim.initial_conditions.pressure = 1e5
sim.initial_conditions.temperature = 800
sim.initial_conditions.y["Water"] = 1.0
feed = sim.add_step("Feed", time=2.0)
feed.bottom.set_streams("inlet", [sk.Stream("Feed inlet", flow=sk.velocity(0.05),
                                            y={"Methane": 0.2, "Water": 0.8}, temperature=800)])
feed.top.set_pressure("outlet", 1e5)

smr = ni.add_reaction("SMR", {"Methane": -1, "Water": -1, "CarbonMonoxide": 1, "Hydrogen": 3},
                      kind="lhhw", adsorption_terms=2, heat_of_reaction=206100.0)
smr.rate.pre_exp_factor = 1e3
smr.rate.activation_energy = 8e4
smr.rate.order["Hydrogen"] = 0.5
smr.rate.denominator[1].adsorption[2].exponent["Hydrogen"] = -1.0
wgs = ni.add_reaction("WGS", {"CarbonMonoxide": -1, "Water": -1, "CarbonDioxide": 1, "Hydrogen": 1},
                      kind="reversible_power_law", basis="concentration",
                      effectiveness="thiele", key_component="CarbonMonoxide")
sim.kpi.track_reaction("Methane", products=["Hydrogen"])
print(sk.to_script(sim)[:200])
```

A two-site rate takes one denominator per site. Here the metal site has two terms and the support site one ($K\, p_\mathrm{H_2O}/p_\mathrm{H_2}$):

```python
two = ni.add_reaction("SMR two-site", {"Methane": -1, "Water": -1, "CarbonMonoxide": 1, "Hydrogen": 3},
                      kind="lhhw", denominators=[2, 1])
two.rate.denominator[1].adsorption[1].exponent["Methane"] = 1.0
two.rate.denominator[1].adsorption[2].exponent["Hydrogen"] = 1.0
support = two.rate.denominator[2].adsorption[1]
support.pre_exp_factor = 3.14e8
support.energy = 126.9e3
support.exponent["Water"] = 1.0
support.exponent["Hydrogen"] = -1.0
print(sim.describe()["adsorbents"][0]["reactions"][-1]["denominators"])   # [2, 1]
```

The SMR heat of reaction, 206 100 J mol⁻¹, is the standard value at 298.15 K: with the default `kirchhoff` mode the engine corrects it to the bed temperature (800 K here) through the gas heat capacities, so it is not entered at 800 K.

The structure setters of a `Reaction` replace what was there. A new rate law keeps the parameters that it shares with the old one.

| Call | Effect |
|---|---|
| `ads.add_reaction(name, nu, kind="power_law", basis=None, effectiveness=None, key_component=None, adsorption_terms=0, denominators=None, **values)` | A new reaction. `kind` is one of `skarstrom.build_kinds()["reaction_rate"]`. `adsorption_terms` adds terms to denominator 1 of an `lhhw` rate; `denominators` gives one denominator per entry, with that many terms (*New in 0.14.*). `values` set fields such as `heat_of_reaction`. |
| `rx.set_kind(kind)` | A new rate law. |
| `rx.set_stoichiometry({component: nu})` | Replace the stoichiometry. |
| `rx.set_basis("partial_pressure" \| "concentration")` | The activity of the rate. |
| `rx.set_effectiveness("constant" \| "thiele", key_component=None)` | The effectiveness model. A Thiele model needs a reactant of the reaction as `key_component`. |
| `rx.add_denominator()` / `rx.remove_denominator(k)` | The denominators of an `lhhw` rate (one per kind of site). They are numbered from 1. The last one cannot be removed. *New in 0.14.* |
| `rx.add_adsorption_term(denominator=1)` / `rx.remove_adsorption_term(j, denominator=1)` | The terms of a denominator of an `lhhw` rate. They are numbered from 1. |
| `rx.set_steps(["Adsorption", ...])` / `rx.set_steps(None)` | Run the reaction only in these steps (names, IDs or step objects), or in every step (`None`). An empty list runs it in none of them and gives a warning. *New in 0.19.* |
| `rx.steps` | The names of the steps of the scope, in cycle order, or `None` for every step. *New in 0.19.* |
| `ads.remove_reaction(reaction)` | Remove a reaction. IDs are not reused. |
| `ads.reactions` | The reactions: `ads.reactions["SMR"]`, `ads.reactions.by_id(1)`. |

`skarstrom.to_script(sim)` writes the reactions, their step scopes (by step name), their rate-law values, their denominators and their adsorption terms. Running the script gives the same deck. The raw operations (`sim._build("add_reaction", ...)`) are the C++ functions of `adsim/objects/deck_builder.h`. The reaction KPIs are in [Performance Metrics](performance-metrics.md).

### Editing reactions from a front end

!!! note "New in 0.18"
    The reaction edit cascades of `adsim/objects/deck_edit.h` and their `sim.edit` methods.

A front end (or a script) that edits a deck one change at a time uses the edit cascades. Each takes simple arguments (the solid's adsorbent ID, the reaction ID, a name, one coefficient, a kind), so each can be one operation of an editor. The stoichiometry is set one entry at a time. A refused edit raises `ValueError` with the engine's message and changes nothing. Values (rate constants, orders, exponents, heats of reaction) are set through the registry as usual.

```python
rid = sim.edit.add_reaction(ni, "Methanation", kind="power_law")   # empty stoichiometry
for c, nu in {"CarbonMonoxide": -1, "Hydrogen": -3, "Methane": 1, "Water": 1}.items():
    sim.edit.set_stoichiometric_coefficient(ni, rid, c, nu)        # new entries take the default order
sim.edit.set_reaction_kind(ni, rid, "lhhw")                         # shared parameters are kept
k = sim.edit.add_reaction_denominator(ni, rid)                      # a second kind of site: k = 2
sim.edit.add_reaction_adsorption_term(ni, rid, k)
sim.edit.set_reaction_effectiveness(ni, "Methanation", "thiele", "CarbonMonoxide")
sim.edit.rename_reaction(ni, rid, "CO methanation")
sim.edit.set_stoichiometric_coefficient(ni, rid, "Water", 0)       # 0 removes the entry and its order
sim["adsorbent[Ni catalyst].reaction[CO methanation].rate.pre_exp_factor"] = 1e2
sim.edit.remove_reaction(ni, rid)
```

| Cascade (C++, `sim.edit.*`) | Effect |
|---|---|
| `AddReaction` (`add_reaction(adsorbent, name="", kind="power_law")`) | A reaction with an empty stoichiometry, the partial-pressure basis and a constant effectiveness. An empty name gives "Reaction N"; a name the solid already has is made unique. Returns the reaction ID. |
| `RemoveReaction` (`remove_reaction`) | Remove a reaction. IDs are not reused. |
| `RenameReaction` (`rename_reaction`) | Refused for an empty name or a name another reaction of the solid has. |
| `SetReactionKind` (`set_reaction_kind`) | A new rate law; the parameters the two kinds share keep their values. |
| `SetStoichiometricCoefficient` (`set_stoichiometric_coefficient`) | One coefficient. A new entry gets the default order ($-\nu$ for a reactant, 0 for a product); a changed coefficient keeps the order. 0 removes the entry and its order. A Thiele key reactant that stops being a reactant is cleared. Refused for a component the deck does not have. `phase="adsorbed"` sets the entry of the adsorbed species and seeds or prunes its reference capacity; refused on a Thiele reaction (*New in 0.19.*). |
| `SetReactionBasis` (`set_reaction_basis`) | `partial_pressure` or `concentration`. |
| `SetReactionEffectiveness` (`set_reaction_effectiveness`) | `constant`, or `thiele` with a key reactant (empty: the first reactant). |
| `SetReactionStepScope` (`set_reaction_step_scope(adsorbent, reaction, "all" \| "listed")`) | The steps of the reaction: every step, or the listed ones. *New in 0.19.* |
| `SetReactionStepActive` (`set_reaction_step_active(adsorbent, reaction, step, active=True)`) | Run the reaction in a step, or not. The scope becomes `listed`. Refused for an unknown step. *New in 0.19.* |
| `AddReactionDenominator` / `RemoveReactionDenominator` | The denominators of an `lhhw` rate, from 1. The last one cannot be removed. |
| `AddReactionAdsorptionTerm` / `RemoveReactionAdsorptionTerm` | The terms of denominator `k`, from 1. |

The LHHW cascades are refused for a rate that is not `lhhw`. The reaction KPIs name components, not reactions, so these edits do not change them. Removing a component removes it from the reaction KPIs.

### Start-up of fast reactions

!!! note "New in 0.9"
    The Jacobian treatment of reaction mole fractions below and the `REACTION_STIFF` run-health warning are not
    in 0.8. In 0.8 a fast reaction started from a bed without its products can fail with "too much work".

A catalyst often converts many times more than the flow brings: a steam-reforming catalyst at 450 °C can
react 10<sup>4</sup> to 10<sup>6</sup> times the methane fed, so the gas reaches equilibrium within
microseconds of meeting the catalyst. This is stiff, and the integrator (BDF) handles stiffness with long
steps only when its iteration matrix holds the reaction's coupling correctly.

Start-up is where that is hardest. A bed that holds no product yet (steam and argon before a methane feed)
has components whose mole fractions sit far below their absolute tolerance (10<sup>-8</sup>): the products,
and the reactants ahead of their front. The rate laws clip each activity at 0 and floor an activity raised
to a negative power (`kMinActivityBar`, 10<sup>-10</sup> bar; `kMinActivityConcentration`, 10<sup>-6</sup>
mol/m³), and several kinetics raise a product to a negative power (H<sub>2</sub> at −2.5 in the Xu-Froment
steam-reforming rate). The difference quotients of the Jacobian perturb each mole fraction by its error
weight, about 10<sup>-8</sup>, in the direction it is moving. For a mole fraction far below that:

- a falling mole fraction is perturbed below zero, where the rate is clipped, so even a linear term's slope
  is underestimated by the ratio of the mole fraction to the perturbation;
- a power below 1 has an unbounded slope at zero, and the secant across 10<sup>-8</sup> is far flatter than
  the tangent (25 times for y<sup>−2.5</sup> at y = 10<sup>-9</sup>).

The Newton iteration then fails to converge on the fast reaction and the integrator keeps its step at the
reaction's time scale: a run that should take a second takes minutes, or fails with "too much work".

The engine therefore treats the mole fraction of every component that a reaction in the cell involves (its
stoichiometry, an order or an exponent of its rate law) specially in the Jacobian: it is perturbed away from
zero whenever the usual perturbation would cross it, and, when the rate raises it to a power below 1, by
10<sup>-4</sup> of its own value (or of the activity floor's mole fraction for a negative power) when that is
smaller. Decks without reactions, and every other unknown, keep the usual perturbation bit for bit. The
`expression` kind cannot report its powers; its components are perturbed away from zero only.

On a Xu-Froment steam-reforming bed (three reversible LHHW rates, 3.94 % CH<sub>4</sub>, steam to carbon 4,
0.1 % H<sub>2</sub> in argon at 450 °C and 1.5 bar, a 4.2 cm bed fed for 1200 s,
`core/test/integration/test_reaction_startup.cpp`), started from steam and argon only:

| Start | Wall time | Steps | Newton convergence failures |
|---|---|---|---|
| Steam and argon, usual perturbation (0.8) | 52 s | 11 600 | 5 522 |
| Steam and argon, reaction treatment | 0.7 s | 509 | 20 |
| Gas at the equilibrium of the feed | 0.23 s | 123 | 0 |

The outlet methane conversion before breakthrough is the same from either start, and equals the gas-phase
equilibrium of the feed (0.529).

#### When the step still collapses

When a reaction still holds the step far below the flow's time scale, the run-health warning
[`REACTION_STIFF`](run-health.md#reaction_stiff) names the reaction and the component whose near-zero mole
fraction drives it. Remedies, from the least intrusive:

- **Start the bed nearer the reaction's state.** Give the initial gas (`initial.y[<Component>]`) a little of
  the product the warning names, or set it to the gas-phase equilibrium of the feed at the bed's temperature
  and pressure: the first breakthrough is then the reacted gas at once. Decks of fast reforming catalysts that
  fail from a product-free bed run in seconds from the equilibrium gas.
- **Put a trace of the product in the feed** (0.1 % H<sub>2</sub> in a reformer feed is common practice for
  this reason).
- **Check the rate law.** A negative order on a component that is absent at the inlet makes the rate grow
  without bound as the component goes to zero, up to the activity floor; make sure the orders, the
  denominator exponents and the units of the constants (bar, not Pa, on the partial-pressure basis) are those
  of the source.

## Validation

The reaction models are validated against the reverse-flow catalytic oxidation of lean methane of Fernández et al. (2015): the light-off of a Pd monolith catalyst, the axial temperature profiles of a bench reverse-flow reactor and its ignition/extinction map. See [Validation](validation.md#fernandez-2015). The steady catalytic bed is the bundled example `Fernandez2015_LightOff`.

The reactions of the adsorbed phase and the per-step scope are validated against the cyclic CO<sub>2</sub> capture and methanation on a NiRu–Ca/Al dual-function material of Dolat et al. (2025): the CO<sub>2</sub> breakthrough at 380 °C and the CH<sub>4</sub>, H<sub>2</sub>O and CO<sub>2</sub> outlet of the hydrogenation step at 220, 300 and 380 °C. See [Validation](validation.md#dolat-2025). The chained three-step cycle is the bundled example `Dolat2025_DFM_Cycle`.

!!! note "New in 0.19"
    The example decks `Fernandez2015_LightOff` and `Dolat2025_DFM_Cycle`.
