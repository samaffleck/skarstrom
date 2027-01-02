## Kinetic Rate Models

<!-- doc-setup
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
ads = sim.adsorbents["13X"]
-->

This page gives the rate models that move the adsorbed loading towards the isotherm, and the model of the mass-transfer coefficient: the resistances in series, the capacity factor, the presets and the switches. Read [Isotherm Models](isotherms.md) first: the rate model uses the equilibrium loading $q_i^*$ that the isotherm gives. The film correlations and the molecular diffusivity are on [Transport Correlations](transport-correlations.md).

The **isotherm** sets the equilibrium loading $q_i^*$. The **rate model** sets how fast the actual adsorbed loading $q_i$ moves towards $q_i^*$. Together they make the adsorption source term of the [mass](mass-balance.md) and [energy](energy-balance.md) balances.

Each component of each adsorbent has a **rate model** (the law, below) and one **coefficient model**. The coefficient model gives the coefficient $k_i$ of the law from mass-transfer resistances in series ([Mass Transfer Coefficient](#mass-transfer-coefficient)). Each resistance has a switch.

| Item | File and function |
|---|---|
| Rate laws, coefficient model, capacity factor | `core/include/adsim/equations/mass_transfer_model.h`, `core/src/equations/mass_transfer_model.cpp` |
| Kind descriptors, preset tags, parameter units, defaults and bounds | `core/src/objects/model_kinds.cpp` (`RateModels`, `RateCoefficients`) |
| Switch and preset edits | `core/src/objects/deck_edit.cpp` (`SetMassTransferKind`, `SetMassTransferResistance`, `SetCapacityFactorMode`) |
| Display equation | `MassTransferEquationLatex` (deck view, `core/src/objects/deck_view.cpp`) |
| Python | `Adsorbent.set_rate_model`, `Adsorbent.set_rate_resistance`, `sim.adsorbents[A].kinetics[C]` (`python/src/skarstrom/model.py`) |

### Symbols

| Symbol | Description | Unit |
|--------|-------------|------|
| $q_i$ | Actual adsorbed loading of component $i$ | mol kg⁻¹ |
| $q_i^*$ | Equilibrium loading (from the isotherm) | mol kg⁻¹ |
| $k_i$ | Coefficient of the rate law | s⁻¹ (LDF); kg mol⁻¹ s⁻¹ (LDF2) |
| $k_{i,1}$, $k_{i,2}$ | Coefficients of the fast and the slow site (dual-rate LDF) | s⁻¹ |
| $\varphi$ | Fast-site fraction (dual-rate LDF) | - |
| $K$ | Capacity factor | - |
| $k_f$ | Film mass-transfer coefficient | m s⁻¹ |
| $D_{m,i}$, $D_{K,i}$, $D_{B,i}$ | Molecular, Knudsen and Bosanquet diffusivity of component $i$ | m² s⁻¹ |
| $D_{c,i}$ | Micropore (crystal) diffusivity | m² s⁻¹ |
| $r_p$, $r_f$, $\ell$ | Sphere radius, cylinder radius, slab half-thickness | m |
| $d_p$ | Particle diameter of the layer | m |
| $c_i$ | Gas concentration of component $i$ | mol m⁻³ |
| $\rho_p$ | Particle density (`solid_density` of the adsorbent) | kg m⁻³ |

---

## Rate Models

The rate model is the tag `ldf`, `ldf2` or `dual_rate_ldf` (the `model` argument of `set_rate_model`).

### Linear Driving Force (1st Order)

Tag `ldf`. The first-order linear driving force (LDF) model. The uptake rate is proportional to the difference between the equilibrium loading and the actual loading. This is the usual model for PSA/TSA simulations.

$$
\frac{\partial q_i}{\partial t} = k_i \left(q_i^* - q_i\right)
$$

### Linear Driving Force (2nd Order)

Tag `ldf2`. A quadratic driving force, sometimes used for strongly non-linear uptake. The engine uses the form that keeps the sign. Thus the same law also desorbs when $q_i > q_i^*$. (The literal square $(q_i^* - q_i)^2$ is never negative.)

$$
\frac{\partial q_i}{\partial t} = k_i \left(q_i^* - q_i\right)\left|q_i^* - q_i\right|
$$

| Symbol | Description | Unit |
|--------|-------------|------|
| $k_i$ | Mass transfer coefficient | s⁻¹ (1st order); kg mol⁻¹ s⁻¹ (2nd order) |
| $q_i^*$ | Equilibrium adsorbed loading (from the isotherm) | mol kg⁻¹ |
| $q_i$ | Current adsorbed loading | mol kg⁻¹ |

For the 2nd-order law, $k_i$ is the lumped `k` (see [Resistances](#resistances)). The physical resistances give a coefficient in s⁻¹. Thus the deck checks warn when a 2nd-order model has one of them on.

**Where the engine evaluates $q_i^*$.** In each cell and at each residual evaluation, $q_i^*$ is the isotherm of the adsorbent at these conditions:

- the current pressure and gas mole fractions of the cell (on the [isotherm pressure basis](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis) of the component),
- the solid temperature $T_s$ ([Which temperature](isotherms.md#isotherm-models)),
- the [mixing rule](isotherms.md#mixture-loadings-the-mixing-rule-and-iast) of the adsorbent (under IAST, the mixture solution).

The kinds that read the adsorbed water loading use the actual (rate-equation) water loading $q_w$ of the same adsorbent in the cell, not its equilibrium value. The driving force has no film or pore concentration. The resistances have an effect only through $k_i$.

This page uses the same symbols in all sections. $k_i$ is the coefficient of the [rate model](#rate-models), from the [resistances](#mass-transfer-coefficient) that are on. The dual-rate model below has two coefficients, $k_{i,1}$ (fast) and $k_{i,2}$ (slow). Each comes from its own coefficient model.


### Dual-Rate Linear Driving Force

Tag `dual_rate_ldf`. Two first-order LDF sites in parallel that share the equilibrium loading of the component. A fraction $\varphi$ of $q_i^*$ belongs to a fast site, and the remainder belongs to a slow site. Each site moves towards its own share:

$$
\frac{\partial q_{i,1}}{\partial t} = k_{i,1} \left(\varphi\, q_i^* - q_{i,1}\right), \qquad
\frac{\partial q_{i,2}}{\partial t} = k_{i,2} \left((1 - \varphi)\, q_i^* - q_{i,2}\right), \qquad
q_i = q_{i,1} + q_{i,2}
$$

- The loading $q_i$ of the component is the sum of the two sites. The mass and energy balances, the KPIs and the logged *Adsorbed Concentration* use $q_i$. The heat of adsorption applies to the total rate.
- The slow-site loading $q_{i,2}$ is a separate state variable. The engine logs it as *Slow Adsorbed Concentration* (`slow_adsorbed_concentration` in `sim.series` and `sim.profile`).
- The slow site starts in equilibrium with its share, $(1 - \varphi)\, q_i^*$, of the initial loading.

After a step in $q_i^*$ on a clean sorbent, the loading follows two exponentials:

$$
\frac{q_i(t)}{q_i^*} = \varphi \left(1 - e^{-k_{i,1} t}\right) + (1 - \varphi) \left(1 - e^{-k_{i,2} t}\right)
$$

This model gives uptake curves with a fast initial increase and then a slow tail. Stampi-Bombelli et al. (2024) fit such curves with two rates, in the direct-air-capture breakthrough experiments on amine sorbents at 400 ppm CO₂ ([doi:10.1021/acs.iecr.4c01392](https://doi.org/10.1021/acs.iecr.4c01392)).

| Parameter (registry leaf) | Description | Unit | Default |
|---------------------------|-------------|------|---------|
| `split` | Fast-site fraction $\varphi$ of $q_i^*$. The deck checks need $0 < \varphi \le 1$. The registry bounds are 0.01 to 1. | – | 1 |
| coefficient parameters (for example `k`) | Fast-site coefficient $k_{i,1}$ | as the [resistance](#resistances) | |
| `slow_<name>` (for example `slow_k`) | Slow-site coefficient $k_{i,2}$ | as the resistance | the values of the fast site |

- **Two coefficient models.** The slow site has its own coefficient model, with its own [switches](#setting-the-switches), capacity-factor mode and values, because published fits give the two rate constants. With the lumped term alone, the registry paths are `adsorbent[A].kinetics[C].k` ($k_{i,1}$), `adsorbent[A].kinetics[C].slow_k` ($k_{i,2}$) and `adsorbent[A].kinetics[C].split` ($\varphi$).
- **Presets.** A preset (`set_rate_model`, `SetMassTransferKind`) applies to the two sites.
- **New model.** A new dual-rate model starts with the slow site as a copy of the fast site. Thus it behaves like the LDF until you change `split` or the slow coefficient.
- **$\varphi = 1$.** The slow site holds nothing. The model is then exactly the first-order LDF with $k = k_{i,1}$, and the solver adds no unknown for it. The slow-site unknown exists only for components with $\varphi < 1$.
- **Warm start.** A warm start from a state with a different $\varphi$, or with a different rate model, gives a new slow site its share $(1 - \varphi)$ of the total loading. The engine removes a slow site that the deck no longer has, and the total loading keeps the inventory.
- **Constant in a run.** $\varphi$ is one number for each run. It can come from a variable, but not from the local state.

```python
ads.set_rate_model("CO2", "dual_rate_ldf", "constant", k=0.05, slow_k=0.002, split=0.6)
```

---

## Mass Transfer Coefficient

One model gives the coefficient $k_i$ of the LDF models: **mass-transfer resistances in series** (tag `series_resistance`). It has four main resistances, two switches for the pore diffusivity of the macropore term, and a switch for surface diffusion in parallel with the pore diffusion. Each one has its own switch, and the terms that are on add together:

$$
\frac{1}{k_i} = \underbrace{f_\text{film}\thinspace K\thinspace R_\text{film}}_\text{film}
 + \underbrace{K\thinspace R_\text{macro}}_\text{macropore (molecular and/or Knudsen)}
 + \underbrace{R_\text{micro}}_\text{micropore}
 + \underbrace{\frac{1}{k_{L,i}}}_\text{lumped}
$$

- A term that is off adds nothing.
- $K$ is the capacity factor. It multiplies only the gas-side terms (film and macropore). The [capacity-factor mode](#capacity-factor-modes) sets how the engine gets $K$.
- This is the series (Glueckauf) form of the LDF coefficient (Glueckauf, 1955; Ruthven, 1984). Stampi-Bombelli et al. (2024, *Ind. Eng. Chem. Res.* 63, 11637, doi:[10.1021/acs.iecr.4c01392](https://doi.org/10.1021/acs.iecr.4c01392)) use it for direct-air-capture breakthrough curves.

The coefficient kinds of earlier versions (`constant`, `arrhenius`, `macropore`, `macropore_knudsen`, `haynes`, `macropore_capacity`) are now [presets](#presets) of this model. A preset is a set of switches, a mode and a few fixed values.

The switch of each resistance and the capacity-factor mode are registry parameters: `adsorbent[A].kinetics[C].resistances.<tag>` (`true` or `false`) and `adsorbent[A].kinetics[C].capacity_factor_mode`. The [pore-flux closure](#pore-flux-closure) of the molecular diffusion is `adsorbent[A].kinetics[C].pore_flux_closure`. The deck view also shows the [preset](#presets) that the switches agree with, and the [display equation](#display-equation).

### Resistances

The layer gives the geometry:

- **Packed layers** use spheres of radius $r_p = d_p/2$. When the [particle shape](#particle-shape) of the layer is `cylinder`, they use infinite cylinders of radius $r_f = d_p/2$.
- **Structured layers** ([Momentum Balance](momentum-balance.md#structured-layers-laminar-flow-in-channels)) use a slab of half-thickness $\ell$: half the monolith wall, half the laminate sheet, or the washcoat thickness when there is a washcoat.
- The factors 15 (sphere, on the radius), 8 (cylinder, on the radius) and 3 (slab, on the half-thickness) are the linear-driving-force approximation of Glueckauf (1955) for each shape. For the slab terms, refer to Rezaei & Webley (2009, *Chem. Eng. Sci.* 64; see the sources below for the equation and table numbers).

| Switch (`resistances.<tag>`) | Term of $1/k_i$, sphere | Term of $1/k_i$, cylinder | Term of $1/k_i$, slab | Definitions |
| --- | --- | --- | --- | --- |
| `film` (external film) | $f_\text{film}\thinspace\dfrac{K\thinspace r_p}{3\thinspace k_f}$ | $f_\text{film}\thinspace\dfrac{K\thinspace r_f}{2\thinspace k_f}$ | $f_\text{film}\thinspace\dfrac{K\thinspace\ell}{k_f}$ | $k_f = \mathrm{Sh}\thinspace D_{m,i}/d_p$ (sphere, cylinder), $\mathrm{Sh}\thinspace D_{m,i}/D_h$ (slab) |
| `macropore` (macropore diffusion) | $\dfrac{K\thinspace\tau\thinspace r_p^2}{15\thinspace\varepsilon_p D}$ | $\dfrac{K\thinspace\tau\thinspace r_f^2}{8\thinspace\varepsilon_p D}$ | $\dfrac{K\thinspace\tau\thinspace\ell^2}{3\thinspace\varepsilon_p D}$ | $D = D_{m,i}$ (molecular only), $D_{K,i}$ (Knudsen only) or $D_{B,i}$ (both) |
| `molecular` (molecular diffusion; only with `macropore` on) | changes the macropore term | changes the macropore term | changes the macropore term | $D_{m,i}$: the local molecular diffusivity of component $i$, or the constant `molecular_diffusion_coefficient`; with the `stagnant` [pore-flux closure](#pore-flux-closure), $D_{S,i} = D_{m,i}/S_i$ |
| `knudsen` (Knudsen diffusion; only with `macropore` on; gas only) | changes the macropore term | changes the macropore term | changes the macropore term | $D_{K,i} = \tfrac{2}{3}\thinspace r_\text{pore}\sqrt{\dfrac{8RT}{\pi M_i}}$; with `molecular` on too, $\dfrac{1}{D_{B,i}} = \dfrac{1}{D_{K,i}} + \dfrac{1}{D_{m,i}}$ (`stagnant` closure: $\dfrac{S_i}{D_{m,i}}$ in place of $\dfrac{1}{D_{m,i}}$) |
| `surface` (surface diffusion; only with `macropore` on) | $\dfrac{K\thinspace\tau\thinspace r_p^2}{15\left(\varepsilon_p D + \tau K D_{s,i}\right)}$ in place of the macropore term | $\dfrac{K\thinspace\tau\thinspace r_f^2}{8\left(\varepsilon_p D + \tau K D_{s,i}\right)}$ | $\dfrac{K\thinspace\tau\thinspace\ell^2}{3\left(\varepsilon_p D + \tau K D_{s,i}\right)}$ | $D_{s,i} = D_{s0}\thinspace e^{-E_s/RT}$; $D_{s,i} = D_{s0}$ when $E_s = 0$ |
| `micropore` (micropore diffusion) | $\dfrac{r_c^2}{15\thinspace D_{c,i}}$ | the same | the same | $D_{c,i} = D_{c0}\thinspace e^{-E_{a,c}/RT}$ |
| `lumped` (lumped coefficient) | $\dfrac{1}{k_{L,i}}$ | the same | the same | $k_{L,i} = k\thinspace e^{-E_a/RT}$; $k_{L,i} = k$ when $E_a = 0$ |

Before 0.12, the macropore term always used molecular diffusion. A deck from an earlier version loads with `molecular` on wherever `macropore` is on, so its results do not change. With `molecular` off and `knudsen` on, the pore diffusivity is $D_{K,i}$ alone. A liquid deck refuses the `knudsen` term: a pore filled with liquid has no Knudsen regime.

**Surface diffusion.** The adsorbed phase can also move along the pore walls. With the switch `surface` on, this flux acts in parallel with the pore-gas flux of the macropore term. The two fluxes are added at local equilibrium between the pore gas and the adsorbed phase, and Glueckauf's argument then gives the macropore term in the table. In the form of an LDF constant:

$$
k_\text{macro} = \frac{c}{R^2}\left(\frac{\varepsilon_p\thinspace D}{\tau\thinspace K} + D_{s,i}\right),
$$

with $c/R^2 = 15/r_p^2$ (sphere), $8/r_f^2$ (cylinder) or $3/\ell^2$ (slab). $K$ is the capacity factor of the [capacity-factor mode](#capacity-factor-modes). $\rho_p$ is the particle density (`solid_density`, pores included), so the term has no $(1-\varepsilon_p)$ factor. $D_{s,i}$ is one **effective** surface diffusivity: a surface tortuosity, if any, is in its value. It has the leaves `surface_diffusivity` ($D_{s0}$) and `surface_activation_energy` ($E_s$). With $E_s = 0$ it is constant. A concentration dependence of $D_s$ (for example the Darken factor) is not in the engine.

- With $D_{s0} = 0$ the coefficient is the same double as with `surface` off, in every form of the model.
- A negative `surface_diffusivity` is a deck error.

!!! note "New in 0.24"
    The switch `surface` and the leaves `surface_diffusivity` and `surface_activation_energy` (also `slow_surface_diffusivity` and `slow_surface_activation_energy`). A deck from an earlier version loads with `surface` off, so its results do not change.

**The engine does not model viscous flow in the macropores.** The pore diffusivity is molecular, Knudsen or Bosanquet. There is no Poiseuille term.

- An additive viscous diffusivity $B_0 P/\mu$, with $B_0 = r_\text{pore}^2/8$, is wrong for an isobaric step. In a particle at uniform pressure, no pressure gradient drives viscous flow, and the uptake is a diffusion of composition only. In the cases that were checked, the additional term would increase the uptake rate by up to a factor of 47, with no physical basis.
- A viscous term is important in a particle where the pressure changes, as in a fast pressure swing with large pores. The ratio of viscous to Knudsen pore transport is $\dfrac{B_0 P/\mu}{D_K} = \dfrac{r^2 P/(8\mu)}{\tfrac{2}{3}\thinspace r\bar v} = \dfrac{3\thinspace r\thinspace P}{16\thinspace\mu\thinspace\bar v}$, with $\bar v = \sqrt{8RT/(\pi M)}$.
- At the start of a run, the engine logs a warning for each component whose macropore term has `knudsen` on and whose ratio is above 0.1. It uses the highest pressure of the deck (the initial pressure and the pressure boundaries), the gas viscosity of the initial state and the `pore_radius`.
- The warning tells you that the model can predict too slow an uptake for a pressure step in that deck. It does not change the results.
- The upper bound of `pore_radius` is 10 µm, because real macropores can be larger than 1 µm.
- The dusty-gas pore model, which has an optional viscous-flow term, is only for the effectiveness factor of a reaction ([Reactions](reactions.md#the-dusty_gas-mode)). The rate models do not use it.

The film coefficient $k_f$ uses the Sherwood number $\mathrm{Sh}$ of the film correlation of the layer (default Wakao and Funazkri; [Transport Correlations](transport-correlations.md#packed-bed-film-correlations)). For a structured layer, it uses the channel Sh and the hydraulic diameter $D_h$ ([Transport Correlations](transport-correlations.md#film-coefficients-in-structured-layers)). The micropore term is that of a spherical crystal in all geometries.

#### Pore-flux closure

The macropore term keeps one scalar pore diffusivity $D_i$ for each component. In a mixture, the molecular part of $D_i$ depends on the net fluxes of the other components. The leaf `kinetics[C].pore_flux_closure` selects the assumption about these fluxes. The registry shows it only while `molecular` is on. Without molecular diffusion, the closure has no effect.

!!! note "New in 0.25"
    The leaves `pore_flux_closure` and `stagnant_fraction_floor` (also `slow_pore_flux_closure` and `slow_stagnant_fraction_floor`). The default `dilute` is the form of earlier versions: a deck that does not set the closure gives the same results.

| `pore_flux_closure` | Molecular part | With `knudsen` on | Exact when |
| --- | --- | --- | --- |
| `dilute` (default) | $D_{m,i}$ | $\dfrac{1}{D_{B,i}} = \dfrac{1}{D_{K,i}} + \dfrac{1}{D_{m,i}}$ | $i$ is a trace ($S_i \to 1$), or the Knudsen limit |
| `stagnant` | $D_{S,i} = \dfrac{D_{m,i}}{S_i}$ | $\dfrac{1}{D_{B,i}} = \dfrac{1}{D_{K,i}} + \dfrac{S_i}{D_{m,i}}$ | the other components have zero net flux (the Stefan problem) |

- $S_i = \sum_{j\ne i} y_j$ is the sum of the mole fractions of the **other** components. It is not $1 - y_i$, because the solver does not impose $\sum_j y_j = 1$.
- $D_{m,i}$ is the local molecular diffusivity or the constant `molecular_diffusion_coefficient`. The closure applies to both.
- The engine applies a smooth floor $f$ (`stagnant_fraction_floor`, default 0.01, bounds 10⁻⁴ to 1) to $S_i$: it uses $f$ for $S_i \le 0$ and $S_i + f\thinspace e^{-S_i/f}$ for $S_i > 0$. This value is at least $f$ and has a continuous first derivative. From $S_i \ge 10 f$ it differs from $S_i$ by less than 5 × 10⁻⁶ relative.
- **Pure component ($S_i \to 0$).** With `knudsen` on, $D_i \to D_{K,i}$ (within $f D_{K,i}/D_{m,i}$): a pure gas has no molecular resistance to its own net flow. Without `knudsen`, $D_i \to D_{m,i}/f$, a large value that only the floor limits. The engine logs a deck warning at the start of the run when the closure is `stagnant` and `knudsen` is off. A floor $\le 0$ is a deck error.
- The closure changes only the macropore term. The film term always uses $D_{m,i}$.
- No [preset](#presets) has the `stagnant` closure: the preset becomes `custom`, and each preset sets `dilute`. With `stagnant`, the engine evaluates the coefficient in the series form.
- With `dilute`, the coefficient is the same double as in versions without the closure.

**Basis.** For component $i$ with zero net flux of the others, the Maxwell–Stefan equations with Knudsen diffusion give $1/D_i = 1/D_{K,i} + \sum_{j\ne i} y_j/D_{ij}$ (Krishna and Wesselingh, *Chem. Eng. Sci.* 52 (1997) 861, doi:[10.1016/S0009-2509(96)00458-7](https://doi.org/10.1016/S0009-2509(96)00458-7)). With Wilke's $D_{m,i}$ (above), $\sum_{j\ne i} y_j/D_{ij} = S_i/D_{m,i}$. For two components, $D_{m,i} = D_{12}$. The `dilute` form is the same with $S_i = 1$, the trace limit. For a binary in the isobaric dusty-gas model with Graham's law, $1/D_A = 1/D_{K,A} + (1 - \alpha\thinspace y_A)/D_{AB}$ with $\alpha = 1 - \sqrt{M_A/M_B}$ (Mason and Malinauskas, *Gas Transport in Porous Media: The Dusty-Gas Model*, 1983; the equation number is *not confirmed*, checked: the full text was not available). $\alpha = 0$ is `dilute` and $\alpha = 1$ is `stagnant`. A scalar $D_i$ is exact only in the Knudsen limit, for one component, for a trace, or for an assumed ratio of the fluxes. The engine does not have a matrix (multicomponent) LDF.

**When it matters.** The closure is important where the diffusing component is not dilute and the others have little net flux:

- CO₂-rich gas in the evacuation step of a VSA: at $y_i = 0.9$ in the molecular regime, `stagnant` gives a $D_i$ 10 times that of `dilute`.
- The product end of an O₂ or N₂ PSA, and a pressurisation with a pure gas.

In the Knudsen regime ($D_{K,i} \ll D_{m,i}$), the two closures give almost the same $D_i$.

**Dusty-gas reference.** The unit test `core/test/unit/test_pore_flux_closure_dgm.cpp` solves the binary dusty-gas model (with viscous flow) in a steady slab and compares the scalar closures with it.

- Gas: CO₂ (A) and N₂ (B) at 298.15 K, $D_{AB} = 1.65 \times 10^{-5}$ m² s⁻¹ at 1 bar, $\mu = 1.78 \times 10^{-5}$ Pa s, $\varepsilon_p/\tau = 1$, $B_0 = r_\text{pore}^2/8$.
- End compositions $y_A$ = 0.10 and 0.00, 0.55 and 0.45, 0.95 and 0.85 (the mean $\bar y_A$ in the table).
- **Closed slab:** B has zero net flux, as an inert carrier in a particle that takes up A. **Open slab:** the two faces are at equal pressure and both fluxes are free (a Wicke–Kallenbach cell), near the equimolar counter-diffusion of Graham's law.
- The error is the slab mean of $D_\text{closure}/D_\text{ref} - 1$. $D_\text{ref} = -RT N_A/(\mathrm{d}p_A/\mathrm{d}z)$ is the local scalar diffusivity that gives the dusty-gas flux. The engine also evaluates $D_i$ from the local state of each cell.
- The errors depend on $r_\text{pore}$ and $P$ only through $r_\text{pore} P$. The table is at 1 bar. At pressure $P$, read the row of $r_\text{pore} P/(1\text{ bar})$.

| $r_\text{pore}$ at 1 bar | $D_{K,A}/D_{AB}$ | Closed, $\bar y_A$ = 0.05: dilute / stagnant | 0.5 | 0.9 | Open, $\bar y_A$ = 0.05: dilute / stagnant | 0.5 | 0.9 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 nm | 0.015 | −0.1 % / −0.01 % | −0.9 % / −0.1 % | −1.6 % / −0.3 % | +0.02 % / +0.09 % | +0.2 % / +1.0 % | +0.3 % / +1.7 % |
| 10 nm | 0.15 | −0.8 % / −0.1 % | −7.9 % / −1.3 % | −14 % / −2.4 % | +0.2 % / +0.8 % | +1.7 % / +8.9 % | +3.0 % / +17 % |
| 100 nm | 1.5 | −3.5 % / −0.5 % | −35 % / −6.5 % | −64 % / −18 % | +0.8 % / +3.9 % | +7.7 % / +54 % | +14 % / +150 % |
| 1 µm | 15 | −5.0 % / −0.3 % | −50 % / −4.7 % | −90 % / −30 % | +1.2 % / +6.3 % | +12 % / +111 % | +21 % / +708 % |
| 10 µm | 150 | −5.1 % / −0.04 % | −50 % / −0.7 % | −91 % / −6.6 % | +1.3 % / +6.6 % | +13 % / +124 % | +23 % / +1158 % |

- **Closed slab** (the uptake of an adsorbing component from an inert carrier): `stagnant` is the better closure everywhere. Without viscous flow it is exact, with or without Knudsen diffusion; the test checks this to 10⁻⁹. Its remaining error comes from viscous flow, which the engine does not model (−30 % at 1 µm and $\bar y_A$ = 0.9). `dilute` underestimates $D_A$ by up to 91 %.
- **Open slab** (counter-diffusion at uniform pressure): `dilute` is the better closure, with an error of at most +23 %. `stagnant` overestimates $D_A$ by up to a factor of 12.6 at $\bar y_A$ = 0.9.
- In a particle where all components adsorb and exchange, the ratio of the fluxes is between these two cases. Select the closure from the net flux of the other components.
- The test also adds the single-component viscous term $B_0 P/\mu$ to each closure. These forms are wrong by a factor of 4.6 or more from 1 µm at 1 bar ([no viscous flow](#resistances) in the engine).

#### Particle shape

A packed layer holds spheres (`sphere`, the default and the shape of every deck from a version before 0.9) or extrudates and fibres (`cylinder`). The shape is the layer leaf `layer[L].particle_shape`. The deck edit `SetParticleShape` changes it, and the deck view shows it as the layer field `particle_shape`.

- The layer keeps one size field, `particle_diameter`. For a cylinder, it is the extrudate (fibre) diameter $d_p = 2 r_f$.
- The engine uses an infinitely long cylinder: the end faces are not in the diffusion geometry. This is a good approximation for extrudates that are several diameters long.

Only the diffusion geometry of the rate coefficient follows the shape:

| | Sphere (radius $r_p$) | Infinite cylinder (radius $r_f$) | Slab (half-thickness $\ell$) |
| --- | --- | --- | --- |
| LDF constant, $k = c\thinspace D/R^2$ | 15 | 8 | 3 |
| Volume-to-surface ratio $V/S$ (film term) | $r_p/3$ | $r_f/2$ | $\ell$ |

The constant comes from the assumption of Glueckauf (1955) of a parabolic profile in the particle, $q(r) = a + b\thinspace r^2$. For a cylinder, the mean is $\bar q = a + b R^2/2$. The flux through the surface gives $d\bar q/dt = (2/R)\thinspace D\thinspace(\partial q/\partial r)_R = 4 D b$. With $q_s - \bar q = b R^2/2$, this is $d\bar q/dt = (8 D/R^2)(q_s - \bar q)$. The same steps give the factor 15 for a sphere ($\bar q = a + 3bR^2/5$), and 3 for a slab.

Other parts of the model:

- The pressure drop (Ergun, Kozeny–Carman, Blake–Kozeny), the axial dispersion and the packed-bed film correlations (Sh and Nu) continue to use $d_p$ as an equivalent-sphere diameter. This includes the length of the Reynolds and the Sherwood numbers.
- The specific surface area follows the shape: $a_v = 6(1-\varepsilon_b)/d_p$ for spheres and $a_v = 4(1-\varepsilon_b)/d_p$ for infinite cylinders of diameter $d_p$ (end faces not counted). The gas–solid heat transfer ($h\thinspace a_v$) and the packed hydraulic diameter $D_h = 4\varepsilon_b/a_v$ use it.
- The engine has no pressure-drop correlation for a specific shape.
- A structured layer ignores the particle shape.

#### Core-shell pellets

!!! note "New in 0.32"
    The layer inputs `core_radius_ratio`, `core_density` and `core_heat_capacity`.

A core-shell pellet is a sphere of radius $r_p$ with an inert, non-porous core of radius $R_c$. The adsorbent is the porous shell between $R_c$ and $r_p$. The path of diffusion is shorter than in a plain pellet of the same size. The pressure drop does not change, because the outside of the pellet does not change.

| Path | Symbol | Unit | Registry bounds | Default |
| --- | --- | --- | --- | --- |
| `layer[L].core_radius_ratio` | $\kappa = R_c/r_p$ | – | 0 to 0.95 (the run accepts $0 \le \kappa < 1$) | 0 (no core) |
| `layer[L].core_density` | $\rho_c$ | kg m⁻³ | 500 to 10000 | not set (0) |
| `layer[L].core_heat_capacity` | $C_{p,c}$ | J kg⁻¹ K⁻¹ | 100 to 2000 | not set (0) |

- `particle_diameter` stays the outer diameter of the pellet.
- All the properties of the adsorbent stay those of the **shell material**: `solid_density`, `heat_capacity`, `particle_void_fraction`, the isotherm (mol per kg of shell) and the kinetics.
- With a core, you must give the core density and the core heat capacity. They have no default.
- Without a core, the engine does not use the two core properties, and a saved deck does not hold the three inputs.

```python
cored = skarstrom.examples.Perez2019_A.load()
layer = cored.layers[0]
layer.core_radius_ratio = 0.6       # the core is 0.6 of the pellet radius
layer.core_density = 3900           # [kg/m3]
layer.core_heat_capacity = 880      # [J/(kg-K)]
print(cored.run(cycles=2).status)
```

**Rate coefficient.** The macropore and surface terms use the factor $F(\kappa)$ in place of 15, on the outer radius $r_p$ (`ShellLdfFactor` in `core/include/adsim/objects/porous_media.h`):

$$
k = F(\kappa)\thinspace\frac{D}{r_p^2}, \qquad F(\kappa) = \frac{15\thinspace(1 + \kappa + \kappa^2)}{(1-\kappa)^2\thinspace(1 + 3\kappa + 6\kappa^2 + 5\kappa^3)}
$$

| $\kappa$ | $\kappa^3$ | $F$ | $F/15$ | $3/(1-\kappa)^2$ |
| --- | --- | --- | --- | --- |
| 0 | 0.000 | 15 | 1.00 | 3.0 |
| 0.2 | 0.008 | 15.5 | 1.03 | 4.7 |
| 0.4 | 0.064 | 18.7 | 1.25 | 8.3 |
| 0.5 | 0.125 | 22.7 | 1.51 | 12.0 |
| 0.6 | 0.216 | 30.4 | 2.03 | 18.7 |
| 0.7 | 0.343 | 47.1 | 3.14 | 33.3 |
| 0.8 | 0.512 | 93.4 | 6.22 | 75.0 |
| 0.9 | 0.729 | 333.1 | 22.20 | 300.0 |
| 0.95 | 0.857 | 1263 | 84.19 | 1200.0 |

The film term uses the shell volume for each outer surface, $V/S = (1-\kappa^3)\thinspace r_p/3$. The micropore term and the lumped coefficient do not change. Write a lumped `k` for the pellet that you have: the engine does not correct it for the core.

**Derivation.** This is a derivation from the linear driving force assumption, not a formula from a paper. The assumption is an uptake rate that is equal at each point of the shell. With $x = r/r_p$:

1. The balance of the shell is $\dfrac{D}{r_p^2}\thinspace\dfrac{1}{x^2}\dfrac{d}{dx}\left(x^2\thinspace\dfrac{dq}{dx}\right) = s$, with $s = d\bar q/dt$. The core is impermeable: $dq/dx = 0$ at $x = \kappa$. At the surface, $q(1) = q_s$.
2. One integration gives $\dfrac{dq}{dx} = \dfrac{s\thinspace r_p^2}{3D}\left(x - \dfrac{\kappa^3}{x^2}\right)$.
3. A second integration gives $q_s - q(x) = \dfrac{s\thinspace r_p^2}{3D}\left[\dfrac{1 - x^2}{2} + \kappa^3\left(1 - \dfrac{1}{x}\right)\right]$.
4. The mean over the shell volume is $q_s - \bar q = \dfrac{3}{1-\kappa^3}\displaystyle\int_\kappa^1 (q_s - q)\thinspace x^2\thinspace dx = \dfrac{s\thinspace r_p^2}{D}\thinspace\dfrac{1 - 5\kappa^3 + 9\kappa^5 - 5\kappa^6}{15\thinspace(1-\kappa^3)}$.
5. Thus $F = \dfrac{15\thinspace(1-\kappa^3)}{1 - 5\kappa^3 + 9\kappa^5 - 5\kappa^6}$. The factors $(1-\kappa)^3$ of the denominator and $(1-\kappa)$ of the numerator give the form above.

The limits are $F(0) = 15$, the sphere, and $F \to 3/(1-\kappa)^2$ for a thin shell, the slab of half-thickness $r_p - R_c$. The slowest mode of the diffusion equation in the shell decays at the rate $\lambda^2 D/r_p^2$, where $\lambda$ is the first positive root of $\tan[\lambda(1-\kappa)] = -\kappa\lambda$. $F$ is 15/π² = 1.52 times this rate for the sphere. The ratio decreases to 12/π² = 1.22 for the thin shell. Thus the linear driving force has a smaller error for a shell than for a plain sphere. `core/test/unit/test_core_shell.cpp` compares $F$ and the decay rate with a finite-volume solution of the shell.

**Whole-pellet properties.** With $\phi = \kappa^3$ and the subscript $s$ for the shell material (the [mixture](mixed-layers.md#mixing-rules) of the solids of the layer):

$$
\varepsilon_p = (1-\phi)\thinspace\varepsilon_{p,s}, \qquad
\rho_p = (1-\phi)\thinspace\rho_s + \phi\thinspace\rho_c, \qquad
C_{ps} = \frac{(1-\phi)\thinspace\rho_s\thinspace C_{ps,s} + \phi\thinspace\rho_c\thinspace C_{p,c}}{\rho_p}
$$

| Quantity | Basis with a core | Function or parameter |
| --- | --- | --- |
| Loading $q$, isotherm, rate of uptake, rate of a reaction | kg of shell | `GetAdsorbentBulkDensities` |
| Adsorbed phase in the mass and energy balances | Shell mass per bed volume, $(1-\varepsilon_b)(1-\phi)\rho_s$ | `GetAdsorbentBulkDensity` |
| $\rho_p$ and $\varepsilon_p$ inside the capacity factor $K$ | Shell material | `solid_density`, `macropore_void_fraction` |
| Gas in the pores (total voidage) | Whole pellet, $(1-\phi)\thinspace\varepsilon_{p,s}$ | `GetEffectiveParticleVoidFraction` |
| Heat capacity of the bed, [approach to fluidisation](momentum-balance.md#approach-to-fluidisation) | Whole-pellet bulk density, $\rho_b = (1-\varepsilon_b)\thinspace\rho_p$ | `GetBulkDensity` |
| Solid thermal conductivity | Shell material | `GetEffectiveThermalConductivity` |
| Pressure drop, dispersion, $a_v$, Sh and Nu | Outer diameter $d_p$, no change | `particle_diameter` |
| `productivity_mass`, the adsorbent mass of the bed (`adsorbent_mass`), `carbon_use_rate` | kg of whole pellet, core included | `GetAdsorbentMass` |
| Space-time yield of a catalyst | kg of shell | [Reaction KPIs](performance-metrics.md#reaction-kpis) |
| Adsorbent cost (`cost.adsorbent[A].cost_per_kg`), embodied emissions (`emissions.adsorbent[A]`) | kg of shell. The core has no cost and no emissions. | `GetAdsorbentBulkDensities` |

**Limits of the model:**

- The pellet has one temperature. The engine does not calculate the conduction of heat between the core and the shell.
- The solid conductivity is that of the shell. For a core that conducts well, give `thermal_conductivity` the value of the whole pellet.
- The core belongs to the layer. All the pellets of a layer have the same core. Thus core-shell pellets and plain beads cannot be in one mixed layer. Use two layers, or an average pellet.
- Cylinders and structured layers cannot have a core: the run stops with an error.
- The `thiele` and `dusty_gas` [effectiveness factors](reactions.md#effectiveness-factor) are those of a full sphere. With a core, the run stops with an error. Use `constant`.
- The core does not adsorb and has no pores. For a porous inert core, this model does not apply.

**An equivalent plain pellet.** A plain pellet gives the same run if you convert each input to the whole pellet by hand. Use this to compare with a code that has no core. With $w = (1-\phi)\rho_s/\rho_p$, the mass fraction of the shell:

| Input | Value for the plain pellet |
| --- | --- |
| `solid_density`, `heat_capacity` | $\rho_p$, $C_{ps}$ (above) |
| `particle_void_fraction`, `macropore_void_fraction` | $(1-\phi)$ times the shell value |
| Each saturation loading of the isotherm | $w$ times the shell value |
| `tortuosity` | $15/F$ times the shell value |
| `surface_diffusivity` | $F/15$ times the shell value |

The loadings of the plain pellet are then per kg of whole pellet, and the adsorbent cost is per kg of whole pellet.

#### Diffusivities, temperatures and porosities

**Molecular diffusivity.** By default (`molecular_diffusion_coefficient` = 0), $D_{m,i}$ is the value that the engine calculates in each cell ([Transport Correlations](transport-correlations.md#molecular-diffusivity-of-each-component)):

- **Gas.** The engine uses the local gas temperature and pressure. In a two-component gas, $D_{m,i}$ is the Chapman–Enskog binary diffusivity $D_{12}$ (the self-diffusivity for one component). With three or more components, it is Wilke's equation over the binary $D_{ij}$, with the mole fractions of the other components as weights: $D_{m,i} = \sum_{j\ne i} y_j \big/ \sum_{j\ne i} (y_j/D_{ij})$. Wilke's equation is the effective diffusivity of $i$ through a stagnant mixture of the others (Wilke 1950). Blanc's law is its limit for a trace of $i$. The [pore-flux closure](#pore-flux-closure) sets how the macropore term uses $D_{m,i}$. This value changes as $1/P$. At an evacuation pressure of 3–10 kPa, it is 10–33 times its value at 1 bar, and so is the macropore coefficient.
- **Liquid.** The engine uses the Wilke–Chang diffusivity of the solute in the solvent, or the constant `fluid.solute_diffusivity[C]` when it is above 0 ([Equation of State](equation-of-state.md#liquid-fluid)). It does not depend on the pressure.

A value above 0 [m² s⁻¹] is a constant $D_m$ for the macropore term, in each cell and at each pressure. Haghpanah et al. (2013) and Estupiñan Perez et al. (2019, Table 1) use $D_m = 1.6 \times 10^{-5}$ m² s⁻¹. The film term always uses the local value, because its Sherwood number comes from the Schmidt number of that same $D_m$.

**Temperatures.** The temperature-dependent parts of $k_i$ use the **gas** temperature $T$ of the cell. These parts are $D_{m,i}$, $D_{K,i}$, $D_{c,i}$, the lumped $k_{L,i}$, and the concentration $c_i = y_i P/(R T)$ of the capacity factor. The engine evaluates the isotherm inside the capacity factor at the solid temperature, as everywhere ([Isotherm Models](isotherms.md)). The two temperatures are different only under [local thermal non-equilibrium](energy-balance.md#local-thermal-non-equilibrium-ltne).

**Two particle porosities.** The $\varepsilon_p$ of the macropore term is the kinetics leaf `macropore_void_fraction`. It is independent of the `particle_void_fraction` of the adsorbent. The gas hold-up of the bed, the [mixing rules](mixed-layers.md) and the [Thiele effectiveness](reactions.md#effectiveness-factor) of a reaction use `particle_void_fraction`. The engine does not copy one value to the other. Set the two values when they describe the same particle.

**State-dependent values.** The engine evaluates the lumped `k` and `activation_energy` in each cell. Thus they can be [expressions](global-variables.md) of the gas temperature `T` of the cell, the pressure `P`, the mole fraction `y` of the component, and user variables.

The parameters are registry leaves with flat names, `adsorbent[A].kinetics[C].<name>`. The registry shows a leaf only while its resistance is on. The model keeps all values, whatever their switches. Thus, if you switch a term off and on again, its values come back.

| Leaf | Resistance | Symbol | Unit | Default |
| --- | --- | --- | --- | --- |
| `film_resistance_factor` | film | $f_\text{film}$ | – | 1 |
| `tortuosity` | macropore | $\tau$ | – | 3 |
| `macropore_void_fraction` | macropore | $\varepsilon_p$ | – | 0.35 |
| `molecular_diffusion_coefficient` | molecular | constant $D_m$ (0: local value) | m² s⁻¹ | 0 |
| `pore_radius` | knudsen | $r_\text{pore}$ | m | 10⁻⁹ |
| `stagnant_fraction_floor` | molecular, `stagnant` [closure](#pore-flux-closure) only | $f$ (floor of $S_i$; bounds 10⁻⁴ to 1) | – | 0.01 *New in 0.25.* |
| `surface_diffusivity` | surface | $D_{s0}$ (effective) | m² s⁻¹ | 10⁻¹⁰ |
| `surface_activation_energy` | surface | $E_s$ | J mol⁻¹ | 0 |
| `crystal_radius` | micropore | $r_c$ | m | 10⁻⁶ |
| `micropore_diffusivity` | micropore | $D_{c0}$ | m² s⁻¹ | 10⁻¹³ |
| `micropore_activation_energy` | micropore | $E_{a,c}$ | J mol⁻¹ | 0 |
| `k` | lumped | $k$ (LDF2: kg mol⁻¹ s⁻¹) | s⁻¹ | 0.5 |
| `activation_energy` | lumped | $E_a$ | J mol⁻¹ | 0 |
| `macropore_void_fraction` | film (listed here only while macropore is off) | $\varepsilon_p$ of $K$ | – | 0.35 |
| `concentration_floor` | film, macropore | $c_\text{floor}$ | mol m⁻³ | 10⁻³ |

These defaults are those of the generic model. A [preset](#presets) that you give to `set_rate_model` starts from its own values (see the presets table).

**Switch rules** (`SetMassTransferResistance`):

1. At least one of film, macropore, micropore and lumped must stay on. The engine refuses a switch that turns off the last one.
2. The engine refuses molecular, Knudsen or surface without macropore.
3. While macropore is on, the engine refuses to switch off the last of molecular and Knudsen.
4. When you switch macropore on with molecular and Knudsen off, the engine also switches molecular on.
5. When you switch macropore off, the engine also switches molecular, Knudsen and surface off.
6. Each time that you switch film, macropore, knudsen, surface or micropore on from off, a parameter of that term that is out of range (for example, a zero from an old deck) gets the default of the table above.

Sources of the terms:

- **Film:** Haynes & Sarma (1973); Ruthven (1984).
- **Macropore:** Glueckauf (1955); Ruthven (1984). With the secant capacity factor: Haghpanah et al. (2013, *Ind. Eng. Chem. Res.* 52, p. 4253, Eqs. 40–41).
- **Knudsen:** Knudsen diffusion in the macropores, alone or in the Bosanquet combination with molecular diffusion; Ruthven (1984), Do (1998).
- **Surface:** surface diffusion in parallel with pore diffusion in a macroporous particle; Ruthven (1984), Do (1998). The engine writes the term with its own capacity factor $K = \rho_p\thinspace\partial q^*/\partial c$ on the particle volume. The equation numbers of the books are *not confirmed* (checked: the full texts were not available). A published case on activated carbon with $D_s$, $\tau$, $\varepsilon_p$ and the isotherm all reported is not in the test suite (none was found that could be checked).
- **Micropore:** Kärger & Ruthven (1992); Farooq & Ruthven (*Chem. Eng. Sci.* 46, 1991, 2213).
- **Lumped:** a fitted LDF coefficient (Glueckauf, 1955), with an optional Arrhenius temperature dependence.
- **Glueckauf (1955):** *Trans. Faraday Soc.* 51, 1540–1551, doi:10.1039/tf9555101540, "Theory of chromatography. Part 10.—Formulæ for diffusion into spheres and their application to chromatography". Crossref confirms the citation. That the paper derives the factors 15, 8 and 3 from a parabolic profile is *not confirmed* (checked: the full text was not available).
- **Slab forms:** Rezaei & Webley (2009, p. 5184, Eq. 6; Table 1, p. 5183). Rezaei and Webley, "Optimum structured adsorbents for gas separation processes", *Chem. Eng. Sci.* 64 (2009) 5182–5191, doi:10.1016/j.ces.2009.08.029: Crossref confirms the title, journal, year and page range. The equation and table numbers are *not confirmed* (checked: the full text was not available).

The books are cited without page numbers.

### Capacity-factor modes

$K$ [-] is the capacity of the particle for the component, divided by the concentration of the gas. With $K$, the film and macropore resistances are those of a solid-phase driving force.

The two modes add the two parts of this capacity: the gas in the macropores ($\varepsilon_p$) and the adsorbed phase. The form comes from the balance of a particle at local equilibrium between the pore gas and the solid:

$$
\left(\varepsilon_p + \rho_p\thinspace\frac{\partial q_i^*}{\partial c_i}\right)\frac{\partial c_i}{\partial t} = \frac{1}{r^2}\frac{\partial}{\partial r}\left(r^2\thinspace\frac{\varepsilon_p D}{\tau}\thinspace\frac{\partial c_i}{\partial r}\right)
$$

Thus $K$ cannot be smaller than $\varepsilon_p$, the value of a component that does not adsorb.

!!! note "Changed in 0.30"
    Earlier versions used $K = \max(\rho_p\thinspace\partial q_i^*/\partial c_i, 1)$ (slope) and $K = \max(\rho_p\thinspace q_i^*/c_i, 1)$ (secant). The limit of 1 had no physical basis. The two forms differ by $\varepsilon_p$ where the adsorbed phase dominates, so a strongly adsorbed component hardly changes.

- $q_i^*$ is in mol kg⁻¹. $c_i = y_i P/(RT)$ is in mol per m³ of gas. $\rho_p$ is the particle density (`solid_density`).
- With a [cubic equation of state](equation-of-state.md#real-gas-cubic-equation-of-state) *(new in 0.21)*, $c_i = y_i C$ with the real concentration $C$ of the cell, and the floor $c_\text{floor}$ applies to this $c_i$. On a liquid deck, $c_i = x_i C$ with $C$ from the liquid equation of state.
- The isotherm inside $K$ reads its own [pressure basis](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis): $y_i P$ by default, $\phi_i y_i P$ on the fugacity basis.
- The mode is the leaf `capacity_factor_mode` (`slope`, `secant`). The default is `slope`. The registry shows this leaf only while film or macropore is on.

| Mode | $K$ | Notes |
| --- | --- | --- |
| `slope` | $\varepsilon_p + \rho_p\thinspace\dfrac{\partial q_i^*}{\partial c_i}$ | The local value from the Glueckauf derivation (Farooq & Ruthven, 1991). The engine uses a forward difference of the isotherm in $c_i$ (relative step 10⁻⁶). Where the slope is not positive, the engine uses the secant. |
| `secant` | $\varepsilon_p + \dfrac{\rho_p\thinspace q_i^*}{c_i}$ | The form of Haghpanah et al. (2013) and of the papers that use their model (for example Estupiñan Perez et al. 2019, SI Eq. S4), with the pore gas added. The papers have $\rho_p\thinspace q_i^*/c_i$ alone. |

!!! warning "Removed in 0.30: the modes `none` and `fixed`"
    The modes `none` ($K = 1$) and `fixed` ($K$ a number, `capacity_factor`) are gone, and `slope` is the default of new models and of the presets `macropore`, `macropore_knudsen` and `haynes`, which had `none`. $K = 1$ says that a particle holds only the gas of its own volume, which is not true for an adsorbent: the film and macropore terms are then too fast by the factor $K$. One number is correct for a linear isotherm only, and there `slope` gives it. A deck of an earlier version with one of these modes loads with `slope`: its results change, and each run logs a warning. For a published rate without a capacity factor, write the lumped coefficient `k` as an [expression](global-variables.md) of $T$ and $P$ (see the deck `Ferreira2015_O2_VPSA_run31`).

The two modes evaluate the isotherm at $\max(c_i, c_\text{floor})$, with each other component at its actual value (under the IAST mixing rule, the IAST mixture loading).

- As $c_i \to 0$, $c_i$ and $q_i^*$ both go to zero, and their ratio goes to the Henry limit. The ratio $c_i/q_i^*$ of the state itself would be a $0/0$ that changes with the error of the solver.
- The floor (default 10⁻³ mol m⁻³, approximately 2.5 Pa of partial pressure at room temperature) keeps the value finite and smooth.
- $\varepsilon_p$ is `macropore_void_fraction`, also when the macropore term is off and only the film term uses $K$. The deck checks need a value in (0, 1]. Thus $K$ is always above 0.
- Where $\rho_p\thinspace q_i^*$ is zero, negative or not finite, $K = \varepsilon_p$.
- For a strongly adsorbed component (CO₂ on 13X at 0.15 bar, $\rho_p q^*/c \approx 500$), the coefficient is orders of magnitude below the value without the capacity factor.

### Display equation

The kinetics entry of the deck view has `equation` (fast site) and `slow_equation` (slow site of a dual-rate model). Each is the LaTeX of the current coefficient model. The engine makes it only from the fragments of the kind descriptor (`MassTransferEquationLatex`), and it makes it again after each edit. The slow site also has `slow_preset`, `slow_resistances`, `slow_capacity_factor_mode` and `slow_equation_slab`.

The equation is always in the series form, also for a single term. The definitions of the terms that are on, and of the mode, follow it. Each definition is on its own line, aligned on the equals sign. With the film term on in a packed layer, the lines after $k_f$ are the Sherwood number of the [film correlation](transport-correlations.md#packed-bed-film-correlations) of the layer, and the Reynolds and Schmidt numbers that it uses. For example, the `haynes` preset on packed spheres with the default Wakao–Funazkri correlation gives

$$
\begin{aligned}\frac{1}{k_i} &= f_{film}\,\frac{K\,r_p}{3\,k_f} + \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} \\ k_f &= \frac{Sh\,D_{m,i}}{d_p} \\ Sh &= 2 + 1.1\,Sc^{1/3}\,Re^{0.6} \\ Re &= \frac{\rho_g\,u\,d_p}{\mu} \\ Sc &= \frac{\mu}{\rho_g\,D_{m,i}} \\ K &= \varepsilon_p + \rho_p\,\frac{\partial q_i^{*}}{\partial c_i}\end{aligned}
$$

and `macropore_capacity` gives

$$
\begin{aligned}\frac{1}{k_i} &= \frac{K\,\tau\,r_p^{2}}{15\,\varepsilon_p\,D_{m,i}} \\ K &= \varepsilon_p + \frac{\rho_p\,q_i^{*}}{c_i}\end{aligned}
$$

The geometry of the display equation:

- If the pellets of the layer have a [core](#core-shell-pellets), the film term has the factor $(1-\kappa^3)$, and the macropore and surface terms have $F$ in place of 15. The definition of $F$ is one of the lines. *New in 0.32.*
- If the adsorbent is in a packed layer, the deck view uses the fragments and the film correlation of that layer (sphere or cylinder). With several packed layers, it uses the first layer that holds the adsorbent.
- If the adsorbent is only in structured layers, the deck view uses the slab fragments.
- If the adsorbent is in the two types of layer, `equation` is the packed form and `equation_slab` is the slab form.
- If the adsorbent is in no layer, the deck view uses the packed form.

### Presets

<a id="constant"></a><a id="arrhenius"></a><a id="macropore-diffusion"></a><a id="macropore-diffusion-with-the-capacity-factor"></a><a id="macropore-knudsen-diffusion"></a><a id="haynes-1973"></a><a id="series-resistance-film-macropore-micropore"></a>

A preset is a name for a set of switches, a mode and some fixed values. The former coefficient kinds are presets. Each kinetics entry of the deck view has the `preset` that its current switches agree with, or `custom`. The engine calculates the preset from the model each time, so it is always current. For example, if you switch film on in a `macropore` model, the preset becomes `custom`. If you switch film off again, it becomes `macropore` again.

| Preset (former kind) | Switches | Mode | Fixed values | Parameters it shows | Start values from `set_rate_model` |
| --- | --- | --- | --- | --- | --- |
| `constant` | lumped | – | $E_a = 0$ | `k` | $k = 0.5$ s⁻¹ |
| `arrhenius` | lumped | – | ($E_a \ne 0$) | `k` ($k_0$; the former `pre_exp_factor`), `activation_energy` | $k = 120$ s⁻¹, $E_a = 10^4$ J mol⁻¹ |
| `macropore` | macropore, molecular | slope | | `tortuosity`, `macropore_void_fraction`, `molecular_diffusion_coefficient`, `concentration_floor` | $\tau = 3$, $\varepsilon_p = 0.35$ |
| `macropore_knudsen` | macropore, molecular, knudsen | slope | | the `macropore` leaves and `pore_radius` | $\tau = 3$, $\varepsilon_p = 0.2$, $r_\text{pore} = 10^{-9}$ m |
| `macropore_capacity` | macropore, molecular | secant | | the macropore leaves and `concentration_floor` | $\tau = 3$, $\varepsilon_p = 0.35$, $c_\text{floor} = 10^{-3}$ mol m⁻³ |
| `haynes` | film, macropore, molecular | slope | $f_\text{film} = 1$, constant $D_m$ = 0 | `film_resistance_factor`, the macropore leaves | $\tau = 3$, $\varepsilon_p = 0.2$ |
| `custom` | any other set | any | | the leaves of each term that is on, and of the mode | |

`set_rate_model(component, model, preset)` replaces the values of the component with the start values of the preset (`RateCoefficients` in `model_kinds.cpp`). Give other values as keyword arguments in the same call. `set_rate_model(component, model, "series_resistance")` gives the generic model with the lumped term only ($k = 0.5$ s⁻¹, $E_a = 0$), unless you also give `resistances=`.

The single-term presets reduce to the forms of the former kinds:

- **constant:** $k_i = k$.
- **arrhenius:** $k_i = k_0\thinspace e^{-E_a/RT}$.
- **macropore:** $k_i = 60\thinspace D_\text{eff}/d_p^2$ with $D_\text{eff} = D\thinspace\varepsilon_p/\tau$ (cylinder: $8\thinspace D_\text{eff}/r_f^2$; slab: $3\thinspace D_\text{eff}/\ell^2$).
- **macropore_knudsen:** the same, with $D = D_{B,i}$.
- **macropore_capacity:** $k_i = \dfrac{c\thinspace\varepsilon_p D_{m,i}}{\tau\thinspace R^2}\left(\varepsilon_p + \dfrac{\rho_p q_i^*}{c_i}\right)^{-1}$, with $c\thinspace/R^2 = 15/r_p^2$ (sphere), $8/r_f^2$ (cylinder) or $3/\ell^2$ (slab). $c_i$ and $q_i^*$ are taken at $\max(c_i, c_\text{floor})$ as in the [secant mode](#capacity-factor-modes).
- **haynes:** $k_i = \left(\dfrac{r_p}{3 k_f} + \dfrac{\tau\thinspace r_p^2}{15\thinspace\varepsilon_p D_{m,i}}\right)^{-1}$ (Haynes & Sarma, 1973).

The engine evaluates each preset with the operations of the former class. Thus the coefficient is the same double.

A preset tag is not a separate kind. The builder, `set_rate_model` and `SetMassTransferKind` accept it as a shortcut that sets the switches, the mode and the fixed values. The deck keeps only the switches and the values.

### Setting the switches

```python
ads.set_rate_model("CO2", "ldf", "haynes", tortuosity=3, macropore_void_fraction=0.35)   # a preset
kin = sim.adsorbents["13X"].kinetics["CO2"]
path = kin.resistances.path("micropore")   # adsorbent[A].kinetics[CarbonDioxide].resistances.micropore
sim[path] = True                           # switch on by path (or kin.resistances.micropore = True)
kin = sim.adsorbents["13X"].kinetics["CO2"]
kin.capacity_factor_mode = "slope"
kin.crystal_radius = 1e-6                  # listed now that micropore is on
print(path, kin.crystal_radius)
```

A custom set in one call:

```python
ads.set_rate_model("CO2", "ldf", "series_resistance", resistances=["film", "macropore", "micropore"],
                   capacity_factor_mode="slope", tortuosity=3, macropore_void_fraction=0.35,
                   crystal_radius=1e-6, micropore_diffusivity=2e-12, micropore_activation_energy=2e4)
ads.set_rate_resistance("CO2", "film", False)   # one switch; site="slow" for the slow site of a dual-rate model
```

In `resistances=`, `macropore` keeps molecular diffusion on (the form of earlier versions). For Knudsen diffusion alone, switch `molecular` off after the call:

```python
ads.set_rate_model("CO2", "ldf", "series_resistance", resistances=["macropore", "knudsen"], pore_radius=2e-9)
ads.set_rate_resistance("CO2", "molecular", False)   # D = D_K alone
```

The `stagnant` [pore-flux closure](#pore-flux-closure), with Knudsen diffusion so that $D_i$ stays finite for a pure component:

```python
ads.set_rate_model("CO2", "ldf", "series_resistance", resistances=["macropore", "knudsen"], pore_radius=5e-8,
                   pore_flux_closure="stagnant", stagnant_fraction_floor=0.01)
kin = ads.kinetics["CO2"]
print(kin.pore_flux_closure, kin.stagnant_fraction_floor)
```

Surface diffusion in parallel with the pore diffusion:

```python
ads.set_rate_model("CO2", "ldf", "series_resistance", resistances=["macropore", "surface"],
                   capacity_factor_mode="slope", surface_diffusivity=1e-9, surface_activation_energy=1.5e4)
print(ads.kinetics["CO2"].surface_diffusivity)
```

When you set a switch or the mode by path, the engine uses the deck edits `SetMassTransferResistance` and `SetCapacityFactorMode`, with their [rules](#resistances). The slow site of a dual-rate model has its own switches, mode and parameters, with the prefix `slow_`: `kinetics[C].slow_resistances.<tag>`, `kinetics[C].slow_capacity_factor_mode` and `kinetics[C].slow_<name>`. The registry shows these leaves for each `dual_rate_ldf` model, also when $\varphi = 1$.

The former path `kinetics[C].pre_exp_factor` (and `slow_pre_exp_factor`) of the `arrhenius` kind still resolves. It is the lumped `k`.

### Migration

Decks saved by earlier versions load unchanged, and their results do not change.

- A deck that stores one of the former coefficient kinds loads as the generic model with the switches of that preset.
- A version-1 `series_resistance` model used a zero parameter to turn a term off. It loads with the switches that those zeros meant.
- The engine saves the deck again in the generic form (deck file format version 2: `kinetics.<C>.coefficient` with `"kind": "series_resistance"`).
- A deck saved before version 3 of `MassTransferResistances` loads with `surface` off. Its results do not change.
- The [pore-flux closure](#pore-flux-closure) and its floor are not in the class version. A version 1 deck file has the keys `Pore_Flux_Closure` and `Stagnant_Fraction_Floor` only when they are not the defaults (`dilute`, 0.01). Thus a deck that does not use them saves as before. A deck without the keys loads with `dilute`. An engine before 0.25 cannot load a deck that has them. A version 2 deck file has the registry leaves `pore_flux_closure` and, with `stagnant`, `stagnant_fraction_floor`.

---

## Which to use for direct air capture

Direct-air-capture sorbents (amine-functionalised resins, aluminas and silicas) at 400 ppm CO₂ are on the steep, Henry-like part of their isotherm, where the capacity factor $K$ is large. Their breakthrough curves show a fast initial front and then a slow tail. Thus:

- **Rate model.** Use [dual-rate LDF](#dual-rate-linear-driving-force) when the measured breakthrough or uptake curve has the tail. $\varphi$ is the fraction of the capacity that loads fast, and $k_{i,1} \gg k_{i,2}$. Stampi-Bombelli et al. (2024, [doi:10.1021/acs.iecr.4c01392](https://doi.org/10.1021/acs.iecr.4c01392)) fit breakthrough curves of amine-functionalised sorbents at DAC conditions with two rates. A single LDF is sufficient when the outlet gets to the feed in one front.
- **Coefficient.** Switch on the physical [resistances](#resistances) (film, macropore, micropore, with $K$ from the isotherm slope) when the rate constants must follow from particle and transport properties, not from a fit. An example is to scale a laboratory column to a different particle size or temperature. Use the lumped term alone (the `constant` [preset](#presets)) when you have fitted values of $k_{i,1}$ and $k_{i,2}$. The slow site can use a different $D_{c,0}$ or $r_c$ from the fast site.

See also Stampi-Bombelli and Mazzotti (2024) on DAC process modelling. The two models reduce to the first-order LDF with the [`haynes` preset](#presets), bit for bit, under these conditions: $\varphi = 1$, the same capacity-factor mode, the micropore and lumped terms off, $f_\text{film} = 1$ and `molecular_diffusion_coefficient` = 0. The bundled deck `Illustrative_DAC_Breakthrough` (400 ppm CO₂ in N₂ on the Lewatit VP OC 1065 library entry) uses the two together. Its rate parameters are illustrative, not fitted.

---

When the loading and its rate are defined, see the [transport correlations](transport-correlations.md) for the dispersion and heat-transfer closures, and the [mass balance](mass-balance.md) for how the adsorption source enters the conservation equations.
