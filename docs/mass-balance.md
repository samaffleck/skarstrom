# Mass Balance

This page gives the overall mass balance and the component mass balances of the bed. It also gives their terms for reactions, dispersion and condensation, and their boundary conditions. Read [Governing Equations](equations.md) first. For the meaning of $\rho_b$, $\epsilon_t$ and $\epsilon_b$, refer to [Matching Another Model](model-conventions.md#densities-and-voidages). The residuals are in `core/src/equations/adsorbent_equations.cpp`: `UpdatePressure` (overall balance) and `UpdateMoleFraction` (component balances).

## Symbols

| Symbol | Description | Unit |
|---|---|---|
| $P$ | Pressure | Pa |
| $T$ | Gas temperature (also under local thermal non-equilibrium) | K |
| $T_s$ | Solid temperature ($T$ under local thermal equilibrium) | K |
| $T_w$ | Wall temperature | K |
| $C$ | Total molar concentration of the fluid | mol m⁻³ |
| $y_i$ | Mole fraction of component $i$ (the liquid mole fraction $x_i$ on a liquid deck) | – |
| $\hat y_i$ | Normalised mole fraction, $y_i / \sum_j y_j$ | – |
| $u$ | Superficial velocity | m s⁻¹ |
| $\epsilon_t$ | Total void fraction | – |
| $\epsilon_b$ | Bed void fraction (the open frontal area of a structured layer) | – |
| $\rho_{b,k}$ | Bulk density of adsorbent $k$ (mass of solid $k$ per bed volume) | kg m⁻³ |
| $q_{i,k}$ | Loading of component $i$ on adsorbent $k$ | mol kg⁻¹ |
| $S_i$ | Reaction source of component $i$ | mol m⁻³ s⁻¹ |
| $D_{ax}$, $D_{ax,i}$ | Axial dispersion coefficient: one value for all components, or one value for each component | m² s⁻¹ |
| $N$ | Number of components | – |
| $R$ | Ideal gas constant | J mol⁻¹ K⁻¹ |
| $t$, $z$ | Time, axial coordinate | s, m |

The symbols of the condensation models are in the table of each section.

## Overall Mass Balance

The overall mass balance is the mole balance of the fluid. Its conservative form is

$$
\epsilon_t\frac{\partial C}{\partial t} + \frac{\partial (uC)}{\partial z} + \sum_k \rho_{b,k}\sum_{i=1}^{N}\frac{\partial q_{i,k}}{\partial t} = \sum_{i=1}^{N} S_i
$$

This is the form for a constant cross-section $A$. For an area that varies along the bed (a [tapered bed](deck-file-format.md#tapered-bed-shape-version-7) or a [radial annulus bed](deck-file-format.md#radial-annulus-bed-shape-version-8)), the flux terms of this balance and of the component balance are $\frac{1}{A}\frac{\partial (A J)}{\partial z}$, with $J$ the flux per unit area. The solver uses the area of each face ([Numerics](numerics.md#spatial-discretisation-cell-centred-finite-volumes)). The mass of each adsorbent and the moles in the bed are sums over the cell volumes.

The solver divides this form by $C$. For an ideal gas, $C = P/(RT)$, and the balance becomes

$$
\epsilon_t\left(\frac{1}{P}\frac{\partial P}{\partial t} - \frac{1}{T}\frac{\partial T}{\partial t}\right) + \frac{T}{P}\frac{\partial}{\partial z}\left(\frac{u P}{T}\right) + \frac{RT}{P}\left[\sum_{k}\rho_{b,k}\sum_{i=1}^{N}\frac{\partial q_{i,k}}{\partial t} - \sum_{i=1}^{N} S_i\right] = 0
$$

The unknown of this balance is the pressure $P$. The manufactured-solution verification uses the conservative form (`core/include/adsim/equations/manufactured_sources.h`).

The equation of state supplies $C$ and its derivatives (`core/include/adsim/equations/equation_of_state.h`). The accumulation term $\epsilon_t\,\dot C/C$ has these forms:

| Fluid | $\dot C / C$ | Unknown with the time derivative |
|---|---|---|
| Ideal gas | $\dot P/P - \dot T/T$ | $P$ |
| Weakly compressible liquid ([Liquid fluid](equation-of-state.md#liquid-fluid)) | $(\beta_T v_0/v)\,\dot P - (\alpha_P v_0/v)\,\dot T$ | $P$ |
| Cubic EOS ([below](#real-gas-cubic-equation-of-state)) | $\dot C / C$ | $C$ |

**Adsorption term.** The sum over $k$ includes each adsorbent of the layer of the cell. A layer with one solid has one term, $\rho_b\,\partial q_i/\partial t$. The layer's mass fractions $w_k$ give the bulk densities, $\rho_{b,k} = (1-\epsilon_b)\,\rho_{mix}\,w_k$ (`MixedAdsorbentLayer::GetAdsorbentBulkDensities`; refer to [Mixed Adsorbent Layers](mixed-layers.md)). With [core-shell pellets](kinetic-models.md#core-shell-pellets), these are the bulk densities of the shell only. If the isotherm of component $i$ on adsorbent $k$ is `inert`, then $q_{i,k} = 0$ and the pair adds nothing. With a dual-rate linear driving force, $q_{i,k}$ is the total loading of the two sites. Thus the balance does not count the slow site two times.

**Reaction source.** Each reaction $r$ belongs to one adsorbent $k$. It gives a rate per kilogram of that solid. The source of component $i$ is

$$
S_i = \sum_k \sum_{r \in k} \nu_{i,r}\,\rho_{b,k}\,\eta_r\,r_r
$$

| Symbol | Description | Unit |
|---|---|---|
| $r_r$ | Intrinsic rate of reaction $r$ per kilogram of its solid | mol kg⁻¹ s⁻¹ |
| $\eta_r$ | Effectiveness factor of reaction $r$ | – |
| $\nu_{i,r}$ | Stoichiometric coefficient of component $i$ in reaction $r$ | – |

- `UpdateReactions` calculates $S_i$. Refer to [Reactions](reactions.md).
- With an external film (`correlation`), the film-limited rate replaces $\eta_r\,r_r$. Refer to [External film](reactions.md#external-film).
- $S_i$ is zero in these locations: the cells without the solid that carries the reaction, the void cells, and the steps outside the step scope of the reaction. In a deck without reactions, $S_i$ is zero everywhere.
- For an adsorbed species ($C^*$), $S_i$ also contains $\nu_{i^*,r}\,\rho_{b,k}\,\eta_r\,r_r$. The same reaction term is in $\partial q_{i,k}/\partial t$. Thus the two terms cancel, and the gas receives only the transfer flux. Refer to [Adsorbed species](reactions.md#adsorbed-species).
- A reaction that changes the number of moles ($\sum_i \nu_{i,r} \ne 0$) changes the velocity field, as adsorption does.

**Condensation sink.** When a component condenses on the wall or on the solid, the sinks $S_w$ and $S_L$ of the sections below are added to the adsorption term.

## Component Mass Balance

The component mass balance has terms for convection, axial dispersion, adsorption and desorption (through the rate model), and reactions. The conservative form is

$$
\epsilon_t\frac{\partial (Cy_i)}{\partial t} + \frac{\partial (uCy_i)}{\partial z} - \frac{\partial}{\partial z}\Big(\epsilon_b D_{ax} C\frac{\partial y_i}{\partial z}\Big) + \sum_k\rho_{b,k}\frac{\partial q_{i,k}}{\partial t} = S_i
$$

For an ideal gas, the solver evaluates this form divided by $C$:

$$
\epsilon_t \left(\frac{\partial y_i}{\partial t} + \frac{y_i}{P}\frac{\partial P}{\partial t} - \frac{y_i}{T}\frac{\partial T}{\partial t}\right) + \frac{T}{P} \frac{\partial}{\partial z}\left(\frac{u y_i P}{T}\right) - \frac{T}{P}\frac{\partial}{\partial z}\left(\epsilon_b \frac{D_{ax} P}{T} \frac{\partial y_i}{\partial z}\right) + \frac{RT}{P} \left[\sum_k \rho_{b,k} \frac{\partial q_{i,k}}{\partial t} - S_i\right] = 0
$$

- $\epsilon_b$ is constant in a layer. Thus it can move out of the derivative in a layer. At a layer interface, the face coefficient is the series value of $\epsilon_b D_{ax}$ of the two half cells. Thus the face flux is continuous.
- A dispersion model gives $D_{ax}$. The `constant` model and the `chung_wen` model give one value for all components. The `ruthven`, `taylor_aris`, `edwards_richardson` and `wakao_funazkri` models give one value for each component. Refer to [Dispersion with a coefficient per component](#dispersion-with-a-coefficient-per-component) and [Transport Correlations](transport-correlations.md).
- The solver solves a component balance for **each** component, and also the overall balance. It does not apply $\sum_i y_i = 1$ as an equation. The sum is a result of the balances, in the limits of the solver tolerance. Refer to [Numerics](numerics.md#advection-schemes) and the [`MOLE_FRACTION_SUM`](run-health.md#mole_fraction_sum) check.

### Real gas: cubic equation of state

!!! note "New in 0.21"
    The real-gas form of the balances is new in 0.21 (`fluid.equation_of_state`, refer to [Equation of state](equation-of-state.md#real-gas-cubic-equation-of-state)).

The conservative forms above are the model for all equations of state. The form that the solver **evaluates** changes with the EOS:

| | Ideal gas | Cubic (Peng–Robinson, Soave–Redlich–Kwong) |
|---|---|---|
| Unknowns of the gas | $P$ (differential), $T$, $y_i$; $C = P/(RT)$ is derived | $C$ (differential), $P$ (algebraic), $T$, $y_i$ |
| Concentration row | none; $C = P/(RT)$ is calculated from $P$ and $T$ | $\big(P^{EOS}(T, 1/C, \hat y) - P\big)/(RT) = 0$ |
| Overall accumulation divided by $C$ | $\epsilon_t(\dot P/P - \dot T/T)$ | $\epsilon_t\thinspace\dot C/C$ |
| Component accumulation divided by $C$ | $\epsilon_t(\dot y_i + y_i\dot P/P - y_i\dot T/T)$ | $\epsilon_t(\dot y_i + y_i\dot C/C)$ |
| Face concentration $C_f$ | $P_f/(R T_f)$ | $C^{EOS}(P_f, T_f, \hat{\bar y}_f)$, the vapour root |

The two forms are the same balance. When $C = P/(RT)$, then $\dot C/C = \dot P/P - \dot T/T$. For a cubic EOS, $C$ also changes with the composition. The expanded form would then need $\partial\ln C/\partial y_j$ of each component. The solver instead divides the conservative form by the unknown $C$ and uses the time derivative of $C$. This is exact for all equations of state, and it needs no derivative of $C$.

- The residual of the concentration row is explicit in $C$. Thus a cell needs no root of the cubic.
- The mixing rules use the normalised mole fractions $\hat y$, because the solver does not apply $\sum y = 1$.
- A ghost cell takes the concentration of its boundary face, $C_g = C_f$.
- `UpdateRealGasFields` calculates $P^{EOS}$ and $C_f$ one time in each residual evaluation.

**Face rule.** Each face has one concentration, $C_f = C^{EOS}(P_f, T_f, \hat{\bar y}_f)$:

- $P_f$ and $T_f$ are the means of the two cells, as for the ideal gas.
- $\hat{\bar y}_f$ is the normalised mean of the mole fractions of the two cells.
- $C_f$ is the vapour root of the cubic (the largest real root), in closed form. Refer to [Numerics](numerics.md#real-gas-pressure-explicit-residual-and-face-roots).
- The same $C_f$ is in these fluxes: the overall convective flux $u_f C_f$, the convective flux $u_f y_{i,f} C_f$ of each component (with the face value $y_{i,f}$ of the advection scheme), and the dispersive flux $\epsilon_b D_{ax} C_f\thinspace\Delta y_i/h$.
- Thus the component fluxes add up to the overall flux, and the solver carries $\sum y$ as for the ideal gas.

The momentum balance does not change. The gas density $\rho = \sum_i c_i M_i$ already uses the unknown $C$.

**Void regions.** A void region (`bed.bottom_void.*`, `bed.top_void.*`) is one well-mixed cell with $\epsilon_t = \epsilon_b = 1$, no adsorbent and no reactions. Its dispersion coefficient is zero. Thus no dispersive flux goes through the faces of a void cell. Gas moves between a void region and the bed by convection only.

### Dispersion with a coefficient per component

!!! note "New in 0.15"
    Per-component dispersion in the Ruthven and Taylor–Aris models.

With one $D_{ax}$ for all components, the sum of the dispersive fluxes $J_i = -\epsilon_b D_{ax} C\,\partial y_i/\partial z$ is zero, because $\sum_i y_i = 1$. Thus the overall mass balance has no dispersion term. A dispersive flux moves the components relative to the molar-average velocity $u$. It does not move net moles.

The molecular diffusivity is different for each component. Thus the `ruthven`, `taylor_aris`, `edwards_richardson` and `wakao_funazkri` correlations give each component its own $D_{ax,i}$ ([Transport Correlations](transport-correlations.md#molecular-diffusivity-of-each-component)). The sum of Fickian fluxes with different coefficients is not zero. Thus the component balance uses the self-consistent effective binary flux of Ramshaw (1990), in the molar-average frame:

$$
J_i = -\epsilon_b C\left(D_{ax,i}\frac{\partial y_i}{\partial z} - y_i\sum_{j=1}^{N} D_{ax,j}\frac{\partial y_j}{\partial z}\right), \qquad \sum_{i=1}^{N} J_i = 0
$$

- The sum runs over all $N$ components, $i$ included.
- The second term subtracts from each component its share $y_i$ of the net drift $\sum_j J_j^0$ of the uncorrected fluxes.
- The correction adds the same velocity to all components. Thus it keeps the velocities of the components relative to each other. The multicomponent (Maxwell–Stefan) diffusion equations give only these relative velocities.
- The overall balance, the momentum balance and the meaning of $u$ do not change.
- With equal coefficients the correction is zero, and $J_i$ is the flux of the one-coefficient model.
- In a bed where one layer uses a per-component model, the solver uses the per-component form in all layers. A layer with one coefficient gives that value to each component.
- In the discrete form, the face flux uses the normalised mean mole fraction of the face. Thus the fluxes sum to zero to round-off through each face, also when $\sum y \ne 1$. Refer to [Numerics](numerics.md#spatial-discretisation-cell-centred-finite-volumes).
- `UpdateDispersionDrift` calculates the drift sums. The closure is `ModelOptions::dispersion_closure` (`kRamshaw`). The Fick closure (no correction) and the Maxwell–Stefan closure are for tests only. A deck cannot select them.

**What the correction prevents.** Without the correction, the component balances do not add up to the overall balance, and nothing keeps $\sum_i y_i$ at 1. A validation test (`core/test/validation/test_per_component_dispersion.cpp`, check 6) shows this. The test feeds 50 % H₂ and 50 % CO₂ into an inert bed of N₂, then closes the two ends. It runs with and without the correction.

- With Fick's law for each component, H₂ moves ahead of CO₂. The sum is more than 1 ahead of the front and less than 1 behind it: up to 4–7 % from 1, more on finer grids.
- When the front leaves the bed, it takes its excess with it. The gas in the bed keeps a deficit (a bed mean of approximately −0.2 % on a fine grid). The deficit stays after the ends close.
- With the correction, the sum stays at 1 to round-off.

**Reference frame.** Ramshaw derives the correction relative to the mass-average velocity (his eq. 16, with weights $\rho_i/\rho$). The momentum balance here gives the molar-average velocity. Thus the weights are the mole fractions. The two frames differ by a net molar flux of order $1/Pe$ relative to the convective flux. This is less than 1 % at the Péclet numbers of adsorption columns. Combustion codes use the same correction as the "correction velocity" of mixture-averaged transport (Coffee and Heimerl 1981).

- J. D. Ramshaw, "Self-consistent effective binary diffusion in multicomponent gas mixtures", J. Non-Equilib. Thermodyn. 15 (1990) 295–300, doi:10.1515/jnet.1990.15.3.295.
- T. P. Coffee and J. M. Heimerl, "Transport algorithms for premixed, laminar steady-state flames", Combust. Flame 43 (1981) 273–289, doi:10.1016/0010-2180(81)90027-4.

### Condensation on the wall

!!! note "New in 0.19"
    The wall liquid film: `condensation.wall_film.*` and `initial.wall_liquid_film`.

A vapour can condense on a cold column wall. To enable this for one component, set `condensation.wall_film.enabled[<Component>] = true` (for example `condensation.wall_film.enabled[Water]`). The default is off for each component. A deck that keeps it off does not change.

The component then forms a **static liquid film** on the inner wall. The hold-up $L_w$ of each wall cell is a differential unknown (`UpdateWallLiquidFilm`; the rate law is in `core/include/adsim/equations/wall_film.h`). The engine logs it as the bulk series `wall_liquid_film`.

$$
\frac{\partial L_w}{\partial t} = k_w\,F\!\left(c_w - c_{sat},\,L_w\right), \qquad
c_w = \frac{y_c P}{R T}, \qquad c_{sat} = \frac{p_{sat}(T_w)}{R T}
$$

- $y_c$ is the mole fraction of the condensing component in the gas cell next to the wall.
- $p_{sat}$ is the vapour-pressure curve of the component. The [SUPERSATURATION](run-health.md#supersaturation) check and the GAB isotherm use the same curve.
- $c_{sat}$ uses the wall temperature in $p_{sat}$ and the gas temperature in the denominator.
- $c_w$ and $c_{sat}$ use the ideal-gas law, also with a cubic EOS.

The film takes its moles from that gas cell. The sink per unit bed volume is

$$
S_w = \frac{4}{d_i}\,\frac{\partial L_w}{\partial t}
$$

$4/d_i$ is the inner wall area per bed volume ($d_i$ is the hydraulic diameter of the column). $S_w$ is a sink of gas in the component balance of the condensing component and in the overall balance. It is in the same location as the adsorption term $\sum_k \rho_{b,k}\,\partial q_{i,k}/\partial t$. Thus the velocity responds to condensation as it does to adsorption.

**Rate.** The mass-transfer coefficient comes from the bed-to-wall heat-transfer coefficient $h_i$ by the Chilton–Colburn analogy ($j_D = j_H$, thus $h/h_m = \rho c_p\,Le^{2/3}$; Chilton and Colburn 1934; Incropera et al., *Fundamentals of Heat and Mass Transfer*, Sec. 6.7):

$$
k_w = f_c\,\frac{h_i}{\rho\,C_{p,g}\,Le^{2/3}}, \qquad Le = \frac{Sc}{Pr} = \frac{\lambda_g}{\rho\,C_{p,g}\,D_{c,m}}
$$

- $\rho C_{p,g}$ is the volumetric heat capacity of the gas.
- $\lambda_g$ is the thermal conductivity of the gas.
- $D_{c,m}$ is the mixture diffusivity of the condensing component ([Transport Correlations](transport-correlations.md#molecular-diffusivity-of-each-component)). The engine uses at least $10^{-9}$ m² s⁻¹.
- For air and water vapour near 300 K, $Le \approx 0.87$. Thus $k_w \approx 1.1\,h_i/(\rho C_{p,g})$.
- $f_c$ (`condensation.wall_film.rate_multiplier`) multiplies the rate.
- Where $h_i = 0$ (a void region, or $h_i$ set to zero), no vapour condenses.

**Switch.** Condensation is always possible. Evaporation is possible only while a film is present. $F$ is the driving force $d = c_w - c_{sat}$ times a smooth switch $\phi$:

$$
F = d + (1 - g)\,\varepsilon\,\ln\!\left(1 + e^{-d/\varepsilon}\right), \qquad g = \frac{L_w}{L_w + L_\varepsilon}, \qquad \varepsilon = 10^{-3}\,c_{sat}
$$

- Far above saturation, $F = d$ ($\phi = 1$).
- Far below saturation, $F = g\,d$ ($\phi = g$). Thus evaporation slows down smoothly as the film becomes thin.
- $F$ has no kink at $d = 0$.
- On a dry wall $F \ge 0$. Thus the hold-up does not go below zero (except by the solver tolerance).
- $L_\varepsilon$ is `condensation.wall_film.evaporation_holdup`.
- The time constant of the film, $1/(4 k_w / d_i)$, is short (milliseconds to seconds). The implicit integrator solves it without problems.

| Symbol | Description | Unit | Registry path (default; bounds) |
|--------|-------------|------|---------------|
| $L_w$ | Liquid film on the inner wall, per m² of wall | mol m⁻² | initial value `initial.wall_liquid_film` (0; 0 to 100) |
| $k_w$ | Wall mass-transfer coefficient | m s⁻¹ | – |
| $h_i$ | Bed-to-wall heat-transfer coefficient | W m⁻² K⁻¹ | refer to [Wall Energy Balance](wall-energy-balance.md) |
| $f_c$ | Rate multiplier | – | `condensation.wall_film.rate_multiplier` (1; 0.1 to 10) |
| $L_\varepsilon$ | Evaporation hold-up of the switch | mol m⁻² | `condensation.wall_film.evaporation_holdup` (10⁻³; 10⁻⁵ to 0.1) |
| $d_i$ | Inner (hydraulic) diameter of the column | m | – |
| $S_w$ | Sink of gas into the film, per bed volume | mol m⁻³ s⁻¹ | – |

The heat of condensation goes to the wall. Refer to the [wall energy balance](wall-energy-balance.md#liquid-film-on-the-inner-wall). The column inventory of the KPI and cycle mole balances includes the film ($\pi d_i\,\Delta z\,L_w$ per cell). Thus the water balance of a cycle closes with condensation, and the `MASS_BALANCE_STUCK` check gives no warning.

Limits of the model:

- The film is **static**. It does not drain, flow along the wall or drip into the bed. The model has no capillary effect.
- The film has only mass and heat capacity. It does not decrease the gas void, and it does not conduct heat along the wall.
- Only one component can condense. A deck check refuses a second component. The component must have a saturation curve and liquid data ([liquid properties](equation-of-state.md#liquid-properties-and-latent-heat)).
- Other gases do not dissolve in the film (for example CO₂ in water).
- A liquid deck (`fluid.phase = liquid`) cannot use the film (deck error).
- Gas is the only phase in the bed. The model does not limit the gas to saturation. The film removes the excess at a finite rate. Thus the [SUPERSATURATION](run-health.md#components-that-condense) check judges the condensing component only on the gas at the end of each step, against 1.05.

```python
import skarstrom as sk

sim = sk.examples.Illustrative_Humid_DAC_TVSA_Wall_Film.load()
film = sim.condensation.wall_film
print(film.enabled["Water"], film.rate_multiplier, film.evaporation_holdup)
print(sim["initial.wall_liquid_film"])
```

- T. H. Chilton and A. P. Colburn, "Mass transfer (absorption) coefficients: prediction from data on heat transfer and fluid friction", Ind. Eng. Chem. 26 (1934) 1183–1187, doi:10.1021/ie50299a012.

### Condensation on the solid (liquid hold-up)

!!! note "New in 0.19"
    The liquid hold-up on the solid: `condensation.holdup.*`, `initial.liquid_holdup`, the bulk series `liquid_holdup` and the [LIQUID_HOLDUP](run-health.md#liquid_holdup) warning.

!!! warning "Not validated against measured in-bed condensation"
    The verification tests (`core/test/validation/test_liquid_holdup.cpp`) check the mass and energy balances and the limits of the model. No comparison with measured in-bed condensation data is available yet.

A vapour can also condense in the packed bed, on the solid. To enable this for one component, set `condensation.holdup.enabled[<Component>] = true` (for example `condensation.holdup.enabled[Water]`). The default is off for each component. A deck that keeps it off does not change.

Each packed cell then holds an **immobile liquid hold-up** $L$ [mol per m³ of bed]. $L$ is a differential unknown (`UpdateLiquidHoldup`). It is 0 in void cells. The engine logs it as the bulk series `liquid_holdup`. It uses the rate law and the smooth switch of the [wall film](#condensation-on-the-wall), with the film coefficient of the solid in place of the coefficient of the wall:

$$
\frac{\partial L}{\partial t} = k_c\,a_v\,F\!\left(c_w - c_{sat},\,L\right), \qquad
c_w = \frac{y_c P}{R T}, \qquad c_{sat} = \frac{p_{sat}(T_s)}{R T}
$$

- $T_s$ is the solid temperature: $T$ under LTE, the solid temperature under LTNE.
- $c_{sat}$ uses the gas temperature in the denominator, as for the wall film. $c_w$ and $c_{sat}$ use the ideal-gas law, also with a cubic EOS.
- $F$ is the switched driving force of the wall film, with $L_\varepsilon$ in mol m⁻³ (`condensation.holdup.evaporation_holdup`). Condensation is always possible. Evaporation is possible only while a hold-up is present. $L$ does not go below zero.

**Rate.** $k_c$ is the film coefficient of the [mass-transfer models](kinetic-models.md):

$$
k_c = f_c\,\frac{Sh\,D_{c,m}}{l}
$$

- $a_v$ is the gas–solid area per bed volume. In a packed layer, $a_v = 6\,(1 - \epsilon_b)/d_p$ for spheres and $4\,(1 - \epsilon_b)/d_p$ for cylinders (`layer[ID].particle_shape`). In a structured layer, $a_v$ is the channel wall area per bed volume.
- $Sh$ is the film Sherwood number of the layer ([Transport Correlations](transport-correlations.md)).
- $D_{c,m}$ is the mixture diffusivity of the condensing component (at least $10^{-9}$ m² s⁻¹).
- $l = d_p$ in a packed layer. $l$ is the channel hydraulic diameter in a structured layer (monolith, laminate).
- $f_c$ is `condensation.holdup.rate_multiplier`.
- The time constant $1/(k_c a_v)$ is short (much less than a second in a packed bed). Thus the gas leaves a condensing zone at saturation.

**Sink.** The sink of gas per unit bed volume is $S_L = \partial L/\partial t$. $L$ is already per bed volume, thus the sink has no $4/d_i$ factor. $S_L$ is in the component balance of the condensing component and in the overall balance, at the same location as $S_w$ of the wall film and the adsorption term. When the wall film and the hold-up are both on, they must condense the same component (a deck check), and their sinks add.

The heat of condensation goes into the bed (LTE) or into the solid (LTNE). Refer to [Condensation on the solid](energy-balance.md#condensation-on-the-solid-liquid-hold-up). The column inventory of the KPI and cycle mole balances includes the hold-up ($V L$ per cell). Thus the water balance of a cycle closes, and `MASS_BALANCE_STUCK` gives no warning.

| Symbol | Description | Unit | Registry path (default; bounds) |
|--------|-------------|------|---------------|
| $L$ | Liquid hold-up on the solid, per m³ of bed | mol m⁻³ | initial value `initial.liquid_holdup` (0 in each packed cell; 0 to 10⁴) |
| $k_c$ | Film mass-transfer coefficient | m s⁻¹ | – |
| $a_v$ | Gas–solid area per bed volume | m⁻¹ | – |
| $Sh$ | Film Sherwood number | – | – |
| $l$ | Film length: $d_p$ (packed) or the hydraulic diameter (structured) | m | – |
| $f_c$ | Rate multiplier | – | `condensation.holdup.rate_multiplier` (1; 0.1 to 1000) |
| $L_\varepsilon$ | Evaporation hold-up of the switch | mol m⁻³ | `condensation.holdup.evaporation_holdup` (10⁻³; 10⁻⁵ to 1) |
| $L_{max}$ | Hold-up of the LIQUID_HOLDUP warning | mol m⁻³ | `condensation.holdup.max_holdup` (0 = auto; 0 to 10⁵) |
| $S_L$ | Sink of gas into the hold-up, per bed volume | mol m⁻³ s⁻¹ | – |

**Maximum hold-up.** $L_{max}$ does not limit $L$ in the equations. It is the threshold of the [LIQUID_HOLDUP](run-health.md#liquid_holdup) run-health warning. At 0 (auto), $L_{max}$ is the pore volume of each cell that the adsorbed phase does not fill:

$$
L_{max} = \max\!\left[(1 - \epsilon_b)\,\epsilon_p\,\rho_{L,sat}(T_s) - \rho_b\,q_c,\; 0\right]
$$

$\rho_{L,sat}$ is the saturated-liquid molar density ([liquid properties](equation-of-state.md#liquid-properties-and-latent-heat)). $\epsilon_p$ is the particle void fraction. $q_c$ is the adsorbed loading of the condensing component.

Limits of the model:

- $L$ is only the condensate **above saturation**. Capillary condensation below saturation stays in the isotherm (for example the GAB water isotherm). The model has no Kelvin pore filling.
- The hold-up is **immobile**. It does not drain or flow. It does not decrease the gas void. It does not block the uptake of CO₂ or of other components. Other gases do not dissolve in it.
- The water-coupled CO₂ isotherm kinds read only the adsorbed water loading $q_w$. They never read $L$.
- Only one component can condense. A deck check refuses a second component. The component must have a saturation curve and liquid data (heat capacity and density).
- A liquid deck (`fluid.phase = liquid`) cannot use the hold-up (deck error).
- The hold-up moves the gas back to saturation at a finite rate. Thus the [SUPERSATURATION](run-health.md#components-that-condense) check judges the condensing component only on the gas at the end of each step, against 1.05.
- The hold-up does not condense vapour on a cold wall. For that, also enable the wall film.

```python
import skarstrom as sk

sim = sk.examples.Illustrative_Humid_DAC_TVSA_Holdup.load()
holdup = sim.condensation.holdup
print(holdup.enabled["Water"], holdup.rate_multiplier, holdup.evaporation_holdup, holdup.max_holdup)
print(sim["initial.liquid_holdup"])
```

### Condensation after the column (outlet lines and knock-out)

!!! note "New in 0.19"
    `sim.outlet_condensation(...)`, `skarstrom.dew_point(...)` and their C++ counterparts `adsim::OutletCondensation` and `adsim::DewPoint` (`adsim/solver/outlet_condensation.h`).

In a humid VSA or TVSA cycle, the water often condenses **downstream** of the column, not in it:

1. The vacuum pump removes water-rich gas from the bed. At vacuum, this gas is far below its dew point.
2. The pump compresses the gas to atmospheric pressure, and the line cools it. The gas is then far above its dew point.

The wall film and the hold-up above model condensation in the column only. `sim.outlet_condensation(step, stream)` calculates what occurs to the gas of one logged endpoint after it leaves the bed.

The calculation uses the logged stream of one step of one cycle, after the run. It does not change the run: the bed receives the same gas. At each logged point, the gas that leaves the bed through the endpoint goes to a **knock-out** at pressure $P_{ko}$ and temperature $T_{ko}$:

- The gas is the per-component molar flows $\dot n_i$ out of the bed. At a point where the total flow goes into the bed (a backflow), the flows are zero.
- Only the condensing component $c$ forms a liquid. The other gases do not dissolve in it.

$$
y_{sat} = \frac{p_{sat,c}(T_{ko})}{P_{ko}}, \qquad
\dot n_{c,gas} = \frac{y_{sat}}{1 - y_{sat}} \sum_{i \ne c} \dot n_i, \qquad
\dot n_{c,liquid} = \max\left(0,\ \dot n_c - \dot n_{c,gas}\right)
$$

- The knock-out removes $\dot n_{c,liquid}$. The gas that leaves it is saturated or drier.
- When $p_{sat,c}(T_{ko}) \ge P_{ko}$, or $T_{ko}$ is at or above the critical temperature, no vapour condenses.
- The calculation integrates the rates over the step with the trapezoidal rule.
- The **dew point** of the gas is the temperature at which $p_{sat,c}$ equals the partial pressure $y_c P$. The calculation gives it at the line pressure (the logged endpoint pressure, before a pump) and at $P_{ko}$.
- $p_{sat}$ is the vapour-pressure curve of the [SUPERSATURATION](run-health.md#supersaturation) check and the GAB isotherm.

| Argument | Default | Meaning |
|----------|---------|---------|
| `step`, `stream` | – | the step index and the stream name, as in `sim.streams()` and `sim.stream_series` |
| `component` | `"Water"` | the condensing component (it must have a saturation curve) |
| `pressure` | the discharge pressure of the vacuum pump of the endpoint when one is in use, else 101325 Pa | $P_{ko}$ [Pa] |
| `temperature` | 298.15 K | $T_{ko}$ [K] |
| `cycle` | -1 (the last logged cycle) | the cycle |

The result has these fields:

- `vapour_out` and `condensed` [mol over the step], and `fraction_condensed`;
- `gas_out`: the moles of each component that leave the knock-out (use it for a dry-basis composition);
- `max_dew_point_line` and `max_dew_point_knockout` [K];
- `pressure_source`: `"given"`, `"vacuum pump discharge"` or `"default"`;
- the series `time`, `dew_point_line`, `dew_point_knockout` and `condensation_rate` [mol/s].

`skarstrom.dew_point(component, partial_pressure)` gives only the dew point.

```python
import skarstrom as sk

sim = sk.examples.Illustrative_Humid_DAC_TVSA.load()
sim.run(cycles=1)
for s in sim.streams():
    r = sim.outlet_condensation(s["step"], s["name"], "Water")
    if r.vapour_out > 1e-9:   # skip the streams that carry only a trace
        print(f'{s["step_name"]:>16} {s["name"]:>28}: {r.condensed:.3g} of {r.vapour_out:.3g} mol water '
              f'condensed at {r.pressure:.0f} Pa and {r.temperature} K; dew point {r.max_dew_point_line:.1f} K '
              f'in the line, {r.max_dew_point_knockout:.1f} K at the knock-out')
print(sk.dew_point("Water", 3169.9))   # about 298.15 K
```

Limits:

- The knock-out is not part of the cycle. A product that goes back to the bed (a purge, or a buffer tank that the stream fills) keeps its vapour in the run. The engine does not model a knock-out inside the cycle that removes the liquid before the gas goes to another step.
- The result is for one step and one stream, on request. It is not a KPI. The per-cycle KPIs, the sensitivity studies and the optimiser do not read it.
- The calculation is a single equilibrium flash. It has no pressure drop, no carry-over of droplets and no heat balance of the knock-out (the gas leaves at $T_{ko}$).
- Only the logged cycles have stream data (`settings.max_cycles_to_keep`).

### Inlet and outlet conditions

At an **inlet**, the boundary condition is of the Danckwerts type. The total flux of each component into the bed (convection plus dispersion) equals the flux of the feed:

$$
u\thinspace C\thinspace y_{i,in} = u\thinspace C\thinspace y_i\rvert_{0^+} - \epsilon_b D_{ax} C \frac{\partial y_i}{\partial z}\bigg\rvert_{0^+}
$$

- The gas in the first cell can be different from the feed.
- The moles of each component that the bed receives are exactly the moles that the inlet stream supplies. The stream logs, the performance metrics and the cyclic-steady-state mass balance count these moles.
- In the discrete form, no dispersive flux goes through the two end faces of the bed. The flux through an end face is the convective flux $u\,C\,y_f$, with $y_f$ the boundary value.

At an **outlet** or a **closed** end, the composition has a zero gradient. The energy balance uses the same method for heat conduction at the inlet. [Numerics](numerics.md#spatial-discretisation-cell-centred-finite-volumes) gives the discrete form.
