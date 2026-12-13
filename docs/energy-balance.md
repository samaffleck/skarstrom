## Energy Balance

The deck's **energy balance mode** (parameter `energy_balance.energy_balance_mode`) chooses whether temperatures are solved at all:

- **Non-isothermal** — the default: the energy balance is solved. One of the two thermal models below is solved, together with the [wall energy balance](wall-energy-balance.md).
- **Isothermal** — the temperature is fixed; see [Isothermal mode](#isothermal-mode).

When the energy balance is solved, the two thermal models are selected with the **thermal equilibrium model** setting.

## Local Thermal Equilibrium (LTE)

This is the default. It assumes heat transfer between the gas and solid is fast enough that the two share a single temperature $T$, so one lumped energy equation is solved per cell.

$$
\begin{aligned}
&\Big(\epsilon_t \rho_g C_{p,g} + \rho_b C_{p,s} + \sum_k \rho_{b,k} \sum_{i=1}^{N} C_{pa,i}\thinspace q_{k,i}\Big) \frac{\partial T}{\partial t}
+ u \rho_g C_{p,g} \frac{\partial T}{\partial z}
- \frac{\partial}{\partial z}\left(\lambda \frac{\partial T}{\partial z}\right)
+ \frac{4 h_i}{d_i} (T - T_w)
- \epsilon_t \frac{\partial P}{\partial t} \\
&\qquad - \sum_k \rho_{b,k}\sum_{i=1}^{N}\Delta H_{k,i}^{\mathrm{eff}}\thinspace\frac{\partial q_{k,i}}{\partial t}
- Q_e
- Q_r
- a_x h_x \left(T_m - T\right)
= 0
\end{aligned}
$$

| Symbol          | Description                                         | Unit           |
|-----------------|-----------------------------------------------------|----------------|
| $C_{p,g}$       | Gas heat capacity, ideal-gas $C_{p0}(T)$ at the local temperature ([Equation of State](equation-of-state.md#gas-heat-capacity)) | J kg⁻¹ K⁻¹ |
| $C_{p,s}$       | Heat capacity of the layer's solid (mass-fraction average over the solids, [Mixed Layers](mixed-layers.md#mixing-rules)) | J kg⁻¹ K⁻¹     |
| $C_{pa,i}$      | Adsorbed-phase molar heat capacity of component i ([below](#adsorbed-phase-heat-capacity)) | J mol⁻¹ K⁻¹ |
| $T$             | Gas/Adsorbent temperature                           | K              |
| $T_w$           | Wall temperature                                    | K              |
| $P$             | Pressure                                             | Pa             |
| $u$             | Superficial velocity                                | m s⁻¹          |
| $\epsilon_t$    | Total void fraction (bed + intra-particle)          | -              |
| $\rho_g$        | Gas density                                         | kg m⁻³         |
| $\rho_b$        | Bulk density of the layer's solids, $\sum_k \rho_{b,k}$ | kg m⁻³         |
| $\rho_{b,k}$    | Bulk density of solid $k$ in the layer (mass of solid $k$ per bed volume) | kg m⁻³ |
| $\lambda$       | Effective axial thermal conductivity                | W m⁻¹ K⁻¹      |
| $h_i$           | Internal (bed-to-wall) heat transfer coefficient     | W m⁻² K⁻¹      |
| $d_i$           | Column internal diameter (the hydraulic diameter for a non-circular column) | m              |
| $q_{k,i}$       | Adsorbed loading of component i on solid $k$         | mol kg⁻¹       |
| $\Delta H_{k,i}^{\mathrm{eff}}$ | Heat released per mole of component i adsorbed on solid $k$ (positive for exothermic adsorption) | J mol⁻¹ |
| $Q_e$           | Step [energy source](#energy-source-heating-cooling) power per unit bed volume | W m⁻³ |
| $Q_r$           | [Heat of reaction](#heat-of-reaction) released per unit bed volume | W m⁻³ |
| $a_x h_x$, $T_m$ | Internal heat exchanger conductance per bed volume and medium temperature ([Wall Energy Balance](wall-energy-balance.md#internal-heat-exchanger)); 0 outside a step with an exchanger and in a void region | W m⁻³ K⁻¹, K |

The sums run over the solids $k$ of the layer ([Mixed Layers](mixed-layers.md)); a layer of one solid has one term, with $\rho_{b,k} = \rho_b$. The adsorption term is the heat released by adsorption: $\Delta H_{k,i}^{\mathrm{eff}}$ follows from the per-component heat of adsorption stored per adsorbent (parameter `adsorbent[<id>].heat_of_adsorption[<component>]`, entered as a **positive** number for exothermic adsorption) according to the [heat of adsorption convention](#heat-of-adsorption-convention); with the default isosteric convention it is the stored value itself. A component can instead take the isosteric heat of its isotherm at the cell's state ([Heat of adsorption from the isotherm](#heat-of-adsorption-from-the-isotherm)). So a loading bed ($\partial q_{k,i}/\partial t > 0$) heats up and a desorbing bed cools. $q_{k,i}$ is the total loading of the solid, including the slow site of a dual-rate model. The convective term uses the face temperature reconstructed with the selected advection scheme, as the mole fractions are. Conduction is one flux per face, the two half cells in series over the distance between the cell centres, so heat is conserved where the cell width or $\lambda$ changes at a layer interface ([Numerics](numerics.md#spatial-discretisation-cell-centred-finite-volumes)). No heat is conducted through the two bed ends, nor through the gas across a face between the bed and a void region, where $\lambda = 0$. [Matching Another Model](model-conventions.md#heat-of-adsorption-sign) has a worked sign example. The wall-coupling term $\tfrac{4 h_i}{d_i}(T - T_w)$ links this equation to the [wall energy balance](wall-energy-balance.md).

The effective axial thermal conductivity $\lambda$ and the internal coefficient $h_i$ are either constants or computed from the [transport correlations](transport-correlations.md).

## Local Thermal Non-Equilibrium (LTNE)

When gas–solid heat transfer is not fast (for example large particles or fast cycles), select **Local thermal non-equilibrium** (LTNE). The solver then carries **separate fluid and solid temperature equations** coupled by a gas–particle heat transfer term. This requires a **Particle heat transfer model** and coefficient, described in the [transport correlations](transport-correlations.md#particle-heat-transfer-ltne-only). With LTNE, the solid temperature is available as its own plotted variable.

The gas temperature $T$ follows

$$
\begin{aligned}
&\epsilon_t \rho_g C_{p,g} \frac{\partial T}{\partial t}
+ u \rho_g C_{p,g} \frac{\partial T}{\partial z}
- \frac{\partial}{\partial z}\left(\lambda \frac{\partial T}{\partial z}\right)
+ g\thinspace\frac{4 h_i}{d_i} (T - T_w)
+ h_p^{vol} (T - T_s) \\
&\qquad - \epsilon_t \frac{\partial P}{\partial t}
- Q_e
- \epsilon_b\thinspace a_x h_x \left(T_m - T\right)
= 0
\end{aligned}
$$

and the solid temperature $T_s$ (in every bed cell; a void region has no solid)

$$
\begin{aligned}
&\Big(\rho_b C_{p,s} + \sum_k \rho_{b,k} \sum_{i=1}^{N} C_{pa,i}\thinspace q_{k,i}\Big) \frac{\partial T_s}{\partial t}
- \frac{\partial}{\partial z}\left(\lambda_s \frac{\partial T_s}{\partial z}\right)
- h_p^{vol} (T - T_s)
+ (1 - g)\thinspace\frac{4 h_i}{d_i} (T_s - T_w) \\
&\qquad - \sum_k \rho_{b,k}\sum_{i=1}^{N}\Delta H_{k,i}^{\mathrm{eff}}\thinspace\frac{\partial q_{k,i}}{\partial t}
- Q_r
- (1 - \epsilon_b)\thinspace a_x h_x \left(T_m - T_s\right)
= 0
\end{aligned}
$$

| Symbol | Description | Unit |
|---|---|---|
| $T_s$ | Solid (adsorbent) temperature | K |
| $h_p^{vol}$ | Volumetric gas–solid heat transfer coefficient, $h_p a_v$ ([Transport Correlations](transport-correlations.md#particle-heat-transfer-ltne-only)) | W m⁻³ K⁻¹ |
| $g$ | Gas share of the bed-to-wall exchange: $\epsilon_b$ in a packed layer, 0 in a structured layer ([Wall Energy Balance](wall-energy-balance.md)) | – |
| $\epsilon_b$ | Bed void fraction (the open frontal area $\phi$ in a structured layer) | – |
| $\lambda_s$ | Axial conductivity of the solid: $(1-\phi)\thinspace k_s$ in a structured layer, 0 in a packed layer ([below](#solid-conduction-in-structured-layers)) | W m⁻¹ K⁻¹ |

The other symbols are those of the LTE equation. How the terms are shared between the two equations:

- **Gas**: the whole gas hold-up $\epsilon_t \rho_g C_{p,g}$ (the gas in the particle pores included), the convection, the pressure work $\epsilon_t\thinspace\partial P/\partial t$ and the step energy source $Q_e$: an [energy source](#energy-source-heating-cooling) heats the gas only.
- **Solid**: the solid and adsorbed-phase heat capacity, the heat of adsorption, evaluated at $T_s$ ([below](#heat-of-adsorption-convention)), and the [heat of reaction](#heat-of-reaction), released on the catalyst.
- **Shared**: the bed-to-wall exchange, the gas taking the share $g$ and the solid $1 - g$; the internal heat exchanger, split in the same way ($g = \epsilon_b$ in a packed layer; in a structured layer $g = 0$, so the solid takes all of the wall exchange and all of the exchanger heat).

The gas equation's $\lambda$ is the layer's axial thermal conductivity model. In a packed layer the solid has no conduction term, so the whole of $\lambda$ sits in the gas equation; with Yagi and Kunii that includes their stagnant term, which describes conduction through the packing. In a structured layer the channel conduction model splits the conduction between the gas and the solid (below).

### Solid conduction in structured layers

In a monolith or laminate the channel walls are continuous along the column, so under LTNE the solid energy balance carries its own axial conduction, the term $-\partial_z(\lambda_s\thinspace\partial_z T_s)$ above, with

$$
\lambda_s = (1-\phi)\thinspace k_s,
$$

$\phi$ the open frontal area and $k_s$ the layer's effective solid conductivity (the solid-volume average over the solids of its composition, [Mixed Layers](mixed-layers.md#mixing-rules)). The face between two cells conducts as their two half cells in series, $G = 1/\left(\Delta z_j/(2\lambda_{s,j}) + \Delta z_{j+1}/(2\lambda_{s,j+1})\right)$, the harmonic mean of $\lambda_s$ on a uniform grid. A packed bed's particles touch only at points, so $\lambda_s = 0$ there and in a void region: no heat crosses a face that touches a packed layer or a void, nor the two bed ends, and a bed without a structured layer has no such term. The gas equation's conductivity is then the gas's alone, $\phi\thinspace k_g$ (the [channel conduction](transport-correlations.md#channel-conduction-structured-layers) model). Under LTE that model gives the single temperature the sum $\phi\thinspace k_g + (1-\phi)\thinspace k_s$ instead.

The bed-to-wall exchange of a structured layer goes into the solid ($g = 0$): the gas reaches the column wall only through the channel walls ([Wall Energy Balance](wall-energy-balance.md)). LTE is allowed with a structured layer, but the solver warns, since it takes the exchange between the gas and the thin channel walls as instantaneous; LTNE is recommended.

## Real gas (cubic equation of state)

!!! note "New in 0.21"
    The real-gas terms of the energy balances are new in 0.21 (`fluid.equation_of_state`, see [Equation of State](equation-of-state.md#real-gas-cubic-equation-of-state)).

With a cubic equation of state the gas energy balance takes three more terms. Start from the gas energy per bed volume, $\epsilon_t U_g$ with $U_g = H_g - P$ (exact for any fluid) and $H_g = \sum_i c_i \bar h_i$, subtract $\bar h_i$ times the component balances, and use the Gibbs–Duhem relation

$$
\sum_i c_i\thinspace d\bar h_i = C\tilde c_p\thinspace dT + (1 - T\beta)\thinspace dP,\qquad \beta = \Big(\frac{\partial \ln \tilde v}{\partial T}\Big)_{P,y}
$$

For LTE this gives

$$
\begin{aligned}
&\Big(\epsilon_t C\tilde c_p + \rho_b C_{p,s} + \sum_k\rho_{b,k}\sum_i C_{pa,i}q_{k,i}\Big)\frac{\partial T}{\partial t}
+ uC\tilde c_p\frac{\partial T}{\partial z} - \frac{\partial}{\partial z}\Big(\lambda\frac{\partial T}{\partial z}\Big) + \frac{4h_i}{d_i}(T - T_w) \\
&\qquad - \epsilon_t\thinspace T\beta\thinspace\frac{\partial P}{\partial t} + u\thinspace(1 - T\beta)\thinspace\frac{\partial P}{\partial z}
- \sum_k\rho_{b,k}\sum_i \Delta H^{\rm eff}_{k,i}\frac{\partial q_{k,i}}{\partial t} - Q_e - Q_r - a_xh_x(T_m - T) = 0
\end{aligned}
$$

and the LTNE gas equation takes the same three changes:

- **The gas heat capacity** $C\tilde c_p = C(\tilde c_{p0} + c_p^R) = \rho_g C_{p,g} + C c_p^R$, with the residual heat capacity $c_p^R$ of the cubic at the cell's $T$, $1/C$ and composition ([Gas heat capacity](equation-of-state.md#gas-heat-capacity)).
- **The pressure work** $\epsilon_t T\beta\thinspace\partial P/\partial t$. $T\beta = 1$ for an ideal gas.
- **The flow work** $u(1 - T\beta)\thinspace\partial P/\partial z$. It is the sum of the Joule–Thomson expansion term $-u T\beta\thinspace\partial P/\partial z$ and the frictional heating $+u\thinspace\partial P/\partial z$ (the drag power $-u\thinspace\partial P/\partial z > 0$ of the flow through the packing). For an ideal gas the two cancel exactly, which is why the ideal-gas balance has neither. For steady adiabatic flow through an inert bed the equation gives $dT/dP = \tilde v(T\beta - 1)/\tilde c_p = \mu_{JT}$, the Joule–Thomson coefficient: a throttled real gas cools. This is the temperature equation of Bird, Stewart & Lightfoot (*Transport Phenomena*, 2nd ed., eq. 11.2-5), with the viscous dissipation written for flow through a porous medium.

The flow work is discretised with the face pressures of the cell, $\bar u(1 - T\beta)(P_e - P_w)$, as the convection is. The pressure of a real gas is an algebraic unknown ([Numerics](numerics.md#real-gas-pressure-explicit-residual-and-face-roots)), so the integrator does not control the error of its own $\dot P$. The pressure work therefore takes $\dot P$ from the equation of state and the time derivatives of the differential unknowns, $\dot P = (\partial P/\partial T)_{C,y}\dot T + (\partial P/\partial C)_{T,y}\dot C + \sum_j (\partial P/\partial y_j)_{T,C}\dot y_j$, which equals the true $\dot P$ wherever the EOS residual holds.

**Heat of adsorption.** The heat released per mole adsorbed is $\bar h_i(T, P, y) - \tilde h_{a,i}$, the partial molar enthalpy of the gas less the molar enthalpy of the adsorbed phase. With $q_{st,p} = R T^2(\partial\ln p_i/\partial T)_q$ the isosteric heat of an isotherm in the partial pressure $p_i = y_i P$, and $q_{st,f} = R T^2(\partial\ln f_i/\partial T)_q$ the isosteric heat of an isotherm in the fugacity $f_i = \phi_i y_i P$,

$$
\bar h_i - \tilde h_{a,i} = q_{st,f} + \bar h_i^R = \bar Z_i\thinspace q_{st,p}
$$

with $\bar Z_i = P\bar v_i/(RT)$ the partial molar compressibility and $\bar h_i^R$ the partial molar residual enthalpy. The first equality is exact: $\bar h_i = h_i^{ig} + \bar h_i^R$ and $\tilde h_{a,i} = h_i^{ig} - q_{st,f}$. For a pure gas the second equality is also exact: along an isostere $\ln f = \ln P + \ln\phi$, with $(\partial\ln\phi/\partial T)_P = -h^R/(RT^2)$ and $(\partial\ln\phi/\partial P)_T = (Z - 1)/P$. For a mixture it uses the partial molar compressibility. Each isotherm reads its partial pressure or its fugacity ([the isotherm pressure basis](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis)), so the engine releases the heat on that basis:

| `isotherm_pressure_basis` | Heat released per mole adsorbed |
|---|---|
| `partial_pressure` (default) | $\Delta H^{\rm eff} = \bar Z_i\thinspace q_{st}$ |
| `fugacity` (*New in 0.21.*) | $\Delta H^{\rm eff} = q_{st} + \bar h_i^R$ |

Here $q_{st}$ is the heat on the isotherm's own basis: the stored constant, or the isotherm's isosteric heat in its own variable ([Heat of adsorption from the isotherm](#heat-of-adsorption-from-the-isotherm)), **after** the [heat of adsorption convention](#heat-of-adsorption-convention). $\bar Z_i$ and $\bar h_i^R$ are those of the cell's gas state. With the ideal gas both rules give $q_{st}$. The conventions (`isosteric_rt`, `internal_energy`, ...) are ideal-gas definitions from the source papers; they are applied as they are, before the rule. A calorimetric heat is already $\bar h_i - \tilde h_a$: on the partial-pressure basis store it divided by $\bar Z_i$ at the state of the measurement, and on the fugacity basis store it less $\bar h_i^R$ at that state.

For pure CO₂ (Peng–Robinson) on a Langmuir isotherm of the fugacity with $Q$ = 25 kJ/mol at 303 K and 2.5 bar, $q_{st,p}$ = 25 228.4 J/mol and $Z q_{st,p} = Q + h^R$ = 24 899.4 J/mol (`RealGasPhysics.HeatOfAdsorptionIsZTimesThePartialPressureHeat`). The test `FugacityBasisRuns.HeatReleasedInAClosedCellOnEachBasis` heats a closed cell of CO₂ at 20 bar on each basis and checks the heat the engine releases in each cell: $Z Q$ for the Langmuir in the partial pressure, and $Q + h^R = Z q_{st,p}$ for the Langmuir in the fugacity.

**Heat of reaction.** The gas species of a reaction enter and leave the gas with their real partial molar enthalpies, so the heat of reaction is $\Delta H_r^{ig}(T) + \sum_i\nu_i\bar h_i^R$ (the sum over the gas species; adsorbed species carry no departure). The reaction activities stay on the partial-pressure basis ([Reactions](reactions.md)).

**Not changed.** The species dispersive fluxes carry no enthalpy, as for the ideal gas. The condensation terms (wall film and liquid hold-up) keep their ideal-gas vapour enthalpy and their partial-pressure driving force: an approximation with a real gas.

## Heat of adsorption convention

The stored value is positive for exothermic adsorption; [Matching Another Model](model-conventions.md#heat-of-adsorption-sign) has a worked sign example. The value stored as `adsorbent[<id>].heat_of_adsorption[<component>]` is read according to the fluid's **heat of adsorption convention** (`fluid.heat_of_adsorption_convention`). The convention sets the heat released per mole adsorbed, $\Delta H_{k,i}^{\mathrm{eff}}$, that multiplies $\rho_{b,k}\thinspace \partial q_{k,i} / \partial t$ in the source term; $\Delta H_i$ below is the stored value of the adsorbent, positive for exothermic adsorption:

| Convention | Stored value | $\Delta H_i^{\mathrm{eff}}$ | Used by |
|---|---|---|---|
| `isosteric` (default) | isosteric heat $q_{st} = -\Delta H_{ads}$ (positive) | $\Delta H_i$ | Casas & Mazzotti, Ruthven |
| `internal_energy` | the heat of an energy balance that gives the gas $C_{p,i} T$ and the adsorbed phase $C_{pa,i} T - \Delta H_i$ | $\Delta H_i + (C_{p,i} - C_{pa,i})\thinspace T$ | Haghpanah 2013, Ward & Pini |
| `isosteric_rt` | $-\Delta U_i$, the internal energy of adsorption | $\Delta H_i + R\thinspace T$ | Yancy-Caballero 2020 (PEESEgroup PSA) |
| `isosteric_rt_sensible` | $-\Delta U_i$ | $\Delta H_i + R\thinspace T + (\tilde{C}_{p,g} - C_{pa,i})\thinspace T$ | Ward & Pini 2022 (Eq. A4) |

$T$ is the temperature of the adsorbed phase: the bed temperature in LTE, the solid temperature in LTNE. $C_{p,i}$ is the component's molar heat capacity in the fluid phase (its gas value; on a liquid, the solvent's $C_{p,L}$) and $C_{pa,i}$ its adsorbed-phase molar heat capacity. Haghpanah et al. (2013, Eq. A.8) write a term $-C_{pa}\thinspace T\thinspace\sum \partial q/\partial t$; their gas balance carries the matching $+C_{p,g}\thinspace T\thinspace\sum \partial q/\partial t$ through $\partial P/\partial t$, so a mole adsorbed releases $\Delta H + (C_{p,g} - C_{pa})\thinspace T$. The gas balance here is in temperature form and takes no term for the moles that adsorb, so this is the whole source. With $C_{pa,i} = C_{p,i}$, the usual choice of those papers, `internal_energy` gives the same result as `isosteric`.

$\tilde{C}_{p,g} = \sum_j y_j M_j C_{p,j}$ is the molar heat capacity of the gas mixture in the cell, so the `isosteric_rt_sensible` term depends on the local composition: it is zero where the gas's molar heat capacity equals the adsorbed component's (e.g. pure CO₂ with $C_{pa} = C_{p,g}$) and negative in a light carrier gas such as helium. It is the term that Ward & Pini's energy balance (Eq. A4) carries by writing the gas enthalpy as $\omega_g C_{p,g} T$; for CO₂ in helium with their constant 840 J/(kg K) it is $-33.6\thinspace(1 - y_{\mathrm{CO_2}})\thinspace T$ J/mol, up to about 10 kJ/mol in helium.

!!! note "Changed in 0.19.1"
    `internal_energy` released $\Delta H_i - C_{pa,i}\thinspace T$ before 0.19. That counted the adsorbed-phase term without its gas-side partner, about 9 kJ/mol too little heat at 300 K with $C_{pa} = 30.7$ J/(mol K): with $\Delta H = 0$ and $C_{pa} = C_p$ an adiabatic breakthrough cooled the bed by about 90 K, and the CO₂ front of the Haghpanah et al. (2013) Sect. 5 breakthrough came about 70 s late (606 s against 533 s). The verification test `InternalEnergyConvention.*` checks the new form.

!!! note "New in 0.19.1"
    The convention `isosteric_rt_sensible`.

With `isosteric_rt`, the isosteric heat follows the ideal-gas relation $q_{st} = -\Delta U + RT$ at the local temperature, where a constant `isosteric` value fixes it at one temperature. For CO₂ on 13X at 313–363 K the two differ by $R\thinspace\Delta T \approx 0.4$ kJ/mol, about 1 %.

## Heat of adsorption from the isotherm

!!! note "New in 0.14"
    The parameter `adsorbent[<id>].heat_of_adsorption_mode[<component>]` (`constant`, `isotherm`).

Each component of each adsorbent has a **heat of adsorption mode**:

- **Constant** (the default, and the mode of every deck from an earlier version): the stored value `heat_of_adsorption[<component>]`, read according to the [convention](#heat-of-adsorption-convention) above.
- **Isotherm**: the isosteric heat that the component's isotherm implies, evaluated in each cell at each residual evaluation:

$$
\Delta H_{k,i}^{\mathrm{eff}} = q_{st,k,i} = R\thinspace T^2 \left(\frac{\partial \ln p_i}{\partial T}\right)_{q} = -R\thinspace T^2\thinspace \frac{(\partial q_i^\circ/\partial T)_{p_i}}{(\partial q_i^\circ/\partial \ln p_i)_T}
$$

| Symbol | Description | Unit |
|---|---|---|
| $q_i^\circ(p_i, T)$ | The component's isotherm on solid $k$, taken as a pure-component isotherm | mol kg⁻¹ |
| $p_i$ | Partial pressure $y_i P$ of the cell, floored at $10^{-3}$ Pa; on the fugacity basis the fugacity $\phi_i y_i P$ | Pa |
| $T$ | Temperature of the adsorbed phase: $T$ in LTE, $T_s$ in LTNE (the isotherm's temperature) | K |

The engine takes the two partial derivatives by central differences of the isotherm (relative steps $10^{-4}$), with the C++ function `adsim::IsostericHeat` (`adsim/equations/isotherm_kinds.h`). How the value behaves:

- **Langmuir family.** For an isotherm whose affinity is $b = b_0\thinspace e^{Q/RT}$ (single-site Langmuir, Henry with $k\thinspace e^{Q/RT}$), $q_{st} = Q$ at every loading. The isotherm mode then gives the constant mode with the stored value $Q$, to the finite-difference error.
- **Loading-dependent heats.** For a dual-site Langmuir, $q_{st}$ lies between the two site energies and falls as the strong site fills. For the [GAB kinds](isotherms.md#gab-and-bet-water-and-other-vapours) it includes the heat of condensation through $p_{sat}(T)$. In a breakthrough, the loaded part of the bed therefore releases less heat per mole than the clean part.
- **Mixtures.** The value is that of the pure-component isotherm at the component's partial pressure. For a competitive (extended) kind, and under the [IAST mixing rule](isotherms.md#mixture-loadings-the-mixing-rule-and-iast), this is an approximation of the mixture's isosteric heat at constant loadings. For the extended single-site Langmuir kinds with equal saturation capacities the two agree: both are the site energy $Q_i$.
- **Water-coupled kinds.** The kinds that read the adsorbed water loading take the cell's actual water loading on the same adsorbent, held fixed in the derivatives.
- **Dilute limit.** Below a partial pressure of $10^{-3}$ Pa (an absent component, or a slightly negative $y_i$ within the solver tolerance) the engine uses the value at $10^{-3}$ Pa, the Henry-limit heat.
- **Fallback.** Where the derivative is not finite, for example where the isotherm has no slope in $\ln p$, the stored constant applies in that cell.
- **Convention.** The isosteric heat is the heat released per mole adsorbed, so it enters as it is under every convention. The convention applies only to constant values. At run start, the solver warns when a component uses the isotherm and the convention is not `isosteric`.
- **No temperature dependence.** An isotherm that does not depend on temperature (for example Henry with $Q = 0$, or a Freundlich fit at one temperature) gives $q_{st} = 0$, so adsorption releases no heat. The solver warns at run start. Use the constant mode for such a component.
- **Fugacity basis.** A component whose isotherm reads its fugacity ([isotherm pressure basis](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis) `fugacity`) takes the derivatives in $\ln f_i$ with $\phi_i$ held, so the value is $q_{st,f} = R T^2 (\partial \ln f_i/\partial T)_q$, the heat on the isotherm's own basis. The energy balance then releases $q_{st,f} + \bar h_i^R$ ([Real gas](#real-gas-cubic-equation-of-state)).
- **Isothermal runs** have no energy balance, and the mode has no effect.

The heat changes with the local state, so it also enters the Jacobian through the temperature, the pressure and the mole fractions of the cell. The [verification tests](verification.md) `IsothermHeatOfAdsorption.*` check the Langmuir limit, the dual-site bounds and an adiabatic breakthrough against the constant mode.

```python
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
ads = sim.adsorbents["13X"]
ads.heat_of_adsorption_mode["CarbonDioxide"] = "isotherm"   # q_st from the isotherm in each cell
print(ads.heat_of_adsorption_mode["CarbonDioxide"], ads.heat_of_adsorption["CarbonDioxide"])
```

## Adsorbed-phase heat capacity

The **adsorbed phase heat capacity** setting of the energy balance controls how the adsorbed molecules' heat capacity is treated:

- **Constant** — enter a molar heat capacity per component.
- **Gas phase** — each component's adsorbed-phase heat capacity is taken equal to its own pure-gas molar heat capacity, $C_{p,i}\thinspace M_i$, at the temperature of the adsorbed phase (see [Equation of State](equation-of-state.md#gas-heat-capacity)). The $C_{pa,i} T$ term of the internal-energy convention uses that local value too.

## Energy source (heating / cooling)

Any step can apply a heat duty to a layer — the basis of **temperature swing (TSA)** operation. Each step has a list of energy sources, one per layer it heats or cools, each with a **power** [W]; positive values heat the layer, negative values cool it. The duty is spread uniformly over the layer, $Q_e = \text{power}/V_{\text{layer}}$, and added as a source term to the energy balance for the duration of that step. Under LTNE it enters the gas equation only ([above](#local-thermal-non-equilibrium-ltne)).

A TSA feed can also be heated or cooled through its inlet: the inlet temperature of a stream or pressure boundary can follow a linear or exponential ramp during a step (see [Boundary Conditions](boundary-conditions.md#inlet-temperature-profile)).

## Heat of reaction

A [reaction](reactions.md) on a solid releases its heat into the energy balance as the volumetric source

$$
Q_r = -\sum_r \Delta H_r(T_{cat})\thinspace \rho_{b,k}\thinspace \eta_r\thinspace r_r
$$

summed over the reactions in the cell, each with the bulk density $\rho_{b,k}$ of the solid $k$ that carries it.

| Symbol | Description | Unit |
|---|---|---|
| $\Delta H_r$ | Heat of reaction per mole of extent, **negative for an exothermic reaction** | J mol⁻¹ |
| $r_r$ | Intrinsic rate per kg of the solid that carries the reaction | mol kg⁻¹ s⁻¹ |
| $\eta_r$ | Effectiveness factor (a constant, or from the Thiele modulus; [Reactions](reactions.md)) | – |
| $T_{cat}$ | Catalyst temperature: $T$ under LTE, $T_s$ under LTNE | K |

The sign convention is the opposite of the heat of adsorption's: an exothermic reaction has $\Delta H_r < 0$ and gives $Q_r > 0$, while an exothermic adsorption has a positive stored heat of adsorption. The reaction's **heat mode** sets how $\Delta H_r$ depends on temperature:

- **Kirchhoff** (the default): $\Delta H_r(T) = \Delta H_{ref} + \sum_j \nu_j \int_{T_{ref}}^{T} C_{p,j}\thinspace dT$, with the molar gas heat capacities of the energy balance (for constant heat capacities, $\Delta C_p\thinspace(T - T_{ref})$). $T_{ref}$ is the reference temperature of the reaction, 298.15 K by default.
- **Constant**: $\Delta H_r = \Delta H_{ref}$.

Under LTE $Q_r$ enters the single energy equation; under LTNE it is released on the catalyst, in the solid equation. $Q_r$ is 0 in a void region and in an isothermal run.

## Condensation on the solid (liquid hold-up)

!!! note "New in 0.19"
    The heat of the liquid hold-up on the solid. Not validated against measured in-bed condensation.

When a component condenses on the solid ([Condensation on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up)), the hold-up $L$ [mol per m³ of bed] adds its heat capacity to the bed and releases its latent heat there. The liquid has the [wall film](wall-energy-balance.md#liquid-film-on-the-inner-wall)'s enthalpy, $h_v(T_s) - \Delta h_v(T_s)$, at the solid temperature $T_s$.

**LTE** (one temperature $T = T_s$). The bed heat capacity of the [LTE balance](#local-thermal-equilibrium-lte) and its source become

$$
C_{bed} \to C_{bed} + L\,C_{p,L}(T), \qquad S_e \to S_e + \Delta h_v(T)\,\frac{\partial L}{\partial t}
$$

**LTNE.** The hold-up sits on the solid: the [solid balance](#local-thermal-non-equilibrium-ltne) takes

$$
C_{solid} \to C_{solid} + L\,C_{p,L}(T_s), \qquad S_e \to S_e + \left[\Delta h_v(T_s) + \int_{T_s}^{T_g} C_{p,v}\,dT\right]\frac{\partial L}{\partial t}
$$

The integral is the vapour's sensible heat between the gas temperature, at which it leaves the gas, and the solid temperature, at which it condenses. The gas balance takes no term: it is in temperature form, and a sink at the gas temperature leaves it unchanged (as for the wall film, [Liquid film on the inner wall](wall-energy-balance.md#liquid-film-on-the-inner-wall)).

$\Delta h_v(T) = R T^2\,\mathrm{d}\ln p_{sat}/\mathrm{d}T$ is the latent heat on the vapour-pressure curve that sets the saturation (Clausius–Clapeyron, `LatentHeatOfVaporisation`), so the condensation equilibrium and its heat agree; it is 0 at and above the critical temperature. $C_{p,L}$ is the heat capacity of the saturated liquid (`LiquidHeatCapacity`, [liquid properties](equation-of-state.md#liquid-properties-and-latent-heat)). Evaporation is the same term with $\partial L/\partial t < 0$: it cools the bed. The energy of the gas, the solid and the hold-up is conserved; the verification test `test_liquid_holdup.cpp` checks it to $2\times10^{-3}$ of the latent heat, and that a rigid closed cell warms by $(C_{bed} + L C_{p,L})\,\mathrm{d}T = (\Delta h_v - R T)\,\mathrm{d}n$ to first order.

| Symbol | Description | Unit |
|--------|-------------|------|
| $L$ | Liquid hold-up on the solid, per m³ of bed | mol m⁻³ |
| $C_{p,L}$ | Heat capacity of the saturated liquid at $T_s$ | J mol⁻¹ K⁻¹ |
| $\Delta h_v$ | Latent heat of vaporisation at $T_s$ | J mol⁻¹ |
| $C_{p,v}$ | Ideal-gas heat capacity of the vapour | J mol⁻¹ K⁻¹ |

In an [isothermal run](#isothermal-mode) the hold-up still takes and gives back moles, at the isothermal temperature, with no energy terms.

## Cycle energy balance

!!! note "New in 0.19"
    The cycle energy balance: the KPI fields `energy_balance_error`, `trapezoid_energy_balance_error`, `energy_in`, `energy_out`, `heat_exchanged`, `energy_conversion` and `energy_stored_change`, and the run-health check `ENERGY_BALANCE`.

After every cycle the engine closes the energy balance of the column, beside the [cycle mole balance](performance-metrics.md#how-the-kpis-are-integrated-and-the-mole-balance). The control volume is the bed plus the wall. The closure is

$$
e = \frac{H_{in} - H_{out} + Q + C - \Delta E}{S}
$$

| Term | What it is |
|---|---|
| $H_{in}$, $H_{out}$ | Enthalpy that the endpoints carry into and out of the bed over the cycle, $\int \sum_c \dot n_c\,[h_c(T) - h_c(T_{ref})]\,dt$, at the stream-side temperature of each endpoint (the inlet temperature after any compressor; the bed-end temperature at an outlet), plus $\bar h_c^R$ at the endpoint's $T$, $P$ and composition with a cubic equation of state, with the component flows that the mole balance uses and the gas heat capacity of the energy balance ([Equation of State](equation-of-state.md#gas-heat-capacity)) |
| $Q$ | Heat into the column: the step [energy sources](#energy-source-heating-cooling), the heating medium's [jacket](wall-energy-balance.md#heating-medium-jacket) and [internal exchanger](wall-energy-balance.md#internal-heat-exchanger), the surroundings through the wall's outer face, and conduction through the wall's two end faces (zero for the zero-flux end condition) |
| $C$ | Conversions inside the column: the heat of adsorption released, $\sum_k \rho_{b,k} \sum_i \Delta H^{\mathrm{eff}}_{k,i}\,\partial q_{k,i}/\partial t$, and the heat of condensation released on the solid and on the wall (the model's own source terms, so the [convention](#heat-of-adsorption-convention) and the [heat mode](#heat-of-adsorption-from-the-isotherm) match), plus the sensible enthalpy that the moles carry when they leave the gas at its temperature (with $\bar h_i^R$ for a real gas) and join the adsorbed phase or the liquid at theirs |
| $\Delta E$ | Change over the cycle of the energy stored in the gas, $\epsilon_t (\sum_c c_c [h_c(T) - h_c(T_{ref})] - P)$ (with a cubic equation of state $\epsilon_t (C\tilde h - P)$, $\tilde h = \sum_c y_c[h_c(T) - h_c(T_{ref})] + h^R$ and the real $C$); the solid, $\rho_b C_{p,s}(T_s - T_{ref})$; the adsorbed phase, $\sum_k \rho_{b,k} \sum_i q_{k,i} \int_{T_{ref}}^{T_s} C_{pa,i}\,dT$; the wall, $\rho_w C_{p,w}(T_w - T_{ref})$; and the liquid hold-up and wall film, $L \int_{T_{ref}}^{T} C_{p,L}\,dT$ |
| $S$ | The scale: the gross endpoint enthalpy $\int \sum_c \lvert \dot n_c \rvert\,\lvert h_c - h_{c,ref}\rvert\,dt$, plus the gross heat (the magnitudes, cell by cell, of every heat and conversion term), plus $\lvert \Delta E \rvert$ |

$T_{ref}$ is 298.15 K. Any fixed value gives the same closure once the moles close, because every term that depends on it is a multiple of a change of moles; the gross enthalpy in the scale does depend on it. The error is NaN when the scale is round-off (below $10^{-12}$ of the stored energy).

The integrals are KPI quadratures, integrated by the solver alongside the solution ([Performance Metrics](performance-metrics.md#how-the-kpis-are-integrated-and-the-mole-balance)). `trapezoid_energy_balance_error` takes the endpoint enthalpy from the trapezoid over the logged endpoint samples instead; the heat and conversion terms are quadratures in both.

**What it measures.** The energy balances above are solved in temperature form: the convection is $u \rho_g C_{p,g}\,\partial T/\partial z$, discretised as $\rho_g C_{p,g} \bar u\,(T_{e} - T_{w})$ with the cell's own $\rho_g C_{p,g}$, not as the difference of conservative enthalpy fluxes. For the continuous equations the closure is exact; for the discretised ones it is not. The closure therefore measures how far the discretised balances are from conserving energy. A closed bed closes to the integrator's accuracy (below $10^{-8}$ in the verification tests, with adsorption, LTNE, a wall, a jacket, the surroundings and condensation on the solid or the wall). A temperature front that moves through the bed opens it in proportion to the cell width: nitrogen fed 50 K above the bed temperature gives $-3.0 \times 10^{-2}$ on 10 cells, $-9.9 \times 10^{-3}$ on 40 and $-2.8 \times 10^{-3}$ on 160. A heat source that the closure does not see keeps it open whatever the grid; the [run-health check](run-health.md#energy_balance) `ENERGY_BALANCE` looks for that.

**Not covered.**

- An [isothermal run](#isothermal-mode) has no energy balance: the error is NaN.
- A deck with [reactions](reactions.md) is NaN: the heat of reaction needs the formation enthalpies of the components, which the closure does not have.
- The species dispersive fluxes carry no enthalpy in the energy balances; the closure sees that approximation as part of its error.

The fields are on every KPI record of the cycle (the same value for each tracked component) in `sim.kpis()`, `kpi_table()` and the CLI's `--json` output, and the error is in `sim.run_health().cycles` (`energy_balance_error`) for every deck, tracked components or not. In C++, `ComputeCycleEnergyBalance` (adsim/solver/kpi_history.h) gives the terms in more detail (energy sources, medium, surroundings, wall ends, adsorption, condensation), and `BoundaryLog::GetStepBalance` the terms of each step (`StepBalance`, adsim/solver/kpi_quadrature.h).

```python
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
sim.run(cycles=2)
k = sim.kpis()[0]
print(k.energy_balance_error, k.energy_in, k.energy_out, k.heat_exchanged, k.energy_conversion, k.energy_stored_change)
print([c.energy_balance_error for c in sim.run_health().cycles])
```

## Isothermal mode

Many validation cases and short-cut studies assume an isothermal column. Selecting **Isothermal** removes the fluid, solid and wall temperatures from the set of unknowns altogether and holds them at

$$
T = T_s = T_w = T_{\text{iso}}, \qquad \frac{\partial T}{\partial t} = 0
$$

for the whole run. $T_{\text{iso}}$ is the initial-condition temperature by default; untick **Use the initial-condition temperature** to enter a different value.

Because no energy equation is solved:

- the heat of adsorption, the heat of reaction, the bed–wall and wall–ambient heat transfer, the wall temperature boundary condition, a step's heating medium and internal heat exchanger, and any step **Energy Sources** have no effect (the logged energy sources and medium duties are zero);
- inlet stream temperatures (and inlet temperature ramps) are ignored — every gas entering or leaving the column, and every stream-side temperature used by valves and pumps, is at $T_{\text{iso}}$; compressors do not heat the gas they deliver;
- compressor and vacuum-pump **power** is still computed, using $T_{\text{iso}}$ as the suction temperature;
- every logged temperature (gas, solid and wall) equals $T_{\text{iso}}$.

Gas properties (density, viscosity, diffusivities), the isotherms and the reaction rates are all evaluated at $T_{\text{iso}}$. Dropping the three temperature unknowns per cell makes the system smaller (and its banded Jacobian narrower), so isothermal runs are faster than an equivalent non-isothermal run with the heat-transfer coefficients and heats of adsorption set to zero, and give the same answer as that limit.

Existing decks keep solving the energy balance; the isothermal switch is stored in the deck only from this version on.
