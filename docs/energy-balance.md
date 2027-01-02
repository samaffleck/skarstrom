## Energy Balance

This page gives the energy balances of the bed: the gas, the solid, the adsorbed phase and the liquid hold-up. It also gives the heat of adsorption, the energy sources, the heat of reaction, the cycle energy balance and the isothermal mode. The wall has its own balance on the [Wall Energy Balance](wall-energy-balance.md) page. Read [Mass Balance](mass-balance.md) and [Equation of State](equation-of-state.md) first. To compare with a different model or a paper, also read [Matching Another Model](model-conventions.md).

The residuals are in `core/src/equations/adsorbent_equations.cpp`:

| Item | Function |
|---|---|
| LTE balance (one temperature) | `UpdateTemperatureWith` |
| LTNE gas balance | `UpdateFluidTemperatureWith` |
| LTNE solid balance (LTE: $T_s = T$) | `UpdateSolidTemperature` |
| Heat released per mole adsorbed | `AdsorptionHeat`, and `RealGasEnergyTerms::HeatReleased` for a real gas |
| Heat of reaction | `UpdateReactions` |
| Wall balance | `UpdateWallTemperature` ([Wall Energy Balance](wall-energy-balance.md)) |

### Select the energy model

Two deck settings select the energy model:

| Setting | Path | Values | Default |
|---|---|---|---|
| Energy balance mode | `energy_balance.energy_balance_mode` | `non_isothermal`, `isothermal` | `non_isothermal` |
| Thermal equilibrium mode | `bed.thermal_equilibrium_mode` | `lte`, `ltne` | `lte` |

- **Non-isothermal**: the engine solves the energy balance. It solves the LTE or the LTNE balance below, and the [wall energy balance](wall-energy-balance.md).
- **Isothermal**: the engine does not solve temperatures. Refer to [Isothermal mode](#isothermal-mode).

## Local Thermal Equilibrium (LTE)

LTE is the default. It assumes that the gas and the solid exchange heat instantaneously. Thus they have one temperature $T$, and the engine solves one energy equation in each cell:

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
| $C_{p,g}$       | Gas heat capacity: the ideal-gas $C_{p0}(T)$ at the local temperature, or the constant values when `fluid.gas_heat_capacity_mode` = `constant` ([Equation of State](equation-of-state.md#gas-heat-capacity)) | J kg⁻¹ K⁻¹ |
| $C_{p,s}$       | Heat capacity of the solids of the layer (mass-fraction average, [Mixed Layers](mixed-layers.md#mixing-rules)) | J kg⁻¹ K⁻¹     |
| $C_{pa,i}$      | Adsorbed-phase molar heat capacity of component $i$ ([below](#adsorbed-phase-heat-capacity)) | J mol⁻¹ K⁻¹ |
| $T$             | Gas and solid temperature                           | K              |
| $T_w$           | Wall temperature                                    | K              |
| $P$             | Pressure                                            | Pa             |
| $u$             | Superficial velocity                                | m s⁻¹          |
| $\epsilon_t$    | Total void fraction (bed and intra-particle)        | –              |
| $\rho_g$        | Gas density                                         | kg m⁻³         |
| $\rho_b$        | Bulk density of the solids of the layer, $\sum_k \rho_{b,k}$, plus the cores of [core-shell pellets](kinetic-models.md#core-shell-pellets) | kg m⁻³         |
| $\rho_{b,k}$    | Bulk density of solid $k$ in the layer (mass of solid $k$ per bed volume) | kg m⁻³ |
| $\lambda$       | Effective axial thermal conductivity                | W m⁻¹ K⁻¹      |
| $h_i$           | Internal (bed-to-wall) heat transfer coefficient    | W m⁻² K⁻¹      |
| $d_i$           | Column internal diameter (the hydraulic diameter for a non-circular column) | m              |
| $q_{k,i}$       | Loading of component $i$ on solid $k$               | mol kg⁻¹       |
| $\Delta H_{k,i}^{\mathrm{eff}}$ | Heat released per mole of component $i$ adsorbed on solid $k$ (positive for exothermic adsorption) | J mol⁻¹ |
| $Q_e$           | Step [energy source](#energy-source-heating-cooling) power per unit bed volume | W m⁻³ |
| $Q_r$           | [Heat of reaction](#heat-of-reaction) released per unit bed volume | W m⁻³ |
| $a_x h_x$, $T_m$ | Conductance per bed volume and medium temperature of the internal heat exchanger ([Wall Energy Balance](wall-energy-balance.md#internal-heat-exchanger)). The term is 0 outside a step with an exchanger and in a void region | W m⁻³ K⁻¹, K |

Notes on the terms:

- **Solids.** The sums go over the solids $k$ of the layer ([Mixed Layers](mixed-layers.md)). A layer of one solid has one term, with $\rho_{b,k} = \rho_b$.
- **Heat of adsorption.** The adsorption term is the heat that adsorption releases. Each adsorbent stores one value for each component, `adsorbent[<id>].heat_of_adsorption[<component>]` [J/mol, bounds 0 to $10^6$]. Enter it as a **positive** number for exothermic adsorption. The [heat of adsorption convention](#heat-of-adsorption-convention) changes this value into $\Delta H_{k,i}^{\mathrm{eff}}$. With the default `isosteric` convention, $\Delta H_{k,i}^{\mathrm{eff}}$ is the stored value. A component can also use the isosteric heat of its isotherm at the state of the cell ([Heat of adsorption from the isotherm](#heat-of-adsorption-from-the-isotherm)). Thus a bed that adsorbs ($\partial q_{k,i}/\partial t > 0$) becomes hotter, and a bed that desorbs becomes colder. [Matching Another Model](model-conventions.md#heat-of-adsorption-sign) has a worked sign example.
- **Loading rate.** $q_{k,i}$ is the total loading of the solid, which includes the slow site of a dual-rate model. For a pair that a [reaction](reactions.md) changes, the heat of adsorption multiplies only the transfer flux $J = \partial q/\partial t - R$. Thus the engine does not count the heat of the reaction two times.
- **Convection.** The convective term uses the face temperature that the selected advection scheme reconstructs. The mole fractions use the same scheme.
- **Conduction.** Each face has one conductive flux: the two half cells in series over the distance between the cell centres. Thus heat is conserved where the cell width or $\lambda$ changes at a layer interface ([Numerics](numerics.md#spatial-discretisation-cell-centred-finite-volumes)). No heat goes through the two bed ends by conduction. No heat goes by conduction through the gas across a face between the bed and a void region, where $\lambda = 0$.
- **Wall.** The term $\tfrac{4 h_i}{d_i}(T - T_w)$ couples this equation to the [wall energy balance](wall-energy-balance.md).
- **Cross-section.** The convective and conductive terms are for a constant cross-section. For an area that varies along the bed (a [tapered bed](deck-file-format.md#tapered-bed-shape-version-7) or a [radial annulus bed](deck-file-format.md#radial-annulus-bed-shape-version-8)), each face flux takes the ratio of the face area to the mean area of the cell ([Numerics](numerics.md#spatial-discretisation-cell-centred-finite-volumes)).
- **Closures.** $\lambda$ and $h_i$ are constants, or they come from the [transport correlations](transport-correlations.md).

### Liquid fluid

A deck with `fluid.phase` = `liquid` ([Liquid fluid](equation-of-state.md#liquid-fluid)) solves the same balance with two changes:

- $C_{p,g}$ is the molar heat capacity of the solvent liquid, $C_{p,L}(T)$, for each component (a dilute solution). The constant mode of `fluid.gas_heat_capacity_mode` replaces it with the user's values.
- The pressure work is $\epsilon_t\thinspace \alpha_P\thinspace T\thinspace (v_0/v)\thinspace \partial P/\partial t$, with the expansivity $\alpha_P$ and the molar volume $v$ of the weakly compressible liquid (`WeaklyCompressibleLiquidEOS::ApplyPressureWork` in `adsim/equations/equation_of_state.h`). For an ideal gas this factor is 1.

## Local Thermal Non-Equilibrium (LTNE)

Use LTNE (`bed.thermal_equilibrium_mode` = `ltne`) when the gas–solid heat transfer is not fast, for example with large particles or fast cycles. The engine then solves **one gas and one solid temperature equation** in each cell. A gas–particle heat transfer term couples them. LTNE needs a **particle heat transfer model** and its coefficient ([Transport Correlations](transport-correlations.md#particle-heat-transfer-ltne-only)). With LTNE, the solid temperature is a separate result variable.

The gas temperature $T$ obeys

$$
\begin{aligned}
&\epsilon_t \rho_g C_{p,g} \frac{\partial T}{\partial t}
+ u \rho_g C_{p,g} \frac{\partial T}{\partial z}
- \frac{\partial}{\partial z}\left(\lambda \frac{\partial T}{\partial z}\right)
+ g\thinspace\frac{4 h_i}{d_i} (T - T_w)
+ h_p^{vol} (T - T_s) \\
&\qquad - \epsilon_t \frac{\partial P}{\partial t}
- Q_e
- g\thinspace a_x h_x \left(T_m - T\right)
= 0
\end{aligned}
$$

The solid temperature $T_s$ obeys, in each bed cell (a void region has no solid):

$$
\begin{aligned}
&\Big(\rho_b C_{p,s} + \sum_k \rho_{b,k} \sum_{i=1}^{N} C_{pa,i}\thinspace q_{k,i}\Big) \frac{\partial T_s}{\partial t}
- \frac{\partial}{\partial z}\left(\lambda_s \frac{\partial T_s}{\partial z}\right)
- h_p^{vol} (T - T_s)
+ (1 - g)\thinspace\frac{4 h_i}{d_i} (T_s - T_w) \\
&\qquad - \sum_k \rho_{b,k}\sum_{i=1}^{N}\Delta H_{k,i}^{\mathrm{eff}}\thinspace\frac{\partial q_{k,i}}{\partial t}
- Q_r
- (1 - g)\thinspace a_x h_x \left(T_m - T_s\right)
= 0
\end{aligned}
$$

| Symbol | Description | Unit |
|---|---|---|
| $T_s$ | Solid (adsorbent) temperature | K |
| $h_p^{vol}$ | Volumetric gas–solid heat transfer coefficient, $h_p a_v$ ([Transport Correlations](transport-correlations.md#particle-heat-transfer-ltne-only)) | W m⁻³ K⁻¹ |
| $g$ | Gas share of the bed-to-wall exchange and of the internal exchanger: $\epsilon_b$ in a packed layer, 0 in a structured layer ([Wall Energy Balance](wall-energy-balance.md)) | – |
| $\epsilon_b$ | Bed void fraction (the open frontal area $\phi$ in a structured layer) | – |
| $\lambda_s$ | Axial conductivity of the solid: $(1-\phi)\thinspace k_s$ in a structured layer, 0 in a packed layer ([below](#solid-conduction-in-structured-layers)) | W m⁻¹ K⁻¹ |

The other symbols are those of the LTE equation. The two equations share the terms as follows:

| Equation | Terms |
|---|---|
| **Gas** | The full gas hold-up $\epsilon_t \rho_g C_{p,g}$ (with the gas in the particle pores), the convection, the pressure work $\epsilon_t\thinspace\partial P/\partial t$ and the step energy source $Q_e$. An [energy source](#energy-source-heating-cooling) heats only the gas. |
| **Solid** | The heat capacity of the solid and of the adsorbed phase, the heat of adsorption at $T_s$ ([below](#heat-of-adsorption-convention)), and the [heat of reaction](#heat-of-reaction), which the catalyst releases. |
| **Shared** | The bed-to-wall exchange and the internal heat exchanger. The gas takes the share $g$ and the solid takes $1 - g$. In a packed layer $g = \epsilon_b$. In a structured layer $g = 0$, so the solid takes all of the wall exchange and all of the exchanger heat. |

The $\lambda$ of the gas equation is the axial thermal conductivity model of the layer. In a packed layer the solid equation has no conduction term. Thus all of $\lambda$ is in the gas equation. With Yagi and Kunii, $\lambda$ includes their stagnant term, which is the conduction through the packing. In a structured layer, the channel conduction model divides the conduction between the gas and the solid (below).

### Solid conduction in structured layers

In a monolith or a laminate, the channel walls are continuous along the column. Thus, under LTNE, the solid energy balance has its own axial conduction term, $-\partial_z(\lambda_s\thinspace\partial_z T_s)$, with

$$
\lambda_s = (1-\phi)\thinspace k_s
$$

| Symbol | Description | Unit |
|---|---|---|
| $\phi$ | Open frontal area of the structured layer | – |
| $k_s$ | Effective solid conductivity of the layer: the solid-volume average over the solids of its composition ([Mixed Layers](mixed-layers.md#mixing-rules)) | W m⁻¹ K⁻¹ |
| $k_g$ | Gas thermal conductivity | W m⁻¹ K⁻¹ |

- **Face conductance.** The face between cells $j$ and $j+1$ conducts as the two half cells in series, $G = 1/\left(\Delta z_j/(2\lambda_{s,j}) + \Delta z_{j+1}/(2\lambda_{s,j+1})\right)$. On a uniform grid this is the harmonic mean of $\lambda_s$.
- **Packed layers and voids.** The particles of a packed bed touch only at points, so $\lambda_s = 0$ there and in a void region. No heat goes through a face that touches a packed layer or a void, or through the two bed ends. A bed without a structured layer has no such term.
- **Gas conductivity.** Under LTNE the conductivity of the gas equation is that of the gas only, $\phi\thinspace k_g$ (the [channel conduction](transport-correlations.md#channel-conduction-structured-layers) model). Under LTE the same model gives the single temperature the sum $\phi\thinspace k_g + (1-\phi)\thinspace k_s$.
- **Wall exchange.** The bed-to-wall exchange of a structured layer goes into the solid ($g = 0$). The gas gets to the column wall only through the channel walls ([Wall Energy Balance](wall-energy-balance.md)).
- **LTE with a structured layer.** The engine accepts it, but it gives a warning at run start. LTE makes the exchange between the gas and the thin channel walls instantaneous. Use LTNE.

## Real gas (cubic equation of state)

!!! note "New in 0.21"
    The real-gas terms of the energy balances are new in 0.21 (`fluid.equation_of_state`, see [Equation of State](equation-of-state.md#real-gas-cubic-equation-of-state)).

With a cubic equation of state (`fluid.equation_of_state` = `peng_robinson` or `soave_redlich_kwong`), the gas energy balance has three more terms. The derivation:

1. Start from the gas energy per bed volume, $\epsilon_t U_g$, with $U_g = H_g - P$ (exact for all fluids) and $H_g = \sum_i c_i \bar h_i$.
2. Subtract $\bar h_i$ times each component balance.
3. Use the Gibbs–Duhem relation

$$
\sum_i c_i\thinspace d\bar h_i = C\tilde c_p\thinspace dT + (1 - T\beta)\thinspace dP,\qquad \beta = \Big(\frac{\partial \ln \tilde v}{\partial T}\Big)_{P,y}
$$

For LTE the result is

$$
\begin{aligned}
&\Big(\epsilon_t C\tilde c_p + \rho_b C_{p,s} + \sum_k\rho_{b,k}\sum_i C_{pa,i}q_{k,i}\Big)\frac{\partial T}{\partial t}
+ uC\tilde c_p\frac{\partial T}{\partial z} - \frac{\partial}{\partial z}\Big(\lambda\frac{\partial T}{\partial z}\Big) + \frac{4h_i}{d_i}(T - T_w) \\
&\qquad - \epsilon_t\thinspace T\beta\thinspace\frac{\partial P}{\partial t} + u\thinspace(1 - T\beta)\thinspace\frac{\partial P}{\partial z}
- \sum_k\rho_{b,k}\sum_i \Delta H^{\rm eff}_{k,i}\frac{\partial q_{k,i}}{\partial t} - Q_e - Q_r - a_xh_x(T_m - T) = 0
\end{aligned}
$$

The LTNE gas equation has the same three changes:

| Term | Real gas | Ideal gas |
|---|---|---|
| **Gas heat capacity** | $C\tilde c_p = C(\tilde c_{p0} + c_p^R) = \rho_g C_{p,g} + C c_p^R$, with the residual heat capacity $c_p^R$ of the cubic at the $T$, $1/C$ and composition of the cell ([Gas heat capacity](equation-of-state.md#gas-heat-capacity)) | $\rho_g C_{p,g}$ |
| **Pressure work** | $\epsilon_t T\beta\thinspace\partial P/\partial t$ | $\epsilon_t\thinspace\partial P/\partial t$ ($T\beta = 1$) |
| **Flow work** | $u(1 - T\beta)\thinspace\partial P/\partial z$ | 0 |

The flow work is the sum of two terms: the Joule–Thomson expansion term $-u T\beta\thinspace\partial P/\partial z$ and the frictional heating $+u\thinspace\partial P/\partial z$. The frictional heating is the drag power $-u\thinspace\partial P/\partial z > 0$ of the flow through the packing. For an ideal gas the two terms cancel exactly. Thus the ideal-gas balance has neither term. For steady adiabatic flow through an inert bed, the equation gives $dT/dP = \tilde v(T\beta - 1)/\tilde c_p = \mu_{JT}$, the Joule–Thomson coefficient: a throttled real gas becomes colder. This is the temperature equation of Bird, Stewart & Lightfoot (*Transport Phenomena*, 2nd ed., eq. 11.2-5), with the viscous dissipation written for flow through a porous medium.

Discretisation (`RealGasEnergyTerms` in `adsorbent_equations.cpp`):

- **Flow work.** The engine uses the face pressures of the cell, $\bar u(1 - T\beta)(P_e - P_w)$, as for the convection (`FlowWork`).
- **Pressure work.** The pressure of a real gas is an algebraic unknown ([Numerics](numerics.md#real-gas-pressure-explicit-residual-and-face-roots)). Thus the integrator does not control the error of its own $\dot P$. The engine calculates $\dot P$ from the equation of state and the time derivatives of the differential unknowns (`PressureRate`): $\dot P = (\partial P/\partial T)_{C,y}\dot T + (\partial P/\partial C)_{T,y}\dot C + \sum_j (\partial P/\partial y_j)_{T,C}\dot y_j$. This is equal to the true $\dot P$ wherever the EOS residual is satisfied.

**Heat of adsorption.** The heat released per mole adsorbed is $\bar h_i(T, P, y) - \tilde h_{a,i}$: the partial molar enthalpy of the gas minus the molar enthalpy of the adsorbed phase. Let $q_{st,p} = R T^2(\partial\ln p_i/\partial T)_q$ be the isosteric heat of an isotherm in the partial pressure $p_i = y_i P$. Let $q_{st,f} = R T^2(\partial\ln f_i/\partial T)_q$ be the isosteric heat of an isotherm in the fugacity $f_i = \phi_i y_i P$. Then

$$
\bar h_i - \tilde h_{a,i} = q_{st,f} + \bar h_i^R = \bar Z_i\thinspace q_{st,p}
$$

| Symbol | Description | Unit |
|---|---|---|
| $\bar Z_i$ | Partial molar compressibility, $P\bar v_i/(RT)$ | – |
| $\bar h_i^R$ | Partial molar residual enthalpy | J mol⁻¹ |
| $\phi_i$ | Fugacity coefficient | – |

- The first equality is exact: $\bar h_i = h_i^{ig} + \bar h_i^R$ and $\tilde h_{a,i} = h_i^{ig} - q_{st,f}$.
- For a pure gas, the second equality is also exact. Along an isostere $\ln f = \ln P + \ln\phi$, with $(\partial\ln\phi/\partial T)_P = -h^R/(RT^2)$ and $(\partial\ln\phi/\partial P)_T = (Z - 1)/P$. For a mixture, the second equality uses the partial molar compressibility.

Each isotherm reads its partial pressure or its fugacity ([the isotherm pressure basis](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis), `adsorbent[<id>].isotherm_pressure_basis[<component>]`). The engine releases the heat on the same basis:

| `isotherm_pressure_basis` | Heat released per mole adsorbed |
|---|---|
| `partial_pressure` (default) | $\Delta H^{\rm eff} = \bar Z_i\thinspace q_{st}$ |
| `fugacity` (*New in 0.21.*) | $\Delta H^{\rm eff} = q_{st} + \bar h_i^R$ |

- $q_{st}$ is the heat on the basis of the isotherm, **after** the [heat of adsorption convention](#heat-of-adsorption-convention). It is the stored constant, or the isosteric heat of the isotherm in its own variable ([Heat of adsorption from the isotherm](#heat-of-adsorption-from-the-isotherm)).
- $\bar Z_i$ and $\bar h_i^R$ are those of the gas state of the cell.
- With the ideal gas, the two rules give $q_{st}$.
- The conventions (`isosteric_rt`, `internal_energy`, ...) are ideal-gas definitions from the source papers. The engine applies them as they are, before the rule.
- A calorimetric heat is already $\bar h_i - \tilde h_a$. On the partial-pressure basis, store it divided by $\bar Z_i$ at the state of the measurement. On the fugacity basis, store it minus $\bar h_i^R$ at that state.

Example: pure CO₂ (Peng–Robinson) on a Langmuir isotherm of the fugacity, with $Q$ = 25 kJ/mol, at 303 K and 2.5 bar. Then $q_{st,p}$ = 25 228.4 J/mol and $Z q_{st,p} = Q + h^R$ = 24 899.4 J/mol (`RealGasPhysics.HeatOfAdsorptionIsZTimesThePartialPressureHeat`). The test `FugacityBasisRuns.HeatReleasedInAClosedCellOnEachBasis` heats a closed cell of CO₂ at 20 bar on each basis. It checks the heat that the engine releases in each cell: $Z Q$ for the Langmuir in the partial pressure, and $Q + h^R = Z q_{st,p}$ for the Langmuir in the fugacity.

**Heat of reaction.** The gas species of a reaction enter and leave the gas with their real partial molar enthalpies. Thus the heat of reaction is $\Delta H_r^{ig}(T) + \sum_i\nu_i\bar h_i^R$, with the sum over the gas species. Adsorbed species have no departure term. The reaction activities stay on the partial-pressure basis ([Reactions](reactions.md)).

**Not changed.** These terms keep their ideal-gas form with a real gas. This is an approximation:

- The dispersive fluxes of the species carry no enthalpy, as for the ideal gas.
- The condensation terms (wall film and liquid hold-up) keep their ideal-gas vapour enthalpy and their partial-pressure driving force.

## Heat of adsorption convention

The stored value `adsorbent[<id>].heat_of_adsorption[<component>]` is positive for exothermic adsorption. [Matching Another Model](model-conventions.md#heat-of-adsorption-sign) has a worked sign example. The **heat of adsorption convention** of the fluid (`fluid.heat_of_adsorption_convention`) tells the engine how to read the stored value. The convention gives the heat released per mole adsorbed, $\Delta H_{k,i}^{\mathrm{eff}}$, which multiplies $\rho_{b,k}\thinspace \partial q_{k,i} / \partial t$ in the source term. In the table, $\Delta H_i$ is the stored value of the adsorbent (positive for exothermic adsorption). The C++ function is `AdsorptionHeat` (`adsorbent_equations.cpp`).

| Convention | Stored value | $\Delta H_i^{\mathrm{eff}}$ | Used by |
|---|---|---|---|
| `isosteric` (default) | isosteric heat $q_{st} = -\Delta H_{ads}$ (positive) | $\Delta H_i$ | Casas & Mazzotti, Ruthven |
| `internal_energy` | the heat of an energy balance that gives the gas $C_{p,i} T$ and the adsorbed phase $C_{pa,i} T - \Delta H_i$ | $\Delta H_i + (C_{p,i} - C_{pa,i})\thinspace T$ | Haghpanah 2013, Ward & Pini |
| `isosteric_rt` | $-\Delta U_i$, the internal energy of adsorption | $\Delta H_i + R\thinspace T$ | Yancy-Caballero 2020 (PEESEgroup PSA) |
| `isosteric_rt_sensible` | $-\Delta U_i$ | $\Delta H_i + R\thinspace T + (\tilde{C}_{p,g} - C_{pa,i})\thinspace T$ | Ward & Pini 2022 (Eq. A4) |

| Symbol | Description | Unit |
|---|---|---|
| $T$ | Temperature of the adsorbed phase: the bed temperature in LTE, the solid temperature in LTNE | K |
| $C_{p,i}$ | Molar heat capacity of the component in the fluid phase: its gas value; on a liquid, the $C_{p,L}$ of the solvent | J mol⁻¹ K⁻¹ |
| $C_{pa,i}$ | Adsorbed-phase molar heat capacity of the component | J mol⁻¹ K⁻¹ |
| $\tilde{C}_{p,g}$ | Molar heat capacity of the gas mixture in the cell, $\sum_j y_j M_j C_{p,j}$ (ideal-gas part) | J mol⁻¹ K⁻¹ |

**`internal_energy`.** Haghpanah et al. (2013, Eq. A.8) write a term $-C_{pa}\thinspace T\thinspace\sum \partial q/\partial t$. Their gas balance has the matching term $+C_{p,g}\thinspace T\thinspace\sum \partial q/\partial t$ through $\partial P/\partial t$. Thus one mole adsorbed releases $\Delta H + (C_{p,g} - C_{pa})\thinspace T$. The gas balance of this engine is in temperature form. It has no term for the moles that adsorb, so this heat is the full source. With $C_{pa,i} = C_{p,i}$, the usual choice of those papers, `internal_energy` gives the same result as `isosteric`.

**`isosteric_rt_sensible`.** The term $(\tilde{C}_{p,g} - C_{pa,i})\thinspace T$ depends on the local composition. It is zero where the molar heat capacity of the gas is equal to that of the adsorbed component (for example pure CO₂ with $C_{pa} = C_{p,g}$). It is negative in a light carrier gas such as helium. Ward & Pini (Eq. A4) have this term because they write the gas enthalpy as $\omega_g C_{p,g} T$. For CO₂ in helium with their constant 840 J/(kg K), the term is $-33.6\thinspace(1 - y_{\mathrm{CO_2}})\thinspace T$ J/mol, up to approximately 10 kJ/mol in helium.

!!! note "Changed in 0.19.1"
    `internal_energy` released $\Delta H_i - C_{pa,i}\thinspace T$ before 0.19. That counted the adsorbed-phase term without its gas-side partner, about 9 kJ/mol too little heat at 300 K with $C_{pa} = 30.7$ J/(mol K): with $\Delta H = 0$ and $C_{pa} = C_p$ an adiabatic breakthrough cooled the bed by about 90 K, and the CO₂ front of the Haghpanah et al. (2013) Sect. 5 breakthrough came about 70 s late (606 s against 533 s). The verification test `InternalEnergyConvention.*` checks the new form.

!!! note "New in 0.19.1"
    The convention `isosteric_rt_sensible`.

**`isosteric_rt`.** The isosteric heat follows the ideal-gas relation $q_{st} = -\Delta U + RT$ at the local temperature. A constant `isosteric` value sets it at one temperature only. For CO₂ on 13X at 313–363 K, the two differ by $R\thinspace\Delta T \approx 0.4$ kJ/mol, approximately 1 %.

## Heat of adsorption from the isotherm

!!! note "New in 0.14"
    The parameter `adsorbent[<id>].heat_of_adsorption_mode[<component>]` (`constant`, `isotherm`).

Each component of each adsorbent has a **heat of adsorption mode**, `adsorbent[<id>].heat_of_adsorption_mode[<component>]`:

- **`constant`** (the default, and the mode of all decks from earlier versions): the stored value `heat_of_adsorption[<component>]`, read with the [convention](#heat-of-adsorption-convention) above.
- **`isotherm`**: the isosteric heat that the isotherm of the component gives. The engine calculates it in each cell at each residual evaluation:

$$
q_{st,k,i} = R\thinspace T^2 \left(\frac{\partial \ln p_i}{\partial T}\right)_{q} = -R\thinspace T^2\thinspace \frac{(\partial q_i^\circ/\partial T)_{p_i}}{(\partial q_i^\circ/\partial \ln p_i)_T}
$$

| Symbol | Description | Unit |
|---|---|---|
| $q_i^\circ(p_i, T)$ | The isotherm of the component on solid $k$, used as a pure-component isotherm | mol kg⁻¹ |
| $p_i$ | Partial pressure $y_i P$ of the cell, with a lower limit of $10^{-3}$ Pa; on the fugacity basis, the fugacity $\phi_i y_i P$ | Pa |
| $T$ | Temperature of the adsorbed phase (the isotherm temperature): $T$ in LTE, $T_s$ in LTNE | K |

The engine calculates the two partial derivatives by central differences of the isotherm, with relative steps of $10^{-4}$. The C++ functions are `adsim::IsostericHeat` and `adsim::IsostericHeatAtState` (`adsim/equations/isotherm_kinds.h`), which `AdsorptionSource::UpdateHeatOfAdsorption` (`core/src/objects/porous_media.cpp`) calls. The behaviour of the value:

- **Langmuir family.** For an isotherm with the affinity $b = b_0\thinspace e^{Q/RT}$ (single-site Langmuir, Henry with $k\thinspace e^{Q/RT}$), $q_{st} = Q$ at all loadings. The isotherm mode then gives the same result as the constant mode with the stored value $Q$, within the finite-difference error.
- **Heats that change with the loading.** For a dual-site Langmuir, $q_{st}$ is between the two site energies. It decreases as the strong site fills. For the [GAB kinds](isotherms.md#gab-and-bet-water-and-other-vapours), it includes the heat of condensation through $p_{sat}(T)$. Thus, in a breakthrough, the loaded part of the bed releases less heat per mole than the clean part.
- **Mixtures.** The value is that of the pure-component isotherm at the partial pressure of the component. For a competitive (extended) kind, and with the [IAST mixing rule](isotherms.md#mixture-loadings-the-mixing-rule-and-iast), this is an approximation of the isosteric heat of the mixture at constant loadings. For the extended single-site Langmuir kinds with equal saturation capacities, the two values are the same: the site energy $Q_i$.
- **Kinds coupled to water.** The kinds that read the adsorbed water loading use the actual water loading of the cell on the same adsorbent. The derivatives keep this loading constant.
- **Dilute limit.** Below a partial pressure of $10^{-3}$ Pa, the engine uses the value at $10^{-3}$ Pa (the Henry-limit heat). This occurs for an absent component, or for a small negative $y_i$ within the solver tolerance.
- **Fallback.** Where the derivative is not finite (for example, where the isotherm has no slope in $\ln p$), the cell uses the stored constant.
- **Convention.** The engine applies the [heat of adsorption convention](#heat-of-adsorption-convention) to this value too: `AdsorptionHeat` reads the heat of the cell in each mode. Thus a convention other than `isosteric` adds its terms ($RT$, $(C_{p,i} - C_{pa,i})\,T$, ...) to the isosteric heat of the isotherm. At run start the engine gives a warning when a component uses the isotherm and the convention is not `isosteric`. Use the `isosteric` convention with the isotherm mode.
- **No temperature dependence.** An isotherm that does not change with temperature gives $q_{st} = 0$. Examples are Henry with $Q = 0$, or a Freundlich fit at one temperature. Adsorption then releases no heat. The engine gives a warning at run start. Use the constant mode for such a component.
- **Fugacity basis.** A component whose isotherm reads its fugacity ([isotherm pressure basis](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis) `fugacity`) takes the derivatives in $\ln f_i$ with $\phi_i$ constant. The value is $q_{st,f} = R T^2 (\partial \ln f_i/\partial T)_q$, the heat on the basis of the isotherm. The energy balance then releases $q_{st,f} + \bar h_i^R$ ([Real gas](#real-gas-cubic-equation-of-state)).
- **Isothermal runs.** There is no energy balance, and the mode has no effect.

The heat changes with the local state. Thus it also goes into the Jacobian through the temperature, the pressure and the mole fractions of the cell. The [verification tests](verification.md) `IsothermHeatOfAdsorption.*` check the Langmuir limit, the dual-site bounds, and an adiabatic breakthrough against the constant mode.

```python
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
ads = sim.adsorbents["13X"]
ads.heat_of_adsorption_mode["CarbonDioxide"] = "isotherm"   # q_st from the isotherm in each cell
print(ads.heat_of_adsorption_mode["CarbonDioxide"], ads.heat_of_adsorption["CarbonDioxide"])
```

## Adsorbed-phase heat capacity

The setting `fluid.adsorbed_heat_capacity_mode` selects the heat capacity $C_{pa,i}$ of the adsorbed molecules (`Fluid::AdsorbedPhaseHeatCapacity` in `adsim/objects/fluid.h`):

| Mode | $C_{pa,i}$ |
|---|---|
| `constant` (default) | The molar heat capacity of each component, `fluid.adsorbed_heat_capacity[<component>]` [J mol⁻¹ K⁻¹]. It does not change with temperature. |
| `gas_phase` | The pure-gas molar heat capacity of the component, $C_{p,i}\thinspace M_i$, at the temperature of the adsorbed phase ([Equation of State](equation-of-state.md#gas-heat-capacity)). The $C_{pa,i} T$ term of the `internal_energy` convention also uses this local value. |

## Energy source (heating / cooling)

A step can apply a heat duty to a layer. This is the basis of **temperature swing (TSA)** operation. Each step has a list of energy sources, one for each layer that it heats or cools:

| Parameter | Path | Unit | Bounds |
|---|---|---|---|
| Source on or off | `step[ID].energy[LAYER_ID].enabled` | – | – |
| Power (positive heats, negative cools) | `step[ID].energy[LAYER_ID].power` | W | $-10^4$ to $10^4$ |

In Python, use `step.add_energy_source(layer, power=500)`.

- The engine spreads the duty uniformly over the layer: $Q_e = \text{power}/V_{\text{layer}}$ (`DomainVectors::PopulateEnergySources`). It adds $Q_e$ to the energy balance for the duration of the step.
- Under LTNE, $Q_e$ goes into the gas equation only ([above](#local-thermal-non-equilibrium-ltne)).
- A TSA feed can also heat or cool the bed through its inlet. The inlet temperature of a stream or a pressure boundary can follow a ramp during a step ([Boundary Conditions](boundary-conditions.md#inlet-temperature-profile)).
- A step can also heat or cool the column with a heating medium: a jacket on the wall, or an internal heat exchanger ([Wall Energy Balance](wall-energy-balance.md#heating-medium-jacket)).

## Heat of reaction

A [reaction](reactions.md) on a solid releases its heat into the energy balance as the volumetric source

$$
Q_r = -\sum_r \Delta H_r(T_{cat})\thinspace \rho_{b,k}\thinspace \eta_r\thinspace r_r
$$

The sum goes over the reactions in the cell. Each reaction uses the bulk density $\rho_{b,k}$ of the solid $k$ that carries it.

| Symbol | Description | Unit |
|---|---|---|
| $\Delta H_r$ | Heat of reaction per mole of extent, **negative for an exothermic reaction** | J mol⁻¹ |
| $r_r$ | Intrinsic rate per kg of the solid that carries the reaction | mol kg⁻¹ s⁻¹ |
| $\eta_r$ | Effectiveness factor (a constant, or from the Thiele modulus; [Reactions](reactions.md)) | – |
| $T_{cat}$ | Catalyst temperature: $T$ under LTE, $T_s$ under LTNE | K |

With an external film correlation, $\eta_r\thinspace r_r$ is the film-limited rate ([Reactions](reactions.md)).

The sign convention is the opposite of that of the heat of adsorption. An exothermic reaction has $\Delta H_r < 0$ and gives $Q_r > 0$. An exothermic adsorption has a positive stored heat of adsorption.

The **heat mode** of the reaction sets how $\Delta H_r$ changes with temperature (`Reaction::HeatOfReaction` in `adsim/objects/reaction.h`):

- **Kirchhoff** (the default): $\Delta H_r(T) = \Delta H_{ref} + \int_{T_{ref}}^{T} \Delta C_p\thinspace dT$, with $\Delta C_p = \sum_j \nu_j C_{p,j} + \sum_C \nu_C C_{pa,C}$. The gas species use the molar gas heat capacities of the energy balance. The adsorbed species use the adsorbed-phase heat capacity $C_{pa}$. For constant heat capacities, the integral is $\Delta C_p\thinspace(T - T_{ref})$. $T_{ref}$ is the reference temperature of the reaction, 298.15 K by default.
- **Constant**: $\Delta H_r = \Delta H_{ref}$.

Under LTE, $Q_r$ goes into the single energy equation. Under LTNE, the catalyst releases $Q_r$ in the solid equation. $Q_r$ is 0 in a void region and in an isothermal run.

## Condensation on the solid (liquid hold-up)

!!! note "New in 0.19"
    The heat of the liquid hold-up on the solid. Not validated against measured in-bed condensation.

A component can condense on the solid ([Condensation on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up)). The hold-up $L$ [mol per m³ of bed] then adds its heat capacity to the bed and releases its latent heat there. The liquid has the enthalpy of the [wall film](wall-energy-balance.md#liquid-film-on-the-inner-wall), $h_v(T_s) - \Delta h_v(T_s)$, at the solid temperature $T_s$. Steam regeneration uses this term: refer to [Steam regeneration](steam-regeneration-validation.md).

**LTE** (one temperature, $T = T_s$). The bed heat capacity $C_{bed}$ and the source $S_e$ of the [LTE balance](#local-thermal-equilibrium-lte) become

$$
C_{bed} \to C_{bed} + L\,C_{p,L}(T), \qquad S_e \to S_e + \Delta h_v(T)\,\frac{\partial L}{\partial t}
$$

**LTNE.** The hold-up is on the solid. The [solid balance](#local-thermal-non-equilibrium-ltne) gets

$$
C_{solid} \to C_{solid} + L\,C_{p,L}(T_s), \qquad S_e \to S_e + \left[\Delta h_v(T_s) + \int_{T_s}^{T_g} C_{p,v}\,dT\right]\frac{\partial L}{\partial t}
$$

- The integral is the sensible heat of the vapour between the gas temperature, at which it leaves the gas, and the solid temperature, at which it condenses.
- The gas balance gets no term. It is in temperature form, and a sink at the gas temperature does not change it. The wall film uses the same approach ([Liquid film on the inner wall](wall-energy-balance.md#liquid-film-on-the-inner-wall)).
- $\Delta h_v(T) = R T^2\,\mathrm{d}\ln p_{sat}/\mathrm{d}T$ is the latent heat on the vapour-pressure curve that sets the saturation (Clausius–Clapeyron, `LatentHeatOfVaporisation` in `adsim/objects/liquid_properties.h`). Thus the condensation equilibrium and its heat agree. $\Delta h_v$ is 0 at and above the critical temperature.
- $C_{p,L}$ is the heat capacity of the saturated liquid (`LiquidHeatCapacity`, [liquid properties](equation-of-state.md#liquid-properties-and-latent-heat)).
- Evaporation is the same term with $\partial L/\partial t < 0$. It makes the bed colder.
- The energy of the gas, the solid and the hold-up is conserved. The verification test `test_liquid_holdup.cpp` checks this to $2\times10^{-3}$ of the latent heat. It also checks that a rigid closed cell becomes hotter by $(C_{bed} + L C_{p,L})\,\mathrm{d}T = (\Delta h_v - R T)\,\mathrm{d}n$ to first order.

| Symbol | Description | Unit |
|--------|-------------|------|
| $L$ | Liquid hold-up on the solid, per m³ of bed | mol m⁻³ |
| $C_{p,L}$ | Heat capacity of the saturated liquid at $T_s$ | J mol⁻¹ K⁻¹ |
| $\Delta h_v$ | Latent heat of vaporisation at $T_s$ | J mol⁻¹ |
| $C_{p,v}$ | Molar heat capacity of the vapour: the gas heat capacity of the energy balance (ideal-gas $C_{p0}(T)$, or the constant value) | J mol⁻¹ K⁻¹ |

In an [isothermal run](#isothermal-mode), the hold-up continues to take and give back moles at the isothermal temperature. It has no energy terms.

## Cycle energy balance

!!! note "New in 0.19"
    The cycle energy balance: the KPI fields `energy_balance_error`, `trapezoid_energy_balance_error`, `energy_in`, `energy_out`, `heat_exchanged`, `energy_conversion` and `energy_stored_change`, and the run-health check `ENERGY_BALANCE`.

After each cycle, the engine closes the energy balance of the column. It does this next to the [cycle mole balance](performance-metrics.md#how-the-kpis-are-integrated-and-the-mole-balance). The control volume is the bed and the wall. The closure is

$$
e = \frac{H_{in} - H_{out} + Q + C - \Delta E}{S}
$$

| Term | Description |
|---|---|
| $H_{in}$, $H_{out}$ | Enthalpy that the endpoints carry into and out of the bed over the cycle, $\int \sum_c \dot n_c\,[h_c(T) - h_c(T_{ref})]\,dt$. It uses the stream-side temperature of each endpoint: the inlet temperature after a compressor, or the bed-end temperature at an outlet. With a cubic equation of state, it adds $\bar h_c^R$ at the $T$, $P$ and composition of the endpoint. It uses the component flows of the mole balance and the gas heat capacity of the energy balance ([Equation of State](equation-of-state.md#gas-heat-capacity)). |
| $Q$ | Heat into the column: the step [energy sources](#energy-source-heating-cooling), the [jacket](wall-energy-balance.md#heating-medium-jacket) and the [internal exchanger](wall-energy-balance.md#internal-heat-exchanger) of the heating medium, the surroundings through the outer face of the wall, and conduction through the two end faces of the wall (zero for the zero-flux end condition). The outer area of the wall of a cell is $4 d_o V/d_i^2$, that of the [wall energy balance](wall-energy-balance.md): $\pi d_o \Delta z$ for a cylinder. The logged duty of the jacket uses the same area. |
| $C$ | Conversions in the column: the heat of adsorption released, $\sum_k \rho_{b,k} \sum_i \Delta H^{\mathrm{eff}}_{k,i}\,\partial q_{k,i}/\partial t$, and the heat of condensation released on the solid and on the wall. These are the source terms of the model, so the [convention](#heat-of-adsorption-convention) and the [heat mode](#heat-of-adsorption-from-the-isotherm) agree. $C$ also has the sensible enthalpy that the moles carry when they leave the gas at its temperature (with $\bar h_i^R$ for a real gas) and go into the adsorbed phase or the liquid at their temperature. |
| $\Delta E$ | Change over the cycle of the stored energy: the gas, $\epsilon_t (\sum_c c_c [h_c(T) - h_c(T_{ref})] - P)$ (with a cubic equation of state, $\epsilon_t (C\tilde h - P)$, $\tilde h = \sum_c y_c[h_c(T) - h_c(T_{ref})] + h^R$ and the real $C$); the solid, $\rho_b C_{p,s}(T_s - T_{ref})$; the adsorbed phase, $\sum_k \rho_{b,k} \sum_i q_{k,i} \int_{T_{ref}}^{T_s} C_{pa,i}\,dT$; the wall, $\rho_w C_{p,w}(T_w - T_{ref})$; and the liquid hold-up and the wall film, $L \int_{T_{ref}}^{T} C_{p,L}\,dT$. |
| $S$ | The scale: the gross endpoint enthalpy $\int \sum_c \lvert \dot n_c \rvert\,\lvert h_c - h_{c,ref}\rvert\,dt$, plus the gross heat (the magnitudes, cell by cell, of all heat and conversion terms), plus $\lvert \Delta E \rvert$. |

- $T_{ref}$ is 298.15 K (`kEnergyReferenceTemperature`, `adsim/solver/kpi_quadrature.h`). All fixed values give the same closure when the moles close, because each term that depends on $T_{ref}$ is a multiple of a change of moles. The gross enthalpy in the scale depends on $T_{ref}$.
- The error is NaN when the scale is round-off (less than $10^{-12}$ of the stored energy).
- The integrals are KPI quadratures, which the solver integrates with the solution ([Performance Metrics](performance-metrics.md#how-the-kpis-are-integrated-and-the-mole-balance)). `trapezoid_energy_balance_error` uses the trapezoidal rule over the logged endpoint samples for the endpoint enthalpy. The heat and conversion terms are quadratures in the two errors.

**What it measures.** The energy balances above are in temperature form. The convection is $u \rho_g C_{p,g}\,\partial T/\partial z$, discretised as $\rho_g C_{p,g} \bar u\,(T_{e} - T_{w})$ with the $\rho_g C_{p,g}$ of the cell. It is not a difference of conservative enthalpy fluxes. For the continuous equations, the closure is exact. For the discretised equations, it is not. Thus the closure measures how far the discretised balances are from energy conservation:

- A closed bed closes to the accuracy of the integrator: less than $10^{-8}$ in the verification tests, with adsorption, LTNE, a wall, a jacket, the surroundings and condensation on the solid or the wall.
- A temperature front that moves through the bed opens the closure in proportion to the cell width. Nitrogen fed 50 K above the bed temperature gives $-3.0 \times 10^{-2}$ on 10 cells, $-9.9 \times 10^{-3}$ on 40 cells and $-2.8 \times 10^{-3}$ on 160 cells.
- A heat source that the closure does not see keeps it open on all grids. The [run-health check](run-health.md#energy_balance) `ENERGY_BALANCE` looks for this.

**Not covered.**

- An [isothermal run](#isothermal-mode) has no energy balance. The error is NaN.
- A deck with [reactions](reactions.md) gives NaN. The heat of reaction needs the formation enthalpies of the components, and the closure does not have them.
- The dispersive fluxes of the species carry no enthalpy in the energy balances. The closure includes this approximation in its error.

**Where to read the result.**

- Python: the fields are on each KPI record of the cycle (the same value for each tracked component) in `sim.kpis()` and `kpi_table()`. The CLI `--json` output has them too.
- `sim.run_health().cycles` has the error (`energy_balance_error`) for all decks, with or without tracked components.
- C++: `ComputeCycleEnergyBalance` (`adsim/solver/kpi_history.h`) gives the terms in more detail (energy sources, medium, surroundings, wall ends, adsorption, condensation). `BoundaryLog::GetStepBalance` gives the terms of each step (`StepBalance`, `adsim/solver/kpi_quadrature.h`).

```python
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
sim.run(cycles=2)
k = sim.kpis()[0]
print(k.energy_balance_error, k.energy_in, k.energy_out, k.heat_exchanged, k.energy_conversion, k.energy_stored_change)
print([c.energy_balance_error for c in sim.run_health().cycles])
```

## Isothermal mode

Many validation cases and short-cut studies use an isothermal column. Set `energy_balance.energy_balance_mode` = `isothermal`. The engine then removes the gas, solid and wall temperatures from the unknowns. It holds them at

$$
T = T_s = T_w = T_{\text{iso}}, \qquad \frac{\partial T}{\partial t} = 0
$$

for the full run.

| Parameter | Path | Default |
|---|---|---|
| Use the initial-condition temperature as $T_{\text{iso}}$ | `energy_balance.isothermal_use_initial_temperature` | `true` |
| $T_{\text{iso}}$ when the item above is `false` | `energy_balance.isothermal_temperature` [K] | 298.15 |

No energy equation is solved. Thus:

- These items have no effect: the heat of adsorption, the heat of reaction, the bed–wall and wall–ambient heat transfer, the wall temperature boundary condition, the heating medium and the internal heat exchanger of a step, and the step energy sources. The logged energy sources and medium duties are zero.
- The engine ignores the inlet stream temperatures and the inlet temperature ramps. All gas that goes into or out of the column is at $T_{\text{iso}}$. All stream-side temperatures that valves and pumps use are at $T_{\text{iso}}$. Compressors do not heat the gas that they deliver.
- The engine continues to calculate the **power** of compressors and vacuum pumps, with $T_{\text{iso}}$ as the suction temperature.
- All logged temperatures (gas, solid and wall) are equal to $T_{\text{iso}}$.

The engine calculates the gas properties (density, viscosity, diffusivities), the isotherms and the reaction rates at $T_{\text{iso}}$. An isothermal run has three fewer unknowns in each cell, so the system is smaller and its banded Jacobian is narrower. Thus an isothermal run is faster than the equivalent non-isothermal run with the heat-transfer coefficients and the heats of adsorption set to zero. The two runs give the same answer.

A deck saved before the isothermal mode existed has no such setting. It loads as `non_isothermal` and continues to solve the energy balance.
