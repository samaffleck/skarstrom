## Equation of State and Gas Properties

This page gives the equation of state (EOS) of the fluid in the bed and each gas and liquid property that the model uses. It covers the ideal-gas law, the cubic equations of state (Peng–Robinson, Soave–Redlich–Kwong), the weakly compressible liquid, the heat capacity, the viscosity, the thermal conductivity and the molecular diffusivities. Read [Governing Equations](equations.md) first. The balances that use these properties are in [Mass Balance](mass-balance.md), [Momentum Balance](momentum-balance.md) and [Energy Balance](energy-balance.md).

The source files are:

- `core/include/adsim/equations/equation_of_state.h`: the EOS objects (`IdealGasEOS`, `WeaklyCompressibleLiquidEOS`, `CubicEOS`, `RealGasEOS`, `FluidEquationOfState`).
- `core/include/adsim/objects/fluid.h` and `core/src/objects/fluid.cpp`: the fluid parameters, the pure-component properties and the deck checks.
- `core/src/equations/adsorbent_equations.cpp`: the per-cell property updates (`UpdateHeatCapacity`, `UpdateViscosity`, `UpdateFluidDensity`, `UpdateRealGasFields`).

The fluid of a deck is a gas by default (`fluid.phase = gas`). A gas is an **ideal-gas mixture** by default, or a real gas with a cubic EOS (`fluid.equation_of_state`, [below](#real-gas-cubic-equation-of-state)). A deck can also set a liquid fluid ([Liquid fluid](#liquid-fluid)).

### Symbols

| Symbol  | Description                      | Unit        |
|---------|----------------------------------|-------------|
| $C$     | Total molar concentration of the fluid | mol m⁻³ |
| $c_i$   | Molar concentration of component $i$ | mol m⁻³ |
| $y_i$, $\hat y_i$ | Mole fraction of component $i$; normalised, $y_i/\sum_j y_j$ | – |
| $x_i$   | Mole fraction of component $i$ in a liquid (the $y_i$ of the deck) | – |
| $P$     | Pressure                         | Pa          |
| $T$     | Gas temperature                  | K           |
| $v$     | Molar volume, $1/C$              | m³ mol⁻¹    |
| $R$     | Gas constant, 8.314462618        | J mol⁻¹ K⁻¹ |
| $Z$     | Compressibility factor, $P/(C R T)$ | –        |
| $T\beta$ | Pressure-work coefficient, $T(\partial \ln v/\partial T)_{P,y}$ | – |
| $h^R$, $c_p^R$ | Residual molar enthalpy and residual isobaric heat capacity | J mol⁻¹, J mol⁻¹ K⁻¹ |
| $\phi_i$ | Fugacity coefficient of component $i$ | – |
| $\bar h_i^R$, $\bar v_i$, $\bar Z_i$ | Partial molar residual enthalpy, partial molar volume, $P\bar v_i/(R T)$ | J mol⁻¹, m³ mol⁻¹, – |
| $k_{ij}$ | Binary interaction parameter of the cubic | – |
| $M_i$, $M$ | Molar mass of component $i$, of the mixture | kg mol⁻¹ (g mol⁻¹ in the Chapman–Enskog relation) |
| $\rho$  | Fluid density, $\sum_i c_i M_i$  | kg m⁻³      |
| $C_{p,i}$, $C_{p,g}$ | Specific heat capacity of component $i$, of the gas mixture | J kg⁻¹ K⁻¹ |
| $\tilde c_{p0}$, $\tilde c_p$ | Molar ideal-gas and real heat capacity of the gas | J mol⁻¹ K⁻¹ |
| $\mu$, $\mu_i$ | Viscosity of the mixture, of component $i$ | Pa s |
| $k_g$, $k_i$ | Thermal conductivity of the mixture, of component $i$ | W m⁻¹ K⁻¹ |
| $\varepsilon$ | Fluid volume fraction of a cell (in the accumulation terms) | – |

The other sections define their own symbols.

### Ideal gas law

In each cell, the total molar concentration $C$, the pressure $P$ and the gas temperature $T$ obey

$$
C = \frac{P}{R\thinspace T}
$$

- By default, $C$ is not a DAE unknown. The engine calculates it from $P$ and $T$ in each residual evaluation (`IDASettings::derived_concentration_`, a transient switch that is on by default). With the switch off, $C$ is an algebraic unknown with the residual $C - P/(R T)$ (the *Concentration* equation, `UpdateConcentration`). The two forms solve the same equations.
- The same relation gives each concentration at a cell face or a boundary. The face pressure and the face temperature are the means of the two adjacent cells.
- The component concentrations are $c_i = y_i\thinspace C$.

The ideal gas has no compressibility factor. Use it at pressures and temperatures where the gas is almost ideal. At high pressure (for example the 15 bar of the Casas (2012) decks), make sure that the ideal-gas error is acceptable for your gas, or select a cubic EOS.

### The EOS object and what a second EOS must give

The balances and the concentration isotherms do not write the ideal-gas law themselves. They get each concentration and each derivative of $\ln C$ from an EOS object in `core/include/adsim/equations/equation_of_state.h`:

| Object | Fluid |
|---|---|
| `IdealGasEOS` | ideal gas (static functions) |
| `WeaklyCompressibleLiquidEOS` | liquid (members: the constants of the deck) |
| `RealGasEOS` | gas with a cubic EOS (reads the per-cell fields of `RealGasFields`) |

Each object is a plain struct of inline functions. The residual functions are templates on the EOS. `WithEquationOfState` selects the object one time for each call of a residual function. Thus the per-cell loops have no virtual call and no branch. (`EquationOfState` is an alias of `IdealGasEOS`. Some isotherm code uses it for the partial-pressure concentration $p_i/(R T)$.)

The solver writes the overall balance as "balance divided by $C$". With $C = C(T, P)$, the accumulation $\partial (\varepsilon C)/\partial t$ divided by $C$ is

$$
\varepsilon\left(\frac{\partial \ln C}{\partial P}\frac{\partial P}{\partial t} + \frac{\partial \ln C}{\partial T}\frac{\partial T}{\partial t}\right)
$$

A face flux $C_f u_f$ becomes $u_f\thinspace C_f / C_c$, with $C_c$ the concentration of the cell. The component balance has the same form with $y_i$. Thus an EOS must give these quantities for each cell:

| Quantity | Ideal gas | Weakly compressible liquid |
|---|---|---|
| Total concentration $C(T, P)$ | $P/(R T)$ | $1/v(T, P)$, $v = v_0[1 + \alpha_P (T - T_0) - \beta_T (P - P_0)]$ |
| $\partial \ln C / \partial P$ | $1/P$ | $\beta_T v_0 / v$ |
| $-\partial \ln C / \partial T$ | $1/T$ | $\alpha_P v_0 / v$ |
| Pressure-work coefficient $T (\partial \ln v / \partial T)_P$ (energy balance, $\varepsilon\thinspace\partial P/\partial t$ term) | $1$ | $\alpha_P T v_0 / v$ |
| Concentration of component $i$ | $P y_i/(R T)$ | $x_i C$ |
| Face-to-cell ratio $C_f / C_c$ (convective and dispersive fluxes) | $(T_c/P_c)(P_f/T_f)$; $R$ cancels | $v_c / v_f$ |
| Source scaling $1/C_c$ | $R T / P$ | $v$ |

Each function takes the factor that multiplies its quantity, and it returns the whole product. The order of the floating-point operations is the order of the expressions that the object replaced. Thus the object changes no result of the ideal-gas engine, to the last bit. `test_eos_gas_bitwise.cpp` compares the functions with the old expressions, and their derivatives with central differences of $C(T, P)$. The callers keep the floors of $P$ and $T$ in the denominators.

**Where a liquid deck uses its EOS.** On a liquid deck, these parts take the EOS of the deck:

- the boundary conditions (`boundary_conditions.cpp`, `flow_boundary_value.cpp`);
- the initial state (`equation.cpp`);
- the reaction rates in concentration form (`reaction.cpp`, `reaction_kinds.cpp`);
- the concentration-basis terms of the mass-transfer models (`mass_transfer_model.cpp`);
- the column inventory and the stored energy of the KPIs (`kpi_quadrature.cpp`);
- the boundary flows that the KPIs calculate from the logged state (`kpis.h`).

The compressor, the vacuum pump and the linear valve law (`compressor.cpp`, `valve.cpp`) stay on the gas law, and a liquid deck does not accept them. A liquid deck uses the liquid valve law and the liquid pump (refer to [Liquid fluid](#liquid-fluid)). The saturation concentration $p_\text{sat}/(R T)$ of the condensation terms is a vapour property, so it stays on the gas law.

**A real gas (a cubic).** The $C$ of a cubic depends on the composition as well as on $T$ and $P$. Thus the derivatives of $\ln C$ in the table would need $\partial \ln C/\partial y_j$ of each component. The engine does not expand the accumulation for a cubic. Instead:

1. $C$ is a differential unknown, and $P$ becomes algebraic.
2. The balance stays in its conservative form, divided by $C$.
3. The pressure-explicit residual $(P^{EOS}(T, 1/C, \hat y) - P)/(R T)$ closes $C$ (`UpdateConcentration`; refer to [Mass balance](mass-balance.md#real-gas-cubic-equation-of-state)).

The rows of the table become:

| Quantity | Real gas (cubic) |
|---|---|
| Total concentration $C$ | in a cell: the unknown $C$ (with the EOS residual); at a face: the vapour root $C^{EOS}(P_f, T_f, \hat{\bar y}_f)$, with the means of the two cells |
| Accumulation of the overall balance over $C$ | $\varepsilon_t\thinspace\dot C/C$ |
| Pressure-work coefficient | $T\beta$ of the cubic at $(T, 1/C, \hat y)$ |
| Concentration of component $i$ | $y_i C$ |
| Face-to-cell ratio | $C_f / C_c$ |
| Source scaling $1/C_c$ | $1/C$ |

`RealGasEOS` is the third instantiation of the residual templates. Peng–Robinson and Soave–Redlich–Kwong share it. The real-gas terms are in their own branches (`if constexpr (EOS::kRealGas)`). Thus the ideal-gas instantiation does the same arithmetic as before, to the last bit. The solver calculates the quantities that need the composition ($C_f$, $T\beta$, $c_p^R$, $h^R$, $\bar Z_i$, $\bar h_i^R$, and the derivatives of $P^{EOS}$) one time for each residual evaluation (`UpdateRealGasFields`, `RealGasFields`). A cell with $C \le 0$ (a Newton iterate, or a ghost cell near vacuum) uses the ideal-gas limit of the cubic, $P = R T C$.

### Real gas: cubic equation of state

!!! note "New in 0.21"
    `fluid.equation_of_state` and `fluid.binary_interaction[A][B]` are new in 0.21.

A gas deck selects its equation of state with `fluid.equation_of_state`:

| Value | Registry value | Equation of state |
|---|---|---|
| `ideal_gas` (default) | 0 | $C = P/(R T)$ |
| `peng_robinson` | 1 | Peng–Robinson (1976) |
| `soave_redlich_kwong` | 2 | Soave–Redlich–Kwong (Soave, 1972) |

- `fluid.equation_of_state` is not tunable: sensitivity studies and optimisers do not change it.
- `fluid.binary_interaction[A][B]` sets $k_{ij}$ of a pair. It is symmetric, and the default is 0. The registry lists the pair in the component order of the deck; `[B][A]` is an alias that finds the same parameter. The registry bounds (for studies) are −0.2 to 0.2.
- In Python: `sim.fluid.equation_of_state = "peng_robinson"` and `sim.fluid.binary_interaction["CarbonDioxide", "Nitrogen"] = 0.02`.

```python
import skarstrom
sim = skarstrom.examples.Ward2022_Q100ccm.load()
sim.fluid.equation_of_state = "peng_robinson"
print(sim.get("fluid.equation_of_state"), sim.fluid.binary_interaction.keys())
```

Each component must have its critical temperature, critical pressure and acentric factor ([Where the component constants come from](#where-the-component-constants-come-from)). Each component of the table has them. The deck checks (`Fluid::EquationOfStateChecks`) stop a deck with a message if it has:

- a cubic on a liquid deck;
- more than 20 components (`kCubicMaxComponents`);
- a component without the three constants (a user component);
- a $k_{ij}$ with $|k_{ij}| \ge 1$.

An ideal-gas deck saves no equation-of-state block. Thus its file and its results do not change.

**What the cubic changes.** With a cubic, the engine is exact for the real gas in these places (the linked pages give the equations):

- The overall and component balances, in their conservative form with the concentration $C$ as an unknown and the face rule for $C_f$ ([Mass balance](mass-balance.md)).
- The energy balances of the gas (LTE and LTNE): $T\beta$ in the pressure work, the flow work $u(1 - T\beta)\partial P/\partial z$ and the real heat capacity $C\tilde c_p$ ([Energy balance](energy-balance.md)).
- The heat of adsorption. On the partial-pressure basis, the bed releases $\bar Z_i q_{st}$. On the fugacity basis, it releases $q_{st} + \bar h_i^R$ (`RealGasEnergyTerms::HeatReleased`).
- The heat of reaction, with $\sum_i \nu_i \bar h_i^R$ of the gas-phase species.
- The boundaries: a velocity or a volumetric flow is at actual conditions, and the power of a compressor or a vacuum pump uses the suction compressibility $Z_1$ ([Boundary conditions](boundary-conditions.md)).
- The initial state, the concentration $c_i = y_i C$ of the macropore models, the column inventory, the stored gas energy and the endpoint enthalpy of the closures ([Performance metrics](performance-metrics.md)).

**What the cubic does not change.** These parts stay as they are. With a real gas they are approximations:

- **The isotherms** read the partial pressure $p_i = y_i P$ (and the concentration isotherms read $p_i/(R T)$) by default. Thus a library fit keeps its meaning. An isotherm that was fitted to fugacities can read $f_i = \phi_i y_i P$ instead: set `adsorbent[ID].isotherm_pressure_basis[C] = fugacity` (*New in 0.21*; refer to [the isotherm pressure basis](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis)). On the ideal gas and on a liquid, $\phi_i = 1$, so the two bases are the same.
- **Condensation** (the wall film and the liquid hold-up) and the **reaction activities** stay on the partial-pressure basis.
- **The transport correlations** (viscosity, thermal conductivity, the Chapman–Enskog diffusivity) are low-density correlations. The engine does not apply dense-gas corrections at high pressure.
- **The logged `heat_capacity` series** stays the ideal-gas part (refer to [Gas heat capacity](#gas-heat-capacity)).

The [run-health](run-health.md) check SUPERSATURATION also reports a gas that leaves the vapour branch of the cubic (a metastable vapour, or no vapour root).

**The equations.** `CubicEOS` in `core/include/adsim/equations/equation_of_state.h` is the general two-parameter cubic. Peng–Robinson (Peng & Robinson, 1976) and Soave–Redlich–Kwong (Soave, 1972) use one code path:

$$
P = \frac{R T}{v - b} - \frac{a(T)}{(v + \delta_1 b)(v + \delta_2 b)}
$$

| | $\delta_1$, $\delta_2$ | $\Omega_a$ | $\Omega_b$ | $\kappa(\omega)$ |
|---|---|---|---|---|
| PR | $1 \pm \sqrt 2$ | 0.4572355289 | 0.0777960739 | $0.37464 + 1.54226\,\omega - 0.26992\,\omega^2$ |
| SRK | 1, 0 | $1/(9(2^{1/3} - 1))$ = 0.4274802335 | $(2^{1/3} - 1)/3$ = 0.0866403500 | $0.480 + 1.574\,\omega - 0.176\,\omega^2$ |

The $\Omega$ values are the exact roots of the critical conditions. The papers print them rounded. The pure-component parameters are

$$
a_i = \Omega_a \frac{R^2 T_{c,i}^2}{P_{c,i}}\left[1 + \kappa_i\left(1 - \sqrt{T/T_{c,i}}\right)\right]^2,
\qquad
b_i = \Omega_b \frac{R T_{c,i}}{P_{c,i}}
$$

The mixture uses the van der Waals one-fluid rules with the binary parameters $k_{ij}$ (default 0):

$$
a = \sum_{ij} y_i y_j (1 - k_{ij})\sqrt{a_i a_j},
\qquad
b = \sum_i y_i b_i
$$

The mixing rules use the normalised mole fractions $\hat y_i$, because the solver does not impose $\sum_i y_i = 1$.

The struct gives:

- explicit in $(T, v = 1/C, y)$: the pressure, $(\partial P/\partial T)_v$, $(\partial P/\partial v)_T$, $T\beta$, the residual enthalpy $h^R$ and the residual heat capacities $c_v^R$ and $c_p^R$;
- from $(T, P, y)$: the compressibility factor $Z$, the concentration $C = P/(Z R T)$, the fugacity coefficients $\ln\phi_i$, the partial molar residual enthalpies $\bar h_i^R$ and the partial molar volumes $\bar v_i$ (and $\bar Z_i = P\bar v_i/(R T)$).

The formulas are those of Michelsen & Mollerup (*Thermodynamic Models: Fundamentals and Computational Aspects*, ch. 3) and Poling, Prausnitz & O'Connell (*The Properties of Gases and Liquids*).

- **Root.** $Z$ is the largest real root of the cubic with $Z > B$ (the vapour branch). The engine never selects the root by minimum Gibbs energy, because that jumps to the liquid root at saturation. `MetastableVapourCheck` reports when the cubic has three real roots and the liquid root has the lower Gibbs energy. `MechanicallyStable` examines $(\partial P/\partial v)_T < 0$. Where the cubic has no vapour root, $Z$ is NaN.
- **Ideal-gas limit.** With $\Omega_a = \Omega_b = 0$ the struct gives the ideal gas exactly: $Z = 1$, $T\beta = 1$, $h^R = c_p^R = \bar h_i^R = 0$, $\ln\phi_i = 0$ and $\bar Z_i = 1$.
- **Verification** (`core/test/unit/test_cubic_eos.cpp`). The test compares the closed forms with exact derivatives of the residual Helmholtz energy $A^R(T, V, n)$, and it examines the Euler sums and Gibbs–Duhem. It also compares $Z$, $T\beta$, $h^R$, $c_p^R$, $\ln\phi_i$ and the Joule–Thomson coefficient with the PR and SRK backends of CoolProp 8.1.0 at six states (pure Kr and CO₂, Kr/Xe, CO₂/N₂ and H₂/CH₄/CO₂ at 9–30 bar).

### Performance of the real-gas model

A cubic EOS increases the run time. Each residual evaluation calculates $Z$, $T\beta$, $\bar Z_i$ and $\bar h_i^R$ of each cell, and the concentration is a differential unknown of each cell (the ideal gas calculates it from $P$ and $T$). A component on the fugacity basis adds one $\phi_i$ evaluation for each cell state. The wall times below are the median of three runs of the whole deck on one x86-64 server core (Release build, 4 cores shared, one run at a time). They show the order of magnitude. They are not a guarantee.

| Deck | Ideal gas | Peng–Robinson, partial-pressure basis | Peng–Robinson, fugacity basis |
|---|---|---|---|
| `Perez2019_A` (250 cycles) | 56 s | 100 s (1.8×) | 117 s (2.1×) |
| `Casas2012_Fig4_50_50_15bar_25C` | 3.8 s | 6.2 s (1.6×) | 6.9 s (1.8×) |

- A cubic deck takes approximately 1.6 to 1.8 times the ideal-gas time.
- The fugacity basis adds 12 to 17 % to that.
- The ideal-gas run is not slower than before the real-gas work: `Perez2019_A` took 56 s before the cubic was added, and it takes 56 s now.

Use the ideal gas when $Z$ is within a few per cent of 1 ([Matching Another Model](model-conventions.md#ideal-gas-or-real-gas)).

### Liquid fluid

!!! note "New in 0.19"
    `fluid.phase` and the `fluid.liquid_*` and `fluid.solute_molar_volume` parameters.

A deck can set the phase of the fluid in the bed to liquid (`fluid.phase = liquid`; the default is `gas`). The balances then use a **weakly compressible liquid** (`WeaklyCompressibleLiquidEOS`). Its molar volume is linear in temperature and pressure about a reference state:

$$
v(T, P) = v_0\left[1 + \alpha_P (T - T_0) - \beta_T (P - P_0)\right], \qquad C = \frac{1}{v}
$$

The EOS uses the exact derivatives of this $C(T, P)$. Thus a closed volume conserves its moles exactly:

| Quantity | Liquid |
|---|---|
| $\partial \ln C / \partial P$ | $\beta_T v_0 / v$ |
| $-\partial \ln C / \partial T$ | $\alpha_P v_0 / v$ |
| Pressure-work coefficient $T (\partial \ln v / \partial T)_P$ | $\alpha_P T v_0 / v$ |
| $C_f / C_c$ | $v_c / v_f$ |
| Source scaling $1 / C_c$ | $v$ |

At the reference state the coefficients are $\beta_T$ and $\alpha_P$. A closed bed that is heated keeps $v$ constant. Thus its pressure increases by $dP = (\alpha_P / \beta_T)\thinspace dT$: approximately 5.7 bar per kelvin for water at 25 °C. The fluid is almost incompressible. Thus a liquid fed at a constant rate has the same velocity along the bed, and the pressure drop is the value of the momentum model at that velocity.

**The solvent.** The first component of the deck is the solvent. It must have liquid data (refer to [Liquid properties and latent heat](#liquid-properties-and-latent-heat)). $v$ does not depend on the composition: each component has the molar volume of the solvent. The mole fraction $x_i$ of a component in the liquid is the $y_i$ of the deck, so $c_i = x_i C$. This is accurate for a dilute solution.

**Selecting the solvent.**

- `sim.edit.set_solvent(name)` makes another component of the deck the solvent. It moves that component to the first position.
- `sim.edit.move_component(name, index)` moves a component to any position (0-based) on a gas or a liquid deck.
- The two edits keep all the settings of each component (mole fractions, isotherms, rate models, heats of adsorption, heat capacities, solute data, user components, reactions, KPIs), because the deck stores them by component name. Only the order changes.
- The liquid constants of the fluid (below) keep their values. A value of 0 then takes the data of the new solvent.
- A user component cannot become the solvent. `set_solvent` on a gas deck causes an error.

!!! note "New in 0.19"
    `sim.edit.set_solvent` and `sim.edit.move_component` (`SetSolvent` and `MoveComponent` in `deck_edit.h`).

**The constants.** Each constant is a fluid parameter. A value of 0 (the default) takes the constant from the liquid data of the solvent at $(T_0, P_0)$:

| Parameter | Symbol | Unit | Default |
|---|---|---|---|
| `fluid.liquid_reference_temperature` | $T_0$ | K | 298.15 |
| `fluid.liquid_reference_pressure` | $P_0$ | Pa | 10⁵ |
| `fluid.liquid_molar_volume` | $v_0$ | m³ mol⁻¹ | 0: the solvent's molar volume at $(T_0, P_0)$ |
| `fluid.liquid_expansivity` | $\alpha_P$ | K⁻¹ | 0: the solvent's expansivity at $T_0$ |
| `fluid.liquid_compressibility` | $\beta_T$ | Pa⁻¹ | 0: the solvent's compressibility at $T_0$ |
| `fluid.liquid_association_factor` | $\phi$ | - | 0: 2.6 water, 1.9 methanol, 1.5 ethanol, 1 otherwise |
| `fluid.solute_molar_volume[<component>]` | $V_{A}$ | m³ mol⁻¹ | 0: the saturated-liquid volume at the normal boiling point, or 3 × 10⁻⁵ without liquid data |

If the pressure response is important, set $\alpha_P$ and $\beta_T$ yourself. The fits of the liquid data have the errors that [Liquid properties and latent heat](#liquid-properties-and-latent-heat) gives.

**Properties.** On a liquid deck, each cell uses the liquid properties of the solvent at the cell temperature:

- **Heat capacity:** the $C_{p,L}(T)$ of the solvent, as the molar heat capacity of each component, mixed as in [Mixture properties](#mixture-properties). The `constant` gas heat capacity mode continues to apply the constants of the user.
- **Viscosity and conductivity:** the $\mu_L(T)$ and $k_L(T)$ of the solvent. The `constant` viscosity and conductivity modes continue to apply the values of the user.
- **Diffusivity:** the Wilke–Chang diffusivity of each component in the solvent, $D_i = 7.4\times10^{-8} (\phi M_B)^{1/2} T / (\mu_B V_{A,i}^{0.6})$ (in cm² s⁻¹ with $M_B$ in g mol⁻¹, $\mu_B$ in cP and $V_A$ in cm³ mol⁻¹), in place of the Chapman–Enskog mixture rule.
- **Density:** $\rho = \sum_i c_i M_i$ with the liquid $C$.

The heat-transfer correlations (bed to wall, axial heat dispersion, particle heat transfer) keep their gas forms. If a liquid deck uses one of them, the solver log gives a warning. Give these terms constant coefficients.

**Reactions and mass transfer.**

- Reaction rates on the concentration basis use $c_i = x_i C$. The $c$ of an expression rate is the same.
- A Thiele effectiveness uses the liquid $C$ and does not use the Knudsen term (a pore that is full of liquid has no Knudsen regime).
- The Kirchhoff heat of reaction integrates the $C_{p,L}$ of the solvent, as the energy balance does.
- The capacity factor of the mass-transfer resistances (`slope`, `secant`) evaluates the isotherm at the liquid $c$.

**What a liquid deck does not accept.** The deck checks stop a liquid deck that has:

- an isotherm kind that reads the partial pressure (refer to [Isotherms of a liquid fluid](isotherms.md#isotherms-of-a-liquid-fluid)), a heat of adsorption from the isotherm, the dual-site Langmuir water factors, or the `isosteric_rt` convention;
- a mass-transfer coefficient with Knudsen diffusion;
- a reaction on the partial-pressure basis, or with the dusty-gas effectiveness;
- a valve on the `linear` law, a compressor or a vacuum pump on a stream or a pressure end, or a pump-driven stream (*changed in 0.19*: a valve on the [liquid ISA law](boundary-conditions.md#liquid-valve-law) and a [liquid pump](boundary-conditions.md#liquid-pump) on a set-flow stream or a pressure end are accepted);
- condensation on the wall or the solid;
- a solvent without liquid data.

**A closed, heated liquid.** A closed liquid cannot expand. Thus heat increases its pressure by $(\alpha_P/\beta_T)\thinspace dT$. The solver log gives a warning for each step that closes the two bed ends of a liquid deck and heats it. The heat can come from a heating medium above the initial temperature, an energy source, a wall held above it, or an exothermic heat of adsorption. The warning gives the rate in bar per kelvin, and the increase for the temperature of the medium or the wall.

The KPIs of a liquid deck (inventory, boundary flows, stored energy) use the liquid $C$. A liquid deck has the [breakthrough KPIs](performance-metrics.md#breakthrough-kpis-of-a-liquid-deck) (*New in 0.19*). The stored energy of the liquid is $\varepsilon (C u)$ with $u = h - P v$ and the exact enthalpy of the equation of state, $h = \int C_{p,L}\thinspace dT + v_0 \left[(1 - \alpha_P T_0)(P - P_0) - \tfrac{1}{2}\beta_T (P - P_0)^2\right]$. Its differential $dh - v\thinspace dP = C_{p,L}\thinspace dT - \alpha_P v_0 T\thinspace dP$ is the temperature-form energy balance with its pressure work. Thus the [cycle energy balance](run-health.md) of a closed, heated liquid bed closes to the tolerance of the solver.

The run-health check SUPERSATURATION and its deck warning do not apply to a liquid deck. They compare the partial pressure $P y_i$ of a vapour with its saturation pressure. In a liquid, that test has no meaning: the solvent at 1 bar is far above its own $p_\text{sat}$ (water: 3.2 kPa at 25 °C), so each liquid deck would give a warning.

```python
import skarstrom as sk
sim = sk.Simulation.new(title="liquid")
sim.add_component("Water")
sim.add_component("Methanol")
sim.fluid.phase = "liquid"
sim.fluid.liquid_compressibility = 4.5e-10   # [1/Pa]; 0 takes the water data
print(sim.fluid.phase, sim.get("fluid.liquid_compressibility"))
sim.edit.set_solvent("Methanol")              # Methanol is now the first component and the solvent
sim.edit.move_component("Methanol", 1)        # and back: Water is the solvent again
print(sim.components)
```

#### User components, trace solutes and mass units

!!! note "New in 0.19"
    User components (`sim.add_user_component`, `fluid.user_component[<name>].*`), `fluid.solute_diffusivity`, `fluid.component_abstol`, `settings.trace_tolerance_factor`, the mass-concentration units of the compositions and the `mass_concentration` and `mass_loading` series.

**User components.** A liquid deck can use a solute that is not in the component table (PFAS, phenol, dyes). Define it with its molar mass and one of these: its molar volume at the normal boiling point $V_A$ (for the Wilke–Chang diffusivity), or a constant diffusivity. The formula is for display only. A user component:

- is for a liquid deck only, and cannot be the solvent (the first component);
- has a name of 1 to 40 letters, digits and the characters `_ . : + -`, which starts with a letter or a digit (for example `6:2-FTS`);
- must not have the name, the formula or the CoolProp alias of a table component (the comparison ignores case);
- needs a molar mass > 0, and $V_A > 0$ or a diffusivity > 0;
- has no saturation curve, no liquid data and no ideal-gas heat capacity. It cannot condense. On a liquid deck it uses the heat capacity of the solvent, as each component does.

`sim.edit.edit_user_component` changes the molar mass, the formula, $V_A$ or the diffusivity. `sim.remove_component` removes the component and its definition. It causes an error while a reaction uses the component. You cannot rename a user component.

**Diffusivity override.** `fluid.solute_diffusivity[<component>]` (m² s⁻¹, 0 to 10⁻⁸) replaces the Wilke–Chang value of a component of a liquid deck. This applies also to a table component. 0 (the default) keeps Wilke–Chang.

**Trace solutes.** A liquid deck gives each component its own absolute tolerances. The tolerance of the mole fraction of component $i$ is $s\thinspace x_{\text{ref},i}$. The tolerance of its loading is $s\thinspace q^*(x_{\text{ref},i})$. Here:

- $x_{\text{ref},i}$ is the largest inlet or initial mole fraction of $i$ in the deck;
- $q^*$ is the isotherm of each solid with $i$ alone at $x_{\text{ref},i}$ in the solvent, at the temperature where it is fed;
- $s$ is `settings.trace_tolerance_factor` (default 10⁻⁴).

- Each tolerance is between 10⁻³⁰ and 10⁻⁸. 10⁻⁸ is the scalar tolerance of a gas deck.
- A component that is in no inlet and no initial state keeps 10⁻⁸.
- `fluid.component_abstol[<component>]` > 0 (not tunable) replaces $s\thinspace x_{\text{ref},i}$. The tolerance of the loading is then `component_abstol` $q^*/x_{\text{ref}}$.
- A gas deck keeps the scalar tolerances.

Thus the solver resolves 1 ng/L of a solute ($x \approx 4\times10^{-17}$ for PFOA in water). With the gas tolerance of 10⁻⁸, the error test ignores it.

**Mass units.** On a liquid deck, the inlet, boundary and initial mole fractions (`endpoint[ID].y[<component>]`, `initial.y[<component>]`) also accept and give a mass concentration (kg/m3, g/L, mg/L, ug/L, ng/L).

- The conversion is at the EOS reference state, $c_{m,i} = x_i M_i / v_0$. It is exact there, because $v$ does not depend on the composition.
- The deck stores $x_i$.
- A liquid deck logs the series `mass_concentration` ($x_i C(T, P) M_i$ with the $C$ of the cell, kg/m3) and `mass_loading` ($q_i M_i$, kg/kg; 10⁻³ kg/kg is 1 mg/g).

```python
from skarstrom import ureg as u
sim.add_user_component("PFOA", 414.07 * u.g / u.mol, molar_volume=3.6e-4, formula="C8HF15O2")
sim.set("initial.y[PFOA]", 1 * u.ng / u.L)            # stored as a mole fraction
print(sim.get("initial.y[PFOA]"), sim.get("initial.y[PFOA]", unit="ng/L"))
sim.fluid.solute_diffusivity["PFOA"] = 5e-10           # [m2/s]; 0 = Wilke-Chang
sim.edit.edit_user_component("PFOA", formula="C7F15COOH")
```

### Where the component constants come from

A deck names its components by their [CoolProp](https://coolprop.org/) fluid names. The engine does not call CoolProp. The fixed constants of each component are in a table, `core/include/adsim/objects/component_properties.h`. The script `scripts/gen_component_properties.py` writes this table from the CoolProp fluid files:

- **Molar mass** $M_i$ of each component.
- **Formula, CAS number and aliases** (the component manifest).
- **Critical point, triple point and vapour-pressure equation** (the saturation pressure of the GAB isotherms, condensation and the SUPERSATURATION check; refer to [Isotherms](isotherms.md)).
- **Acentric factor** $\omega_i$ (`ComponentProperties::acentric`, the `acentric` of the fluid file), for the [cubic equations of state](#real-gas-cubic-equation-of-state). *New in 0.21.*

The heat capacity, the viscosity and the thermal conductivity come from polynomials (refer to the sections below).

!!! note "New in 0.10"
    The table replaces the CoolProp calls of earlier engines. The values are the same.

### Gas heat capacity

The heat capacity of each pure component is its **ideal-gas** heat capacity $C_{p0,i}(T)$. The engine evaluates it at the local gas temperature in each cell at each residual evaluation (`UpdateHeatCapacity`), from the NASA 7-coefficient polynomials (`Fluid::EvalIdealGasHeatCapacity`):

$$
\frac{C_{p0,i}}{R} = a_0 + a_1 T + a_2 T^2 + a_3 T^3 + a_4 T^4,\qquad
\frac{H_{0,i}}{R\thinspace T} = a_0 + \frac{a_1 T}{2} + \frac{a_2 T^2}{3} + \frac{a_3 T^3}{4} + \frac{a_4 T^4}{5} + \frac{a_5}{T}
$$

- Each component has one coefficient set, which is valid to 1000 K. This is the low-temperature set of TM-4513. Adsorption processes stay well below 1000 K, so the engine does not have the 1000–6000 K set of the report.
- The coefficients are those of McBride, Gordon and Reno (1993), *Coefficients for Calculating Thermodynamic and Transport Properties of Individual Species*, NASA TM-4513. They are copied without change, with the data source of each species (`core/include/adsim/objects/ideal_gas_heat_capacity.h`).
- The API gives the reference, and the TM-4513 label and data-source code of each species: `skarstrom.ideal_gas_heat_capacity_reference()` and `skarstrom.ideal_gas_heat_capacity_source(component)`; in C++, `kIdealGasHeatCapacityReference`, `NasaPolynomial::species` and `source`.
- Outside the range of a polynomial (below 200 K for most species, 298 or 300 K for a few, and above 1000 K), the engine uses the value at the nearer limit. The enthalpy continues linearly with that $C_{p0}$, so $dH_0/dT = C_{p0}$ everywhere.

Why the heat capacity is ideal-gas and depends on the temperature:

- **The initial temperature is only a start.** Earlier engines evaluated the CoolProp heat capacity one time, at the initial pressure and temperature, and kept it for the run. Thus the initial temperature also set a model parameter. Two runs with different initial temperatures got different cyclic steady states (for Ward 2024 with a start 40 K colder, the recovery changed by 2.4×10⁻⁴). A TSA cycle that heats the gas by 100 K also kept the heat capacity of the initial temperature.
- **Gas-phase values for condensable components.** A vapour such as water, ethanol or toluene uses its vapour heat capacity, whatever its pure state at the pressure and temperature of the bed (water at 298 K: 33.6 J mol⁻¹ K⁻¹, not the 75.3 of the liquid).
- **Ideal gas.** At PSA pressures, the real-gas correction to $C_p$ of the permanent gases is small (at 1 bar and 298 K: CO₂ +0.8 %, CH₄ +0.3 %, N₂ +0.2 %). A cubic EOS adds this correction (below).

The energy balance has the temperature form $\rho C_{p,g}(\partial T/\partial t + u\thinspace\partial T/\partial z)$, with the local $C_{p,g}(T)$. This form is exact for an ideal gas with the enthalpy $h = \int C_{p0}\thinspace dT$, so it needs no additional term. The open-system energy test (`ClosedBedEnergyTest.OpenSystemEnergyBalanceConvergesUnderGridRefinement`) examines the closure with this enthalpy.

**With a cubic EOS**, the molar heat capacity of the gas is $\tilde c_p = \tilde c_{p0} + c_p^R$. This is the ideal-gas mixture value of the polynomials (or of the constant mode), plus the residual heat capacity of the cubic at the $T$, $v = 1/C$ and composition of the cell.

- The gas heat capacity of the energy balance is $C\tilde c_p = \rho C_{p,g} + C c_p^R$ (`RealGasEnergyTerms::GasHeatCapacity`).
- The gas enthalpy is $\tilde h = \int \tilde c_{p0}\thinspace dT + h^R$.
- The logged `heat_capacity` series stays the ideal-gas part.

**Agreement with CoolProp.** `test_ideal_gas_heat_capacity.cpp` compares each polynomial with the ideal-gas $C_{p0}$ of CoolProp (the ideal-gas part of the reference equation of state), and it prints this table. The comparison starts at 200 K, or at the lower limit of the fit or the triple point of the fluid if higher. It stops at 800 K. The test fails if an error is more than 1 % for the light and permanent gases (Ar, CO₂, CO, He, H₂, Kr, CH₄, Ne, N₂, O₂, Xe) or more than 2 % for any other component.

| Component | Polynomial range [K] | Compared [K] | Largest error | at [K] | $C_{p0}$(298.15 K) [J mol⁻¹ K⁻¹] |
|---|---|---|---|---|---|
| Ammonia | 200–1000 | 200–800 | +0.57 % | 650 | 35.63 |
| Argon | 200–1000 | 200–800 | 0.00 % | — | 20.79 |
| Benzene | 200–1000 | 279–800 | −1.35 % | 424 | 81.92 |
| Butane | 200–1000 | 200–800 | −0.74 % | 200 | 98.66 |
| CarbonDioxide | 200–1000 | 217–800 | −0.14 % | 382 | 37.14 |
| CarbonMonoxide | 200–1000 | 200–800 | +0.13 % | 420 | 29.14 |
| Cyclohexane | 200–1000 | 280–800 | −1.81 % | 380 | 105.34 |
| Ethane | 200–1000 | 200–800 | −0.49 % | 200 | 52.50 |
| Ethanol | 200–1000 | 200–800 | −0.53 % | 415 | 65.31 |
| Ethylene | 200–1000 | 200–800 | −0.78 % | 200 | 42.89 |
| Fluorine | 200–1000 | 200–800 | +0.24 % | 655 | 31.30 |
| Helium | 200–1000 | 200–800 | 0.00 % | — | 20.79 |
| Hydrogen | 200–1000 | 200–800 | +0.91 % | 200 | 28.84 |
| HydrogenSulfide | 300–1000 | 300–800 | −0.29 % | 800 | 34.21 |
| Isobutane | 200–1000 | 200–800 | −0.65 % | 200 | 96.64 |
| Isopentane | 298–1000 | 298–800 | −0.15 % | 493 | 118.85 |
| Krypton | 200–1000 | 200–800 | 0.00 % | — | 20.79 |
| Methane | 200–1000 | 200–800 | +0.81 % | 745 | 35.69 |
| Methanol | 200–1000 | 200–800 | −0.38 % | 425 | 44.04 |
| Neon | 200–1000 | 200–800 | 0.00 % | — | 20.79 |
| Nitrogen | 200–1000 | 200–800 | −0.11 % | 685 | 29.12 |
| NitrousOxide | 200–1000 | 200–800 | +0.28 % | 210 | 38.63 |
| Octane | 200–1000 | 217–800 | −1.28 % | 217 | 187.78 |
| Oxygen | 200–1000 | 200–800 | +0.06 % | 365 | 29.38 |
| Pentane | 298–1000 | 298–800 | +0.50 % | 798 | 119.95 |
| Propane | 200–1000 | 200–800 | +0.69 % | 665 | 73.59 |
| Propylene | 200–1000 | 200–800 | +0.35 % | 665 | 64.43 |
| SulfurDioxide | 300–1000 | 300–800 | +0.10 % | 365 | 39.94 |
| SulfurHexafluoride | 300–1000 | 300–800 | −0.17 % | 355 | 97.42 |
| Toluene | 200–1000 | 200–800 | −1.33 % | 200 | 103.28 |
| Water | 200–1000 | 274–800 | +0.04 % | 744 | 33.59 |
| Xenon | 200–1000 | 200–800 | 0.00 % | — | 20.79 |

The larger differences for the heavier organics are differences between the two published correlations (the TM-4513 fit and the ideal-gas part of each reference equation of state). They are not fitting noise. Below its triple point (279 K), the two correlations of cyclohexane differ by up to 8 %. Thus the comparison starts at the triple point.

**Each component has a polynomial.** Earlier engines also had Hexane, which has no TM-4513 entry. Its heat capacity was the CoolProp value at the initial conditions, kept for the run.

**Air is not a component.** Earlier engines had Air: a lumped pseudo-component with one isotherm for N₂ and O₂ together, and a heat capacity mixed from the N₂, O₂ and Ar entries. Use the real species instead: Nitrogen and Oxygen (and Argon) for a separation, or Nitrogen alone for an inert carrier. A deck, adsorbent or cycle file that has Air loads with Nitrogen in its place. If the deck already has Nitrogen, the load adds the mole fractions of Air to those of Nitrogen, and it removes the isotherm, kinetics and heats of Air.

!!! note "Changed in 0.13"
    Air was removed, and decks with Air load with Nitrogen.

!!! note "Changed in 0.10"
    Hexane is removed. A deck that has Hexane does not load. The error names the component.

**Kirchhoff heats of reaction** integrate the same heat capacities exactly: $\Delta H_r(T) = \Delta H_r(T_\mathrm{ref}) + \sum_i \nu_i \int_{T_\mathrm{ref}}^{T} C_{p,i}\thinspace dT$.

### Constant gas heat capacity, viscosity and thermal conductivity {#constant-gas-heat-capacity-and-viscosity}

Models in the literature often use fixed gas properties. For example, Yancy-Caballero et al. (2020) and Haghpanah et al. (2013) use $C_{p,g} = 30.7$ J mol⁻¹ K⁻¹ and $\mu = 1.72\times10^{-5}$ Pa s. Three fluid switches give constant properties:

| Path | Values | Default | Effect of `constant` |
|---|---|---|---|
| `fluid.gas_heat_capacity_mode` | `ideal_gas` (0), `constant` (1); `coolprop` is an old name of `ideal_gas` and the registry accepts it | `ideal_gas` | The molar heat capacity of each component is `fluid.gas_heat_capacity[<component>]` [J mol⁻¹ K⁻¹, registry bounds 10 to 500]. $C_{p,i}$ is that value divided by $M_i$. |
| `fluid.viscosity_mode` | `polynomial` (0), `constant` (1) | `polynomial` (the mole-fraction mean below) | Each cell has the mixture viscosity `fluid.viscosity` [Pa s, default 1.8 × 10⁻⁵, registry bounds 10⁻⁶ to 10⁻⁴], whatever its temperature and composition. |
| `fluid.thermal_conductivity_mode` (*New in 0.27*) | `polynomial` (0), `constant` (1) | `polynomial` (the mole-fraction mean below) | Each cell has the mixture conductivity `fluid.thermal_conductivity` [W m⁻¹ K⁻¹, default 0.025, registry bounds 10⁻³ to 1], whatever its temperature and composition. A liquid also uses it. |

- The mixing rule below does not change with the `constant` heat capacity. Thus equal values give that molar heat capacity at all compositions.
- A new component starts with its ideal-gas heat capacity at 25 °C: the polynomial above at 298.15 K, rounded to 0.01 J mol⁻¹ K⁻¹ (`Fluid::DefaultGasHeatCapacity`). For example, 37.14 for CO₂ and 29.12 for N₂. You can change the value.
- The *Gas phase* adsorbed-phase heat capacity (`fluid.adsorbed_heat_capacity_mode = gas_phase`) uses the same $C_{p,i}\thinspace M_i$, at the temperature of the adsorbed phase (the gas temperature in LTE, the solid temperature in LTNE). Thus, with a constant gas heat capacity, it is also the constant.

### Mixture properties

All mixture properties use **linear mole-fraction mixing**. The engine evaluates them in each cell at each residual evaluation (`UpdateFluidDensity`, `UpdateHeatCapacity`, `UpdateViscosity`):

$$
M = \sum_i y_i\thinspace M_i,\qquad
\rho = \sum_i c_i\thinspace M_i = C\thinspace M,\qquad
C_{p,g} = \frac{\sum_i y_i\thinspace M_i\thinspace C_{p,i}}{\sum_i y_i\thinspace M_i}
$$

$$
\mu = \sum_i y_i\thinspace \mu_i(T),\qquad
k_g = \sum_i y_i\thinspace k_i(T)
$$

The engine mixes the heat capacity on the molar basis:

1. The mole fractions average the pure-component **molar** heat capacities $M_i C_{p,i}$. This is exact for an ideal-gas mixture.
2. The division by the mixture molar mass $M$ gives the specific $C_{p,g}$ [J kg⁻¹ K⁻¹]. The energy balance multiplies it by $\rho$.

Thus the volumetric heat capacity is $\rho\thinspace C_{p,g} = C \sum_i y_i\thinspace M_i\thinspace C_{p,i}$. All the users of the gas heat capacity use this one value: the energy balances, the convective enthalpy terms, the thermal dispersion and heat-transfer correlations, and the logged heat capacity. For 50/50 H₂/CO₂ it is approximately 33 J mol⁻¹ K⁻¹. A mole-fraction average of the specific $C_{p,i}$ would give approximately 174.

The linear rules for viscosity and conductivity are simpler than the Wilke or Wassiljewa mixing rules. The engine does **not** have the Wilke or Wassiljewa rules. The linear rules are satisfactory for the dilute, chemically similar mixtures that are typical of PSA.

### Viscosity and thermal conductivity polynomials

These polynomials, and the Chapman–Enskog diffusivities below, are **low-density** correlations. They do not depend on the pressure (the diffusivity depends on it only as $1/P$). A cubic EOS does not change them. At high pressure, the engine does not apply dense-gas corrections.

The engine evaluates the pure-component viscosity $\mu_i$ and conductivity $k_i$ in each cell at each residual evaluation. Thus they are degree-4 polynomials in temperature (`Fluid::EvalViscosity`, `Fluid::EvalThermalConductivity`). The coefficients are fitted offline and compiled into the program (`viscosity_coefficients.h`, `thermal_conductivity_coefficients.h`; `scripts/gen_transport_coefficients.py` writes the two files):

$$
\mu_i(T) = \sum_{n=0}^{4} a_{n,i}\thinspace T_c^{\thinspace n},\qquad
k_i(T) = \sum_{n=0}^{4} b_{n,i}\thinspace T_c^{\thinspace n},\qquad
T_c = \min\negthinspace \big(\max(T,\thinspace 150\ \text{K}),\thinspace 650\ \text{K}\big)
$$

- The engine **clamps the temperature to 150–650 K** (`Fluid::kViscTmin`, `kViscTmax`) before the evaluation. Outside that window the property keeps its value at the nearer end. The engine does not extrapolate.
- Each row of the tables has one of three sources. The comment of the row names it.

| Source | Components | Data |
|---|---|---|
| CoolProp | viscosity of all components except the eight below; conductivity of the same components except HydrogenSulfide and Cyclohexane | Least-squares fit of CoolProp's dilute-gas value, sampled at low pressure so that condensable components (water, alcohols, hydrocarbons) get their vapour values, not the liquid's (water at 298 K: 9.7 × 10⁻⁶ Pa s and 0.0184 W m⁻¹ K⁻¹). The row gives the primary correlation, for example Lemmon and Jacobsen (2004) for N₂, O₂ and Ar. Propylene (extended corresponding states) and the Isopentane viscosity (Chung method) are estimates. |
| NASA CEA | viscosity and conductivity of CarbonMonoxide, Ethylene, Fluorine, Krypton, Neon, NitrousOxide, SulfurDioxide and Xenon; conductivity of HydrogenSulfide | The transport database of the NASA CEA program (Svehla, NASA TM-4647, 1995), fitted to evaluated data, for example Bich et al. (1990) for the noble gases. The data start at 200 K (300 K for SulfurDioxide and HydrogenSulfide). Below that limit, the fit follows kinetic theory (Chapman–Enskog for $\mu$, Eucken for $k$) joined to the NASA curve in value and slope. |
| Eucken | conductivity of Cyclohexane | $k = \mu\thinspace (c_p + 1.25\thinspace R/M)$, with the viscosity row of the component and its ideal-gas heat capacity. |

- Each polynomial is within 1 % of its source where the source has data, and within 3 % of the kinetic-theory shape below the NASA limit.
- The Eucken relation underestimates the conductivity of polyatomic gases. Earlier engines used it for the eight NASA components, and it gave values up to 21 % low (Ethylene at 650 K). Their Chapman–Enskog viscosity, with the Lennard-Jones parameters of Svehla (1962), was about 3.5 % low for Neon, Krypton and Xenon.
- The model ignores the pressure dependence. Gas viscosity changes by less than approximately 1 % over 0.1–10 bar.
- If a fit gives a value that is not positive at the window edges, the engine uses 10⁻⁶ Pa s (viscosity) or 10⁻⁴ W m⁻¹ K⁻¹ (conductivity) instead. A positive value is not changed.
- A component with no coefficients uses 1 × 10⁻⁵ Pa s and 0.024 W m⁻¹ K⁻¹.

### Binary diffusion coefficients (Chapman–Enskog)

The engine evaluates the binary molecular diffusion coefficient of each pair of components in each cell at each residual evaluation, at the gas temperature and pressure of the cell. It uses the Chapman–Enskog relation in the form of Poling, Prausnitz and O'Connell (*The Properties of Gases and Liquids*, 5th ed., 2001, Chapter 11) (`core/src/equations/binary_diffusion_model.cpp`):

$$
D_{ij} = \frac{2.6635\times10^{-7}\thinspace T^{3/2}}{\left(P/10^{5}\right)\thinspace M_{ij}^{1/2}\thinspace \sigma_{ij}^{2}\thinspace \Omega_D},
\qquad
M_{ij} = \frac{2}{1/M_i + 1/M_j}
$$

with $D_{ij}$ in m² s⁻¹, $T$ in K, $P$ in Pa (thus $P/10^5$ is in bar), the molar masses $M$ in g mol⁻¹ and $\sigma_{ij}$ in Å. The constant is $\tfrac{3}{16}\sqrt{2\pi k_B^3 N_A / (0.5\times10^{-3}\ \text{kg mol}^{-1})}\big/(10^5\ \text{Pa}\cdot\pi\cdot10^{-20}\ \text{m}^2) = 2.6635246\times10^{-7}$, with the exact SI values of $k_B$ and $N_A$.

!!! note "Changed in 0.16"
    Earlier versions used the rounded textbook constant $2.66\times10^{-7}$ (0.00266 cm² s⁻¹ in Poling et al.), which gives every $D_{ij}$ 0.13 % low.

The collision integral is the correlation of Neufeld, Janzen and Aziz (1972) in the reduced temperature $T^* = T/\varepsilon_{ij}$:

$$
\Omega_D = \frac{A}{(T^*)^{B}} + \frac{C}{\exp(D\thinspace T^*)} + \frac{E}{\exp(F\thinspace T^*)} + \frac{G}{\exp(H\thinspace T^*)}
$$

$A = 1.06036$, $B = 0.15610$, $C = 0.19300$, $D = 0.47635$, $E = 1.03587$, $F = 1.52996$, $G = 1.76474$, $H = 3.89411$.

The pair parameters come from the Lorentz–Berthelot combining rules, with the Lennard-Jones length $\sigma_i$ [Å] and energy $\varepsilon_i$ (as $\varepsilon/k_B$, K) of each component:

$$
\sigma_{ij} = \tfrac12\left(\sigma_i + \sigma_j\right), \qquad \varepsilon_{ij} = \sqrt{\varepsilon_i\thinspace \varepsilon_j}
$$

The Lennard-Jones parameters are those of Svehla (NASA TR R-132, 1962, Table I(a)). Octane and toluene use the pairs of the CoolProp viscosity fits. Isopentane uses the n-pentane row.

| Symbol | Description | Unit |
|---|---|---|
| $D_{ij}$ | Binary diffusion coefficient of the pair $i$, $j$ | m² s⁻¹ |
| $M_i$ | Molar mass of component $i$ | g mol⁻¹ |
| $\sigma_i$, $\sigma_{ij}$ | Lennard-Jones length of component $i$, of the pair | Å |
| $\varepsilon_i$, $\varepsilon_{ij}$ | Lennard-Jones energy over $k_B$ of component $i$, of the pair | K |
| $T^*$ | Reduced temperature $T/\varepsilon_{ij}$ | - |
| $\Omega_D$ | Diffusion collision integral | - |

### Molecular diffusion in a mixture

Each component $i$ has one effective molecular diffusivity $D_{i,m}$ in each cell (`UpdateMolecularDiffusionCoefficient` and `UpdateWilkeMixtureDiffusivity` in `core/src/equations/adsorbent_equations.cpp`). It depends on the number of components $N$:

- **One component.** $D_{i,m} = D_{ii}$, the self-diffusion coefficient: the relation above with $\sigma_{ii} = \sigma_i$, $\varepsilon_{ii} = \varepsilon_i$ and $M_{ii} = M_i$.
- **Two components.** Both components take the binary value, $D_{1,m} = D_{2,m} = D_{12}$.
- **Three or more components.** Wilke's equation (Wilke 1950), with a smooth floor on the partner mole fractions (`WilkeMixtureDiffusivity` in `adsim/equations/binary_diffusion_model.h`):

$$
D_{i,m} = \frac{\sum_{j \ne i} \hat y_j}{\left\lvert \sum_{j \ne i} \hat y_j / D_{ij} \right\rvert},
\qquad \hat y_j = \tfrac{1}{2}\left(y_j + \sqrt{y_j^2 + \delta^2}\right),
\qquad \delta = 10^{-6}
$$

- The $y_j$ are the raw mole fractions of the cell (the unknowns of the solver). They are not normalised to a sum of one.
- Without the floor ($\hat y_j = y_j$) and with $\sum_{j \ne i} y_j = 1 - y_i$, this is Wilke's equation $D_{i,m} = (1 - y_i)\big/\sum_{j\ne i} (y_j/D_{ij})$. It is the harmonic mean of the binary coefficients, weighted by the mole fractions of the other components on an $i$-free basis. It describes the diffusion of component $i$ through a stagnant mixture of the other components (refer to Poling, Prausnitz and O'Connell, Chapter 11).
- For a trace component ($y_i \to 0$) it is Blanc's law (Blanc 1908), $1/D_{i,m} = \sum_{j \ne i} y_j/D_{ij}$, the exact Stefan–Maxwell limit. The literature often uses the two names for the same rule. Before 0.16 the engine called this rule Blanc's law.
- It is not a full Stefan–Maxwell model: the diffusion fluxes of the components are not coupled to each other. (The `dusty_gas` reaction mode has its own Maxwell–Stefan transport; refer to [Reactions](reactions.md#the-dusty_gas-mode).)

The floor $\delta$ is 100 times the absolute tolerance of the solver on a mole fraction. Below approximately $10^{-8}$, a mole fraction is solver noise, and the rule weights the partners by their ratios. The floor keeps those ratios out of $D_{i,m}$. The absolute value keeps $D_{i,m} > 0$ for a Newton probe with $P < 0$, where all $D_{ij} < 0$.

Limits:

- **Component $i$ in trace amounts** ($y_i \to 0$, $\sum_{j\ne i} y_j \to 1$): $D_{i,m}$ tends to the mole-fraction-weighted harmonic mean of $D_{ij}$, Blanc's law.
- **Component $i$ pure** (every $y_j \to 0$): the plain formula is $0/0$; with the floor, $D_{i,m}$ is the unweighted harmonic mean of the $D_{ij}$.
- **At all compositions:** $D_{i,m}$ is between the smallest and the largest $D_{ij}$. It does not depend on the order of the partners, and it is a smooth function of the mole fractions. Where each partner has $y_j \ge 10^{-3}$, it equals Wilke's equation without the floor to a relative $2 \times 10^{-7}$ ($2 \times 10^{-5}$ at $y_j \ge 10^{-4}$).

!!! note "Changed in 0.16"
    Earlier versions regularised the denominator instead, $\left\lvert \sum_{j \ne i} y_j \right\rvert \big/ \sqrt{\epsilon + (\sum_{j \ne i} y_j / D_{ij})^2}$ with $\epsilon = 10^{-12}$ s² m⁻⁴, which gave $D_{i,m} \to 0$ in a cell of pure $i$.

| Symbol | Description | Unit |
|---|---|---|
| $D_{i,m}$ | Effective molecular diffusivity of component $i$ in the mixture | m² s⁻¹ |
| $y_j$, $\hat y_j$ | Mole fraction of component $j$ (unnormalised), and its smooth floor | - |
| $\delta$ | Scale of the smooth floor (`kWilkeMoleFractionFloor`) | - |

- C. R. Wilke, "Diffusional properties of multicomponent gases", Chem. Eng. Prog. 46 (1950) 95–104.
- A. Blanc, "Recherches sur les mobilités des ions dans les gaz", J. Phys. Theor. Appl. 7 (1908) 825–839.

**Mixture diffusivity in the Schmidt number.** The Schmidt number uses the mole-fraction-weighted mean of the component diffusivities, with a floor (`UpdateSchmidtNumber`):

$$
\mathrm{Sc} = \frac{\mu}{\rho\thinspace D_{mix}}, \qquad D_{mix} = \max\left(\sum_i y_i\thinspace D_{i,m},\ 10^{-9}\ \text{m}^2\thinspace\text{s}^{-1}\right)
$$

**Where each diffusivity is used.**

| Model term | Diffusivity |
|---|---|
| Axial dispersion, Ruthven, Taylor–Aris, Edwards–Richardson and Wakao–Funazkri ([Transport Correlations](transport-correlations.md#molecular-diffusivity-of-each-component)) | $D_{i,m}$ of each component (*changed in 0.15*: a user-entered constant $D_m$ before) |
| Film mass-transfer coefficient, $k_f = \mathrm{Sh}\thinspace D_{i,m}/d$ (the film term of the kinetic models) | $D_{i,m}$ |
| Haynes (1973) mass-transfer coefficient (film and macropore terms) | $D_{i,m}$ |
| Macropore molecular-diffusion term (Macropore, Macropore + Knudsen, Macropore capacity factor, Mass-transfer resistances) | the model's constant molecular diffusivity when it is set above 0; otherwise $D_{i,m}$ |
| Schmidt number, and through it the Sherwood correlations | $D_{mix}$ above |
| Thiele modulus of a reaction, $D_{eff} = (\varepsilon_p/\tau)\thinspace D_{i,m}$ of the key reactant ([Reactions](reactions.md)) | $D_{i,m}$ |

Refer to [Kinetic Models](kinetic-models.md) for the mass-transfer coefficients. On a liquid deck, the Wilke–Chang diffusivity replaces $D_{i,m}$ (refer to [Liquid fluid](#liquid-fluid)).

### Other gas properties

- **Molecular diffusivities** come from the Chapman–Enskog binary-diffusion model and the mixture rules above.
- **Adsorbed-phase heat capacity** is a constant for each component (`fluid.adsorbed_heat_capacity[<component>]`), or, with `fluid.adsorbed_heat_capacity_mode = gas_phase`, $C_{p,i}\thinspace M_i$ from the same gas heat capacity at the temperature of the adsorbed phase. Refer to [Energy Balance](energy-balance.md#adsorbed-phase-heat-capacity).
- **Isothermal runs** evaluate all of the above at the fixed temperature $T_{\text{iso}}$. Refer to [Isothermal mode](energy-balance.md#isothermal-mode).

### Liquid properties and latent heat

!!! note "Used by the wall liquid film and the liquid hold-up"
    The engine has the data and the functions below (`adsim/objects/liquid_properties.h`), and the tests cover them.

    - The [wall liquid film](mass-balance.md#condensation-on-the-wall) uses the latent heat and the liquid heat capacity (*New in 0.19*).
    - The [liquid hold-up on the solid](mass-balance.md#condensation-on-the-solid-liquid-hold-up) uses those two and the saturated-liquid density. The density gives the automatic maximum hold-up and the liquid volume fraction of the [LIQUID_HOLDUP](run-health.md#liquid_holdup) warning (*New in 0.19*).
    - The [liquid fluid](#liquid-fluid) uses the other functions.

**Latent heat of vaporisation.** The latent heat of a component with a saturation curve is the ideal-gas Clausius–Clapeyron relation on the vapour-pressure ancillary that the equilibrium uses (refer to [Where the component constants come from](#where-the-component-constants-come-from)):

$$
\Delta H_{vap}(T) = R\thinspace T^2 \frac{d \ln p_{sat}}{dT}
$$

- The derivative is analytic. With $\theta = 1 - T/T_r$ and $S = \sum_i n_i \theta^{t_i}$, it is $dS/dT = -\frac{1}{T_r}\sum_i n_i t_i \theta^{t_i - 1}$, and $d\ln p_{sat}/dT = dS/dT$. When the ancillary uses $\tau_r$, it is $\frac{T_r}{T}\frac{dS}{dT} - \frac{T_r}{T^2}S$.
- As the saturation pressure, the derivative is 0 at $T \ge T_c$ and below $0.75\,T_{triple}$.
- The value agrees with the equilibrium by construction. It is the ideal-gas value: for water it is 44.06 kJ/mol at 298.15 K and 41.32 kJ/mol at 373.15 K. The true enthalpy of vaporisation is 43.99 and 40.65 kJ/mol.
- Without an ancillary, the value is NaN.

**Saturated-liquid data.** Each component of the table that has a saturation curve and a liquid window of at least 20 K has fits to the saturated liquid over the window $[T_{lo}, T_{hi}] = [\max(T_{triple}, 200\ \mathrm{K}), \min(0.9\,T_c, 600\ \mathrm{K})]$:

| Property | Form |
|---|---|
| Molar density | The CoolProp `rhoL` ancillary, $\rho = \rho_{red}(1 + \sum_i n_i \theta^{t_i})$ |
| Isobaric heat capacity $C_{p,L}$ [J/(mol K)] | Degree-4 polynomial in $T$ |
| Isothermal compressibility $\beta_T$ [1/Pa] | $\exp$ of a degree-6 polynomial in $T$ (fit of $\ln\beta_T$) *(changed in 0.19)* |
| Isobaric expansivity $\alpha_P$ [1/K] | $\exp$ of a degree-12 polynomial in $T$ (fit of $\ln\alpha_P$ to CoolProp's value) *(changed in 0.19)* |
| Viscosity $\mu$ [Pa s] | Vogel, $\ln\mu = A + B/(T - C)$ |
| Thermal conductivity $k$ [W/(m K)] | Degree-2 polynomial in $T$ |

- The polynomials are in $x = 2(T - T_{lo})/(T_{hi} - T_{lo}) - 1$, and their relative error is almost minimax.
- The molar volume at pressure $p$ is $v = \exp(-\beta_T (p - p_{sat}))/\rho$.
- The accessors clamp $T$ to the window and do not extrapolate (as for the gas viscosity).

The data come from CoolProp 6.7.0 at development time: from the fluid files that the component table pins (by commit and SHA-256), and from the CoolProp functions at saturation. The engine does not link CoolProp. `scripts/gen_liquid_properties.py` writes `liquid_properties.gen.h`, and CI runs it with `--check`. The header records the maximum relative error of each fit for each component:

- For water: 0.1 % (density), 0.7 % ($C_{p,L}$), 0.07 % ($\beta_T$), 4 % ($\mu$), 1.5 % ($k$) and 0.9 % ($\alpha_P$).
- The largest over all components: 0.5 % for $\beta_T$ (ethanol) and 0.9 % for $\alpha_P$ (water).

**$\beta_T$ and $\alpha_P$.** Both are fits to the saturated liquid of CoolProp, as the other properties are.

- Below the normal boiling point, the saturated liquid is almost the 1 bar isobar (for water the two differ by less than 0.05 % at 298 K and 343 K). Above it, the saturated liquid follows the pressure of a closed heated bed. The accessors ignore the pressure.
- Both fits are of the logarithm, so the value is always positive. A polynomial of $\ln\beta_T$ follows the minimum of water at approximately 319 K and the increase towards $0.9\,T_c$.
- The expansivity is not the derivative of the density ancillary. That derivative is 20 % low for water at 298 K (2.04 × 10⁻⁴ 1/K against 2.57 × 10⁻⁴ 1/K).
- Water has its density maximum at 277 K. There $\alpha_P$ is zero and a relative error has no meaning. Thus the fit and its score use only the temperatures where $\alpha_P$ is at least 2 % of its maximum (water: $T \ge 283.5$ K). Below that, $\alpha_P$ stays positive.
- For water, the error of $\alpha_P$ is below 1 % over 284–582 K, and the error of $\beta_T$ is below 0.1 %.
- The pressure increase of a closed heated liquid, $dP/dT = \alpha_P/\beta_T$, is 5.7 bar/K for water at 298 K, within 0.5 % of CoolProp.
