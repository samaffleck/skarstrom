# Governing Equations

This page is the map of the model. It lists the balances, the unknowns that each balance solves for, and the closures. It also gives the C++ function that evaluates each residual. Read this page first. Then read the page of each balance. [Numerics](numerics.md) gives the discrete form and the integrator.

Skarstrom is a one-dimensional model of an adsorption column. The engine divides the column into cell-centred finite volumes along the axis $z$. The model has three types of equations:

- partial differential equations (PDEs): the balances of mass and energy, in space and time;
- ordinary differential equations (ODEs) in each cell: the loadings and the condensate hold-ups;
- algebraic equations: the momentum balance, the equation of state and the closures.

The engine integrates all of them together as one system of differential-algebraic equations (DAEs).

## Balances

The model has five balances. The momentum balance has no time derivative.

| Balance | Page | Unknown it solves for | Residual function |
|---|---|---|---|
| Overall mass balance | [Mass Balance](mass-balance.md) | pressure $P$ in each cell | `UpdatePressure` |
| Momentum balance | [Momentum Balance](momentum-balance.md) | superficial velocity $u$ on each cell face (algebraic) | `UpdateVelocity` |
| Component mass balance | [Mass Balance](mass-balance.md#component-mass-balance) | mole fraction $y_i$ of each component in each cell | `UpdateMoleFraction` |
| Energy balance of the bed | [Energy Balance](energy-balance.md) | gas temperature $T$ (and the solid temperature $T_s$ under LTNE) | `UpdateTemperature`, `UpdateFluidTemperature`, `UpdateSolidTemperature` |
| Wall energy balance | [Wall Energy Balance](wall-energy-balance.md) | wall temperature $T_w$ in each cell | `UpdateWallTemperature` |

The residual functions are in `core/src/equations/adsorbent_equations.cpp`. `Equations::Initialise` (`core/src/equations/equation.cpp`) selects the unknowns of a run.

- **Momentum.** Each layer selects the Ergun equation, Darcy's law with the Kozeny–Carman permeability, or Darcy's law with the Blake–Kozeny permeability. A structured layer (monolith or laminate) uses the laminar Hagen–Poiseuille law.
- **Energy.** The bed has two modes. Local thermal equilibrium (LTE) gives one temperature for the gas and the solid. Local thermal non-equilibrium (LTNE) gives a gas temperature and a solid temperature. Refer to [Energy Balance](energy-balance.md).
- **Isothermal runs.** An isothermal run does not solve the three temperature balances. It holds $T$, $T_s$ and $T_w$ at the isothermal temperature. Refer to [Isothermal mode](energy-balance.md#isothermal-mode).

## Equation of state and the pressure unknown

The fluid of the deck sets the equation of state (EOS). The EOS changes which unknown is differential. Refer to [Equation of State](equation-of-state.md).

| Fluid | Deck setting | Pressure $P$ | Concentration $C$ |
|---|---|---|---|
| Ideal gas (default) | `fluid.phase = gas`, `fluid.equation_of_state = ideal_gas` | differential | not an unknown: $C = P/(RT)$ |
| Real gas, cubic EOS | `fluid.equation_of_state = peng_robinson` or `soave_redlich_kwong` | algebraic | differential, with the EOS row $P^{EOS}(T, 1/C, \hat y) - P = 0$ (`UpdateConcentration`) |
| Weakly compressible liquid | `fluid.phase = liquid` | differential | not an unknown: $C = 1/v(T, P)$ |

## Ordinary differential equations in each cell

| Unknown | Page | Present when | Residual function |
|---|---|---|---|
| Loading $q_{i,k}$ of component $i$ on adsorbent $k$ | [Kinetic Models](kinetic-models.md) | the cell contains adsorbent $k$ and the isotherm of the pair is not `inert` | `UpdateAdsorbedConcentration` |
| Slow-site loading of a dual-rate linear driving force | [Kinetic Models](kinetic-models.md) | the pair has a fast-site fraction below 1 | `UpdateSlowAdsorbedConcentration` |
| Reaction-only loading | [Reactions](reactions.md#adsorbed-species) | a reaction names the adsorbed species of an `inert` pair | `UpdateAdsorbedConcentration` |
| Wall liquid film $L_w$ | [Mass Balance](mass-balance.md#condensation-on-the-wall) | `condensation.wall_film.enabled[C] = true` | `UpdateWallLiquidFilm` |
| Liquid hold-up on the solid $L$ | [Mass Balance](mass-balance.md#condensation-on-the-solid-liquid-hold-up) | `condensation.holdup.enabled[C] = true` | `UpdateLiquidHoldup` |

## Algebraic closures

These relations close the system. The engine evaluates them before the residuals in each call.

- [Isotherms](isotherms.md): the equilibrium loading of each component.
- [Kinetic Models](kinetic-models.md): the mass-transfer coefficients of the rate models.
- [Reactions](reactions.md): the reaction rates. They give the reaction sources of the mass and energy balances.
- [Transport Correlations](transport-correlations.md): the axial dispersion, the thermal conductivity and the heat-transfer coefficients.
- [Equation of State](equation-of-state.md): the ideal-gas law, the cubic EOS (Peng–Robinson, Soave–Redlich–Kwong) or the weakly compressible liquid, and the mixture properties (viscosity, heat capacity, thermal conductivity, molecular diffusivities).

## Numerical solution

1. The run compiles the deck into a `Model` (`Model::Compile`, `core/include/adsim/solver/model.h`). The model is an evaluated copy of the deck. The run does not write the deck that you give it.
2. A finite volume method discretises the PDEs in space.
3. SUNDIALS IDA integrates the DAEs in time. IDA uses a variable-order, variable-step backward differentiation formula (BDF).
4. At each time step, a Newton iteration solves the non-linear system.

[Numerics](numerics.md) describes the discretisation, the integrator settings, the Jacobian and cyclic steady state. [Running the Solver](solver-settings.md) gives the settings that you can change.
