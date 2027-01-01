## Numerics

This page tells how the solver gets numbers from the [governing equations](equations.md). It covers the spatial discretisation, the time integrator and its settings, the Jacobian, and the detection and acceleration of cyclic steady state (CSS). Read [Governing Equations](equations.md) first. [Running the Solver](solver-settings.md) gives the settings that you can change and how to troubleshoot a run. The source files are:

| Item | Source |
|---|---|
| Residuals | `core/src/equations/adsorbent_equations.cpp` |
| Unknowns, layout and absolute tolerances | `core/src/equations/equation.cpp` (`Equations::Initialise`), `core/include/adsim/equations/equation.h` |
| Integrator settings and their defaults | `core/include/adsim/solver/ida_settings.h` (`IDASettings`) |
| Time integration, retries, band size | `core/src/solver/coupled_solver.cpp` (`CoupledSolver`, `SolverData`) |
| Jacobian | `core/src/solver/jacobian.cpp`, `core/include/adsim/solver/jacobian.h` |
| CSS test and acceleration | `core/src/solver/cyclic_steady_state.cpp`, `core/include/adsim/solver/cyclic_steady_state.h` |
| Compiled model of a run | `core/include/adsim/solver/model.h` (`Model::Compile`) |

A run does not solve the deck that you give it. `Model::Compile` copies the deck, evaluates its expressions and prepares the copy. The solver integrates that copy. Thus a run does not write the deck.

---

### Spatial discretisation: cell-centred finite volumes

The engine divides the column into cells along its axis:

- Each layer has its **Number of cells** (`layer[ID].cells`), each of equal width $\Delta z = L/N$.
- An optional bottom or top [void region](getting-started.md) adds one lumped cell.
- One **ghost cell** at each end holds the boundary condition.
- Layers with different cell widths can be adjacent.

The cell-centred unknowns are in the table below. `Equations::Initialise` registers them, in this order, cell by cell.

| Unknown | Residual | Present when | Absolute tolerance |
|---|---|---|---|
| total concentration $C$ | the cubic equation of state, $(P^{EOS} - P)/(RT) = 0$ ([below](#real-gas-pressure-explicit-residual-and-face-roots)) | a cubic equation of state only. Otherwise $C$ is not an unknown: the engine calculates it from $P$ and $T$ (`IDASettings::derived_concentration_`, on by default) | 10⁻⁸ mol m⁻³ |
| pressure $P$ | overall mass balance ([Mass Balance](mass-balance.md)) | always | 10⁻⁶ Pa |
| gas temperature $T$ | bed energy balance ([Energy Balance](energy-balance.md)) | non-isothermal runs | 10⁻⁴ K |
| solid temperature $T_s$ | solid energy balance | LTNE only. In LTE, $T_s$ is a copy of $T$, not an unknown (`IDASettings::alias_lte_solid_temperature_`, on by default) | 10⁻⁴ K |
| wall temperature $T_w$ | [wall energy balance](wall-energy-balance.md) | non-isothermal runs | 10⁻⁴ K |
| face velocity $u$ | momentum balance ([below](#momentum-darcy-and-ergun-as-face-residuals)) | always (one per face) | 10⁻⁶ m s⁻¹ |
| mole fraction $y_i$ of each component | component mass balance | always | 10⁻⁸ |
| loading $q_{i,k}$ of each component on each adsorbent $k$ | the [kinetic rate model](kinetic-models.md) | the cells of the layers that contain adsorbent $k$; not for an inert pair | 10⁻⁸ mol kg⁻¹ |
| slow-site loading of a dual-rate LDF component | the slow-site rate | a fast-site fraction below 1 | 10⁻⁸ mol kg⁻¹ |
| wall liquid film $L_w$ | [film balance](mass-balance.md#condensation-on-the-wall) | wall condensation on | 10⁻⁶ mol m⁻² |
| liquid hold-up $L$ on the solid | [hold-up balance](mass-balance.md#condensation-on-the-solid-liquid-hold-up) | hold-up condensation on; packed cells only | 10⁻⁶ mol m⁻³ |

In an [isothermal run](energy-balance.md#isothermal-mode), the engine removes the three temperatures from the unknowns. Void cells have no solid temperature and no loadings.

**Where the results are.** A ghost-cell value is not a value at a location in the bed. For example, the temperature ghost of an inlet holds $2T_{in} - T_1$, so that the face between it and the first cell is at $T_{in}$. Thus the results never give a ghost value.

- The axial profiles of cell quantities are at the cell centres.
- The axial profiles of face quantities (velocity, flow rates) are at the faces.
- The bed ends give the physical boundary value. At an inlet, this is the composition, temperature and pressure that the inlet sets. At an outlet, it is the bed-end face value. The boundary-stream logs record the same values ([Results](python.md#results), `adsim/solver/bed_series.h`).

**Staggered face velocities.** The superficial velocity $u$ is not at the cell centres. It is on the **faces** between adjacent cells, and on the faces between the ghost cells and the bed. Each face has the momentum balance as its residual. Thus the flux through each face comes from the pressures on its two sides, without interpolation. The finite-volume balances use these face velocities directly. For example, the convective term of the component balance in cell $n$ is the difference of the face fluxes

$$
F_{n+1/2} - F_{n-1/2},\qquad F_{n+1/2} = \frac{T_n}{P_n}\thinspace \frac{y_{i,n+1/2}\thinspace P_{n+1/2}\thinspace u_{n+1/2}}{T_{n+1/2}}
$$

$P$ and $T$ at a face are the means of the two cells. For a cubic equation of state, the face flux uses the face concentration $C_f$ in place of $P_f/(RT_f)$ ([below](#real-gas-pressure-explicit-residual-and-face-roots)). The staggered grid prevents the checkerboard pressure modes of a collocated grid. It also makes the scheme conservative: the quantity that leaves one cell through a face goes into the adjacent cell.

**Dispersion and conduction** fluxes are central differences, one flux per face. Through the face between cells $n$ and $n+1$ the flux of a quantity $\phi$ with transport coefficient $k$ is

$$
J_{n+1/2} = k_{n+1/2}\thinspace \frac{\phi_{n+1} - \phi_n}{h_{n+1/2}},\qquad h_{n+1/2} = \tfrac12\left(\Delta z_n + \Delta z_{n+1}\right),\qquad k_{n+1/2} = \left(\frac{w_n}{k_n} + \frac{w_{n+1}}{k_{n+1}}\right)^{-1},\quad w_n = \frac{\Delta z_n}{\Delta z_n + \Delta z_{n+1}}
$$

with $h$ the distance between the two cell centres and $k_{n+1/2}$ the cell-width-weighted harmonic mean, so that $k_{n+1/2}/h_{n+1/2} = 1/\left(\Delta z_n/2k_n + \Delta z_{n+1}/2k_{n+1}\right)$ is the conductance of the two half cells in series. In the component balance $\phi = y_i$ and $k = \varepsilon_b D_{ax}$, times the face concentration $P_{n+1/2}/(R\thinspace T_{n+1/2})$: the half cells in series of the product $\varepsilon_b D_{ax}$, which is $\varepsilon_b$ times the harmonic mean of $D_{ax}$ where the two cells have the same voidage. In the gas energy balance (LTE, and the gas of LTNE) $\phi = T$ and $k = \lambda_{ax}$, as for the [solid conduction](energy-balance.md) of a structured layer; in the [wall](wall-energy-balance.md) $\phi = T_w$ and $k = k_w$. Each balance takes the difference of its two face fluxes (the wall per unit volume, divided by $\Delta z_n$). The flux through a face is therefore the same for the two cells that share it, and dispersion and conduction move species and heat between cells without creating or destroying any, also at a layer interface where the cell width, the voidage or the coefficient jumps. A face that touches a void region carries no dispersion and no gas conduction ($D_{ax} = \lambda_{ax} = 0$ in the void, so the series conductance is zero); the wall conducts across it. The two bed-end faces of the wall span the end cell's own width, the ghost cell mirroring it. Before this was corrected (see the changelog) each cell divided the face gradient by its own width, the component balance also took the cell's own $\varepsilon_b$ and the gas conduction the arithmetic mean of $\lambda_{ax}$, so at an interface one cell lost a different amount from what its neighbour gained (with $\Delta z_n = 2\Delta z_{n+1}$, the finer cell gained twice what the coarser one lost).

**Cross-section of the cells.** The balances contain the area of each face and the volume of each cell. Integrated over cell $n$ and divided by the volume $V_n = \bar A_n \Delta z_n$, each flux term is

$$
\frac{1}{A}\frac{\partial (A J)}{\partial z} \;\to\; \frac{a_{e,n} J_{n+1/2} - a_{w,n} J_{n-1/2}}{\Delta z_n},\qquad a_{e,n} = \frac{A_{n+1/2}}{\bar A_n},\quad a_{w,n} = \frac{A_{n-1/2}}{\bar A_n}
$$

- $A_{n+1/2}$ is the area of the face between cells $n$ and $n+1$. $\bar A_n$ is the mean area of cell $n$, that is, its volume divided by its width.
- All face fluxes take the ratios: convection of moles and of heat, dispersion, and gas conduction. Thus the two cells that share a face exchange the same quantity, for an area that varies along the bed also.
- In a non-conservative convective term $u\,\partial\phi/\partial z$, the velocity of the cell is the mean of its two face flows over its mean area, $\tfrac12(a_{e,n} u_{n+1/2} + a_{w,n} u_{n-1/2})$.
- The momentum balance of a face does not change. It uses the superficial velocity at that face.
- The closures (the Reynolds number and the dispersion models) use the velocity of the cell, $a_{e,n} u_{n+1/2}$.
- The bed shapes `cylinder`, `square` and `rectangle` have a constant area. Then all ratios are 1. The engine compiles each residual two times (`WithCellAreas`, `adsim/objects/domain.h`), and the version for a constant area does not contain the ratios.
- The bed shape [`tapered`](deck-file-format.md#tapered-bed-shape-version-7) (*New in 0.30.*) has an area that varies along the bed. It always uses the ratios, also when its two diameters are equal.
- The bed shape [`radial_annulus`](deck-file-format.md#radial-annulus-bed-shape-version-8) (*New in 0.30.*) also uses the ratios. Its path coordinate $z$ is the radial distance from the bottom end.
- Any other area function is available only as a C++ hook for the verification tests (`Bed::area_profile_`). A deck, the parameter registry and Python cannot set it.
- A bed with a structured layer does not accept an area that varies along the bed.

**Per-component dispersion.** *New in 0.15.* With a [coefficient per component](mass-balance.md#dispersion-with-a-coefficient-per-component) (every dispersion model but the Constant one), component $i$ has its own face coefficient $k_{i,f}$, the face value of $\varepsilon_b D_{ax,i}$ formed as above. Its flux through the face between cells $a$ and $b$ is

$$
J_{i,f} = \frac{C_f}{h_f}\left[k_{i,f}\,(y_{i,b} - y_{i,a}) - \hat y_{i,f}\,S_f\right], \qquad S_f = \sum_j k_{j,f}\,(y_{j,b} - y_{j,a}), \qquad \hat y_{i,f} = \frac{\bar y_{i,f}}{\sum_k \bar y_{k,f}}
$$

with $\bar y_{i,f}$ the mean of the two cells' mole fractions. The normalisation makes $\sum_i \hat y_{i,f} = 1$ exactly, so $\sum_i J_{i,f} = S_f - S_f = 0$ to round-off through every face, also where the solver's $\sum_i y_i$ differs from 1 by its tolerance. The flux is single valued, as before. $S_f$ and $\sum_k \bar y_{k,f}$ are computed once per face and residual evaluation (`Equations::dispersion_drift`). The correction couples the mole fractions of neighbouring cells, which stays within the Jacobian band. The boundary faces carry no dispersive flux for any component (below). A deck whose layers all use the Constant model keeps the flux above, unchanged.

**Boundary faces (Danckwerts).** No dispersive or conductive flux crosses the two boundary faces of the bed: the flux through a boundary face is the convective one alone, evaluated with the boundary value. At an **inlet** the component flux is therefore exactly $u\thinspace C\thinspace y_{i,in}$ and the enthalpy flux $\rho\thinspace c_p\thinspace u\thinspace T_{in}$, the amounts the stream logs, the [performance metrics](performance-metrics.md) and the [cyclic-steady-state](cyclic-steady-state.md) mass balance record; this is the finite-volume form of the Danckwerts inlet condition $u\thinspace C\thinspace y_{in} = u\thinspace C\thinspace y(0^+) - \varepsilon_b D_{ax} C\thinspace \partial y/\partial z\rvert_{0^+}$, and the first cell's composition can differ from the feed's. At an **outlet** or a **closed** end the ghost cell mirrors the first cell (zero gradient), so there was no flux to drop. The species ghost cell holds the boundary composition itself; the temperature ghost cell is set so that the mean of the ghost and the first cell, the face temperature, is the boundary temperature, and the energy balance takes that face temperature as the upstream value of an inlet face.

### Momentum: Darcy and Ergun as face residuals

For a face between cells $n$ and $n+1$, the two half cells act in series. Each half cell has its own viscous resistance $\mu\thinspace \Delta z/2K$ and, for Ergun, inertial resistance $\beta\rho\thinspace \Delta z/2$. The residual of each face (`UpdateVelocity`):

- **Darcy faces** (Kozeny–Carman or Blake–Kozeny, no inertial term) use the explicit residual $u - \Delta P / A = 0$.
- **Ergun faces in the bed are implicit.** The root of the quadratic $\Delta P = A u + B\lvert u\rvert u$ changes as a square root near zero flow. Thus the face does not use the root. It uses the residual below.

$$
r_u = u - \frac{\Delta P - B\thinspace \lvert u\rvert\thinspace u}{A} = 0
$$

The residual is smooth through flow reversal and linear in the pressures. Its slope in $u$ is 1 or more. Its solution is exactly the Ergun root. Two boundary faces of an Ergun layer are different:

- **The boundary face of a pressure or closed boundary condition** (Ergun) uses the explicit Ergun root of the boundary pressure drop. At a step switch, the velocity of that face can jump. The slope of the implicit residual then changes by an order of magnitude, and the IDA corrector (whose Jacobian is from before the jump) does not converge. The explicit root is linear in $u$, and it depends only on the pressure of the first cell, which is continuous across the switch.
- **The boundary face of a flow boundary** (Ergun) solves the scalar face problem for $u^\*$ in the residual, with a bracketed root find (Brent's method, `boundary_conditions.cpp`). It imposes $r_u = u - u^\*$ and $r_P = P_{ghost} - P_{ghost}(u^\*)$. The Jacobian block of the two unknowns is the identity.

With these residuals, Ergun decks go across step switches as well as Darcy decks. The [Momentum Balance](momentum-balance.md) page gives the details, which include void regions and flow boundaries.

### Advection schemes

The engine must reconstruct the mole fraction at a face, $y_{i,n+1/2}$, from the cell values. It has four schemes (`settings.advection_scheme`). A scheme changes only this face value. It does not change the conserved cell values. Thus each scheme conserves the total mass of each species.

- **Upwind** (`AdvectionScheme::Upwind`): the face takes the value of the upstream cell. First order, monotone and robust; it smears sharp fronts over a few cells, so it needs many cells (below). It was the default up to engine 0.4, and a deck saved before the setting existed (`Solver_Settings` version 1) still runs with it.
- **WENO** (`AdvectionScheme::WENO`; the default up to engine 0.27): the third-order WENO scheme of Jiang and Shu (two stencils, $k = 2$) used by Haghpanah et al. (2013) and Yancy-Caballero et al. (2020). For flow in the $+z$ direction it blends the central interpolation $\tfrac12(y_n+y_{n+1})$ and the upwind extrapolation $\tfrac32 y_n - \tfrac12 y_{n-1}$ with linear weights 2/3 and 1/3, $y_{n+1/2} = \dfrac{\alpha_0\thinspace\tfrac12(y_n+y_{n+1}) + \alpha_1\thinspace(\tfrac32 y_n - \tfrac12 y_{n-1})}{\alpha_0+\alpha_1}$, $\alpha_0 = \dfrac{2/3}{(\beta_0+\varepsilon)^2}$, $\alpha_1 = \dfrac{1/3}{(\beta_1+\varepsilon)^2}$, with smoothness indicators $\beta_0 = (y_{n+1}-y_n)^2$, $\beta_1 = (y_n-y_{n-1})^2$ and $\varepsilon = 10^{-12}$ (the reference codes write $(\Delta y + 10^{-10})^4$, which is the same away from flat profiles). With the linear weights this is the third-order upwind-biased reconstruction $-\tfrac16 y_{n-1} + \tfrac56 y_n + \tfrac13 y_{n+1}$; near a front the weight shifts to the smoother stencil. On a non-uniform grid (layers of different cell size) both candidates are the linear interpolation or extrapolation in $z$, and $\beta$ is the slope times the cell width.
- **van Leer** (`AdvectionScheme::VanLeer`): a limited second-order reconstruction $y_{n+1/2} = y_n + \tfrac12\thinspace \phi(r)\thinspace (y_{n+1}-y_n)$ with $r = (y_n - y_{n-1})/(y_{n+1}-y_n)$ and the van Leer limiter $\phi(r) = (r + \lvert r\rvert)/(1 + \lvert r\rvert)$. The ratio is evaluated as $r = ab/(b^2 + \delta)$ with $a = y_n - y_{n-1}$, $b = y_{n+1} - y_n$ and $\delta = 10^{-12}$, which is the same for $y$ and $1-y$ and goes smoothly to zero on a flat profile. $\sqrt{\delta} = 10^{-6}$ is a hundred times the absolute tolerance of a mole fraction ($10^{-8}$): the limiter has a kink at $r = 0$, and differences below the tolerance must not switch it. *Changed in 0.19:* $\delta$ was $10^{-24}$, so the limiter switched on differences down to $10^{-12}$. Trace components (a 1 ppm product, the reactant slip behind a fast reaction front) toggled it between Newton iterations: a reverse-flow catalytic combustor took 730 Newton convergence failures in 6 cycles, against 6 now and 3 under Upwind. Profiles whose differences are $10^{-5}$ or more see $r$ change by 1 % at most.
- **WENO, scaled ε** (`AdvectionScheme::WENOScaled`, `"weno_scaled"`, the default): WENO with an $\varepsilon$ relative to the scale of the stencil, $\varepsilon = 10^{-12} + 0.03\thinspace s^2$ with $s = \min(\max y,\ 1 - \min y)$ over the three cells (the distance from the nearer bound of [0, 1], so that $y$ and $1-y$ get the same weights). Where a profile changes by less than about $\sqrt{0.03}\thinspace s \approx 0.17\thinspace s$ per cell the weights stay near the linear ones, the dissipative third-order upwind-biased reconstruction; a steeper front gets the nonlinear weights as in WENO. It was made for **steep reaction fronts**. There WENO and van Leer leave a train of ripples on the products behind the front, and the integrator resolves them with steps of about $\Delta z/(4u)$, up to its step limit ("too much work"). The cause is a linear instability of the steady front. Behind its steepest part the reactant decays exponentially (by a factor $q$ per cell, so $r = 1/q$ at every face) and the product is $c - y_A$; both schemes depend on cell differences only, so the two components get the same weights at each face. Linearised about that profile, a face value is $w_u y_{n-1} + w_c y_n + w_d y_{n+1}$, and a Fourier mode $e^{ik\theta}$ of the semi-discrete advection grows at the rate $(u/\Delta z)(1-\cos\theta)(2w_d - 1 - 2w_u\cos\theta)$, which is positive for some $\theta$ exactly when $w_d + \lvert w_u\rvert > 1/2$. At $r = 3$ van Leer has $w_d + \lvert w_u\rvert = 0.62$ and WENO 0.52 (its nonlinear weights give the central stencil nearly all the weight), against 0 for Upwind and $1/2$ for the linear third-order weights, which damp every mode but the longest. The reactant is damped by its own sink; the product has none, so its perturbations grow into a limit cycle with a period of a few $\Delta z/u$. No limiter cures this on its own: a TVD limiter with $\phi(r) > 1$ for some $r > 1$ has $w_d > 1/2$ at large $r$, and van Leer capped at $\phi \le 1$ is only at the margin (13 times Upwind's steps on the reproducer). Axial dispersion damps the ripples, and so does WENOScaled, whose weights stay near the linear ones on the front's shoulder ($w_d + \lvert w_u\rvert \approx 0.495$). On the reaction-front reproducer of the tests (30 cells, first-order A → B, Damköhler number 30) WENOScaled takes 2.2 times the steps of Upwind, against 66 times for WENO and 43 for van Leer, and it runs the reverse-flow combustor `Fernandez2015_RFR_Dry` on 32, 64 and 128 cells, where WENO and van Leer stall. The price is a small overshoot at a front that is not steep relative to its scale: 0.016 on a step from 0.2 to 0.5 (5 % of the jump), against $2\times10^{-7}$ for WENO; the face bound below still keeps every face inside [0, 1]. Its order on a smooth solution is 2, like WENO's, but the interior reconstruction is not third order on the grids of the tests (the weights stay near linear, so the error is that of the linear scheme). The temperature uses the plain WENO reconstruction. *New in 0.19.* It is the default. *Changed in 0.28:* the default was WENO. The reason is the [grid study](#grid-study-weno_scaled-against-weno) below: the two schemes have the same limit, and WENOScaled has the smaller error in most KPIs and takes fewer steps. A deck that stores a scheme keeps it. A deck file of format 2 that leaves the scheme out stays a WENO run ([Deck File Format](deck-file-format.md#format-versions-and-migrations)). To get the results of an earlier engine, set `settings.advection_scheme` to `weno`.

**Boundaries.** The ghost cell holds a value *at* the bed-end face, not at a cell centre: the inlet composition (Dirichlet), or a copy of the end cell at an outlet. For the higher-order schemes the two bed-end faces therefore take the upwind value, exactly as Upwind does, so the convective flux through a bed end is the stream's own composition times its flow and equals the stream integral the KPIs and the cycle mass balance are built from. In WENO the first interior face next to an inlet extrapolates from that face value, half a cell away: $2y_1 - y_0$ with $\beta_1 = \left(2(y_1-y_0)\right)^2$, as in the reference implementations; van Leer doubles the upwind slope in $r$ there in the same way. A void region is a well-mixed tank, so both schemes treat it in the same way (its faces are upwind and its value sits on the face of the next cell). The reconstructed face value is bounded to $[\min(0, y_n, y_{n+1}),\ \max(1, y_n, y_{n+1})]$, the physical range widened to the two cells that share the face, so an overshoot cannot inject a negative or super-unity composition: WENO's upwind extrapolation overshoots where a cell is a local extremum (the cells 0.45, 0, 1 give a face value of $-0.17$), while the van Leer face lies between its two cells and is never changed. For cells inside [0, 1] this is the plain [0, 1] clamp. It is widened because a component absent from the feed and the bed holds only round-off around zero (and a pure one round-off around one): clamped to [0, 1], the face of a cell marginally below zero was zero, with a zero derivative, so negative round-off could not be carried out of the bed while positive round-off was, the absent component drifted to a few percent of its absolute tolerance, and the face switching between clamped and free during the Newton iteration made it fail to converge. WENO then took 25 to 80 times longer than Upwind on such decks (van Leer 4 to 15 times), nearly all of it in steps retried after Newton convergence failures; with the widened bound it takes the same steps as Upwind. A face value between the two cells it separates is not an overshoot, so allowing it keeps round-off behaving as under Upwind. The faces that take the upwind value (the bed ends and the faces of void cells) are not bounded at all, exactly as under Upwind: a bed-end face is not rescaled (below), so clamping it would make the outlet face of a cell holding, say, $y_{N_2} = 1 + 10^{-9}$ sum to one instead of to the cell's sum, and that cell's departure of the sum would no longer be carried out of the bed. Every face is single-valued, so each species is conserved whatever the scheme.

**Face temperature.** The energy balance's convective face temperature is reconstructed with the same scheme, the same stencils and the same upwind faces (bed ends, void cells) as the mole fractions, so the temperature has the scheme's order of accuracy too. Two details differ. The temperature ghost cell does not hold the face value, so wherever a mole-fraction reconstruction reads the ghost (the upstream value of a bed-end face, and the far cell of the first interior face) the temperature reads the face temperature, the mean of the ghost and the first cell, which is the boundary temperature at an inlet. The face temperature is not bounded. And the reconstruction acts on $T/T_c$, with $T_c$ the upwind cell's temperature, scaled back afterwards: WENO's $\varepsilon$ and van Leer's $\delta$ are absolute and sized for mole fractions, and on kelvin they would let noise-level differences of a nearly flat temperature profile switch the weights. The energy balance is written in advective form, $\rho c_p\thinspace \bar u\thinspace (T_{n+1/2} - T_{n-1/2})$ with the cell's own $\rho c_p$ and mean face velocity, so the face value enters it as a difference, as before. Before this was introduced (see the changelog) the face temperature was always the upwind value, whatever the scheme, which kept the temperature first order (see the order of accuracy below).

**Sum of the face mole fractions.** Every species and the total have their own balance, so nothing in the equations pulls the cell sum $\sum_i y_i$ back to one; the species fluxes must add up to the flux the total balance carries. Upwind faces sum to the upwind cell's sum, so a departure of the cell sum (at the level of the solver tolerance) is simply carried along and out of the bed. The nonlinear reconstructions, built component by component, do not keep that sum, and worse, linearised about a steep front they weight the downwind cell, so a departure of the cell sum grows instead of being carried: before this was handled, van Leer drove the cell sum to 90 in a CO2/N2 breakthrough on 13X. The interior faces of WENO and van Leer are therefore rescaled so that their mole fractions sum to the upwind cell's sum (blended through zero flow like the upwind value), and the bed-end faces take the upwind cell's values unclamped, so every face sums to its upwind cell's sum. Summing the species balances of a cell and subtracting its sum $\Sigma_n$ times the total balance gives $\varepsilon_t \Delta z\, \mathrm{d}\Sigma_n/\mathrm{d}t = -(\Sigma_e - \Sigma_n) F_e + (\Sigma_w - \Sigma_n) F_w + \dots$, with $\Sigma_e$, $\Sigma_w$ the sums of the face mole fractions and $F$ the face fluxes: with upwind sums the departure of $\Sigma$ is carried from cell to cell and out of the bed. The sum then behaves exactly as under upwinding while each component keeps its high-order profile; each face stays single-valued, so each species is still conserved. This couples every mole fraction across the stencil, which widens the Jacobian band (below).

**Smoothed upwinding at zero flow.** A hard switch of the upwind cell when $u$ changes sign makes the residual discontinuous, and Newton iterations chatter when a face sits at zero flow (a closed bed end, a bed that has just reached the boundary pressure). The face value therefore blends the two candidates with the weight $w = \tfrac12\left(1 + \tanh(u/u_s)\right)$, $u_s = 10^{-6}$ m/s. For $\lvert u\rvert > 20\thinspace u_s$ this is exactly the hard upwind choice. Flow boundaries also blend their inlet composition and temperature with the end cell's as the boundary flow $F$ passes through zero, but with a different weight, $w = \tanh\left((F/F_s)^2\right)$ with $F_s = C_f A_c u_s$, which does not depend on the direction of the flow (see [Boundary Conditions](boundary-conditions.md#inlet-composition-and-temperature)).

**Choosing the scheme and the number of cells.** A grid study of every example deck (each run on 10 to 160 cells per layer, Richardson extrapolation from the three finest grids) found that recovery within 0.1 percentage point of its grid-converged value needs 200-600 or more upwind cells on the cyclic decks (Perez2019 A-E 200 to over 1000, Nguyen2023 170-340, Ward2024 360, Ferre2026 610), but 25-110 WENO cells (Perez2019 23-65, Nguyen2023 40-76, Ward2024 94, Ferre2026 110). A WENO run costs about 1.5 times an upwind run on the same grid (more steps and a wider Jacobian band), so at equal accuracy WENO is 3-10 times cheaper; that is why the default is a WENO scheme. The numbers of this paragraph are those of plain WENO. The default `weno_scaled` has a smaller recovery error than WENO on the same grid on 19 of 20 decks ([grid study](#grid-study-weno_scaled-against-weno)). Fronts of a strongly adsorbed component converge on 20-40 cells under every scheme, while the front of a weakly adsorbed one (H<sub>2</sub> or CH<sub>4</sub> in a 1.2 m column) needs 100-190 WENO cells. The example decks run `weno_scaled` on the grid-converged counts of WENO: 80 cells for the 0.3 m VSA columns (Perez2019, Nguyen2023, Vysyaraju2024), 100 for Ward2024 and Arora2021 PVSA, 120 for Ferre2026, 160 for Arora2021 PSA (its 7 % net O<sub>2</sub> recovery is very grid-sensitive) and for the Casas2012 and Streb2021 breakthroughs; the short breakthrough columns (Nguyen2022, Ward2022) and the illustrative TSA are converged on their 30-60 cells. Upwind remains the scheme of choice where a first-order reference is wanted (a tanks-in-series model, an analytic solution with the upwind numerical dispersion), and van Leer is slightly more accurate per cell than WENO at the same cost. Three caveats: WENO is not strictly monotone, so cell mole fractions and loadings can undershoot zero (or overshoot one) by up to a few times the absolute tolerance of 10⁻⁸ (−4×10⁻⁸ in a `Perez2019_A` run) where upwind stays at round-off; its smoothness weights use an absolute $\varepsilon$, so they depend on the scale of the profile and two identical components fed in different amounts drift from their feed ratio by about 10⁻⁵ (upwind keeps it to round-off); and sharper fronts make the approach to [cyclic steady state](cyclic-steady-state.md) slower on decks whose CO<sub>2</sub> inventory settles slowly (light-product pressurisation cycles), which a feed-loaded start offsets (the Nguyen2023 decks start from one; the Perez2019 decks start from N₂, as the experiments did, and take up to 1015 cycles). Whatever the scheme, check a result by re-running it on twice the cells.

The deck stores the scheme as a solver setting (`"Advection_Scheme"` in `Solver_Settings`: 0 = Upwind, 1 = WENO, 2 = van Leer, 3 = WENO with scaled ε). The C++ field is `IDASettings::advection_scheme_`. The registry parameter is `settings.advection_scheme`, with the choices `upwind`, `weno`, `van_leer` and `weno_scaled` (or their numbers).

**Order of accuracy.** The method of manufactured solutions measures the order of the whole discretisation with every term active at once: a smooth, time-dependent solution for $P$, $y$, $u$, $q$ (and $T$) is substituted into the continuous equations, the remainder is added to the residuals as a source through a verification-only hook (`ModelOptions::manufactured_sources`, `adsim/equations/manufactured_sources.h`: not serialised, not reachable from a deck, Python or the web, and with no source set the results are bit-identical), and the discrete solution is compared with the chosen one on 20 to 160 cells ([verification](verification.md#test_manufactured_solutionscpp)). Isothermally, with dispersion, LDF kinetics on a Langmuir isotherm and Darcy flow, every field converges at order 1 with Upwind and order 2 with WENO and van Leer: the central dispersion, pressure and Darcy terms and the cell-centre sampling are second order, so WENO's third-order interior reconstruction shows only on coarse grids (interior error order 2.5 to 2.8 there). The bed-end faces take the upwind value in every scheme, which is first order wherever the profile has a slope at the bed end (as at the outlet of a breakthrough, where it caps the outlet-curve order at 1); with the zero end gradients the Danckwerts conditions impose on a dispersed profile it is second order. With the energy balance on, the temperature converges at the same orders (1 with Upwind; 2.0 to 2.25 with WENO and 1.95 to 2.03 with van Leer on 20 to 160 cells, still 2.0 from 320 to 640 cells), and the other fields keep their isothermal orders. When the face temperature was always the upwind value it converged at first order for every scheme, and on fine grids that error pulled the other fields of WENO and van Leer towards first order too. On a non-uniform grid (two layers whose cells differ in width by a factor of two) the cell fields keep these orders, in the maximum norm too; only the velocity of the interface face, set by a two-point pressure gradient at a face that is not midway between the cell centres, is first order at that one face.

#### Grid study: `weno_scaled` against WENO

This section compares `settings.advection_scheme` = `weno_scaled` with `weno` on 21 cyclic example decks, on six breakthrough decks and on the paper tests. The study ran before the change of the default, when `weno` was the default and the scheme of the decks. It is the reason for the change.

**Method.** `scripts/verification/advection_scheme_study.py` runs the decks and writes the tables. *New in 0.27.*

- *Decks.* All the `Perez2019_*` decks and the decks of the step-start study. The others are one or two decks of each other family: VSA (`Haghpanah2013_PL003`, `WardPini2022_13X_PL003`, `Nguyen2023_Exp_VI`, `Ward2024`), PSA and PVSA with a light product (`Vysyaraju2024_PSA_exp1`, `Ferre2026_NaYF`, `Arora2021_LiLSX_PVSA`), direct air capture (`Illustrative_DAC_TVSA_Degradation`, `Illustrative_Humid_DAC_TVSA`) and a reverse-flow reactor (`Fernandez2015_RFR_Dry`, which ships with `weno_scaled`).
- *Grids.* Four or five grids for each deck. Each grid has twice the cells of the one before it.
- *KPIs at CSS.* The state tolerance of the decks (2×10⁻⁵) leaves a KPI error of up to about 10⁻⁴ on a deck that goes slowly to CSS. This is as large as the difference between the schemes. Thus each run continues with a state tolerance of 2×10⁻⁷ and acceleration. The script uses Newton-Krylov acceleration, for a maximum of 400 cycles. Seven slow decks ran in this way. The other decks ran with Anderson acceleration and a maximum of 60 cycles, which was sufficient. The largest state change that remains is 2×10⁻⁶, but it is 10⁻⁵ on `Vysyaraju2024_PSA_exp1`.
- *Reference.* Each scheme has its own reference: the Richardson extrapolation of its three finest grids. The two references are independent. Their difference is a check of the errors.
- *Cost at equal error.* The cost of one cycle at CSS, at the grid on which each scheme has the smaller of the two errors on the deck's own grid. Steps × cells is the measure of the work, because the cost of a step is proportional to the number of cells.

**Recovery and cost of one cycle at CSS.** Each pair is WENO / `weno_scaled`. The number in bold is the deck's own grid. The error, the steps and the failures are on that grid. A dash in the order column means that the three grids give no order between 0.5 and 4; the extrapolation then uses order 1.

| Deck | Cells (range) | Order | Error of the recovery | Difference of the references | Steps | Error-test failures | Steps at equal error | Steps × cells at equal error |
|---|---|---|---|---|---|---|---|---|
| `Illustrative_TSA_13X` | **30** (15–240) | 2.6 / – | 5.6×10⁻⁴ / 4.3×10⁻⁴ | 7.7×10⁻⁶ | 2050 / 1885 (−8 %) | 44 / 32 | 0.87 | 0.76 |
| `Illustrative_DAC_TVSA_Degradation` | **10** (10–80) | 1.4 / 1.4 | 1.7×10⁻² / 1.6×10⁻² | 1.4×10⁻⁴ | 2346 / 2295 (−2 %) | 48 / 38 | 0.96 | 0.92 |
| `Haghpanah2013_Fig5Benchmark` | **10** (10–160) | 2.8 / 3.1 | 6.8×10⁻³ / 5.6×10⁻³ | 3.2×10⁻⁷ | 1772 / 1650 (−7 %) | 26 / 17 | 0.91 | 0.83 |
| `WardPini2022_13X_PL003` | **10** (10–80) | 2.1 / 2.6 | 1.6×10⁻² / 1.5×10⁻² | 5.6×10⁻⁵ | 1657 / 1554 (−6 %) | 29 / 15 | 0.92 | 0.87 |
| `Illustrative_Humid_DAC_TVSA` | **20** (10–80) | 2.0 / 2.1 | 3.3×10⁻⁴ / 2.9×10⁻⁴ | 9.1×10⁻⁷ | 2205 / 2002 (−9 %) | 36 / 19 | 0.89 | 0.82 |
| `Perez2019_A` | **80** (20–320) | 2.4 / 3.0 | 1.7×10⁻⁴ / 1.0×10⁻⁴ | 1.1×10⁻⁷ | 3196 / 2025 (−37 %) | 178 / 20 | 0.61 | 0.49 |
| `Nguyen2023_Exp_I` | **80** (20–320) | 1.7 / 2.0 | 3.6×10⁻⁴ / 2.0×10⁻⁴ | 4.7×10⁻⁶ | 3078 / 2535 (−18 %) | 17 / 20 | 0.76 | 0.54 |
| `Nguyen2023_Exp_VI` | **80** (20–320) | 1.9 / 2.1 | 2.3×10⁻⁴ / 1.5×10⁻⁴ | 2.8×10⁻⁶ | 1855 / 1778 (−4 %) | 25 / 29 | 0.91 | 0.71 |
| `Perez2019_CaseStudy_Base` | **80** (20–320) | 2.2 / 2.3 | 2.2×10⁻⁴ / 2.0×10⁻⁴ | 5.6×10⁻⁷ | 3279 / 1973 (−40 %) | 172 / 21 | 0.60 | 0.57 |
| `Perez2019_CaseStudy_Base_LPP` | **80** (20–320) | 2.3 / 2.4 | 5.6×10⁻⁴ / 4.0×10⁻⁴ | 1.2×10⁻⁶ | 1992 / 1959 (−2 %) | 44 / 39 | 0.97 | 0.84 |
| `Perez2019_C1` | **80** (20–320) | 3.0 / – | 5.6×10⁻⁴ / 2.2×10⁻⁵ | 1.2×10⁻⁵ | 1844 / 1137 (−38 %) | 118 / 8 | 0.51 | 0.18 |
| `Perez2019_B` | **80** (20–320) | 2.6 / 3.6 | 2.9×10⁻⁴ / 7.4×10⁻⁵ | 4.6×10⁻⁷ | 2559 / 1626 (−36 %) | 170 / 34 | 0.56 | 0.33 |
| `Perez2019_D1` | **80** (20–320) | 2.5 / – | 1.2×10⁻⁴ / 2.3×10⁻⁵ | 1.2×10⁻⁶ | 1564 / 1534 (−2 %) | 33 / 29 | 0.92 | 0.47 |
| `Perez2019_E` | **80** (20–320) | – / 1.2 | 5.1×10⁻⁵ / 4.9×10⁻⁵ | 9.1×10⁻⁶ | 1382 / 1369 (−1 %) | 17 / 21 | 0.91 | 0.37 |
| `Haghpanah2013_PL003` | **30** (15–120) | 2.0 / 2.4 | 6.5×10⁻⁴ / 3.2×10⁻⁴ | 1.2×10⁻⁵ | 2252 / 1866 (−17 %) | 102 / 33 | 0.75 | 0.53 |
| `Vysyaraju2024_PSA_exp1` | **80** (20–320) | 0.9 / 0.9 | 3.8×10⁻³ / 3.8×10⁻³ | 3.3×10⁻⁵ | 3375 / 3272 (−3 %) | 28 / 19 | 0.96 | 0.94 |
| `Ward2024` | **100** (25–400) | 1.1 / 1.3 | 7.9×10⁻⁴ / 6.6×10⁻⁴ | 1.6×10⁻⁵ | 3203 / 3071 (−4 %) | 64 / 50 | 0.90 | 0.77 |
| `Ferre2026_NaYF` | **120** (30–240) | 1.1 / 1.1 | 1.1×10⁻³ / 9.7×10⁻⁴ | 4.3×10⁻⁵ | 5233 / 4810 (−8 %) | 135 / 140 | 0.84 | 0.74 |
| `Arora2021_LiLSX_PVSA` | **100** (25–200) | 1.7 / 1.7 | 3.1×10⁻³ / 2.9×10⁻³ | 2.1×10⁻⁶ | 4294 / 3935 (−8 %) | 29 / 70 | 0.91 | 0.87 |
| `Perez2019_F` | **80** (20–320) | – / 1.4 | 9.2×10⁻⁶ / 7.9×10⁻⁵ | 6.2×10⁻⁶ | 1214 / 1247 (+3 %) | 19 / 11 | – | – |

- The recovery is that of CO<sub>2</sub>, of O<sub>2</sub> for `Arora2021_LiLSX_PVSA` and of He for `Vysyaraju2024_PSA_exp1`. The script adds the KPI tracking for `Ferre2026_NaYF` and `Vysyaraju2024_PSA_exp1`, which track none.
- *Same limit.* The two references differ by 1.4×10⁻⁴ or less, which is much less than the grid error on the deck's own grid. Thus the two schemes converge to the same result. On `Perez2019_C1` and `Perez2019_F` the difference of the references is more than half of the smaller error. There the ratio of the errors is only approximate.
- *Smaller error.* `weno_scaled` has the smaller recovery error on 19 of the 20 decks. The geometric mean of the ratio is 0.67. The gain is large on `Perez2019_B`, `C1` and `D1`, and less than 20 % on ten decks. The exception is `Perez2019_F` (8×10⁻⁵ against 9×10⁻⁶).
- *Other KPIs.* The table has 20 of the 72 KPIs of these decks. For all of them, `weno_scaled` has the smaller error in 57, the larger error in 12, and in 3 both errors are less than 10⁻⁵. Seven of the 12 are purities. The largest increase of a purity error is 2×10⁻⁴ (`Arora2021_LiLSX_PVSA`, 3.0×10⁻³ to 3.2×10⁻³).
- *Fewer steps.* The number of steps changes by −40 % to +3 %, with a geometric mean of −14 %. On the four decks with −36 to −40 %, WENO has 118 to 178 error-test failures in each cycle, and `weno_scaled` has 8 to 34. The gain does not go away on finer grids (−37 to −45 % on 160 and 320 cells).
- *Cycles to CSS.* With the deck's own CSS rule, the two schemes stop within two cycles of each other in 48 of the 50 pairs of runs. The other two are `Perez2019_E` (7 cycles of 429) and `Perez2019_F` on 20 cells. The largest difference is 22 cycles of 895 (`Perez2019_F`).
- *Bounds.* No cell mole fraction goes out of [0, 1] by more than about 10⁻⁶ with either scheme.

**Reaction front.** WENO does not complete `Fernandez2015_RFR_Dry`. It stops with "too much work" in cycle 2 on 32 and on 64 cells. Its run on 128 cells did not finish, because the machine had no more memory. `weno_scaled` reaches CSS after 71, 72 and 70 cycles on 32, 64 and 128 cells. Its observed order is 1.6. On the deck's own 64 cells, the error of the methane conversion is 1×10⁻⁵ (limit 0.99878), and the error of the peak temperature is 8.6 K (limit 879.7 K).

**CPU time.** The first ten cycles on the deck's own grid: medians of five runs that alternate between the schemes, on a shared 4-core machine with no other work from this study.

| Deck | Steps | Residual evaluations | CPU time [s] | Spread of the CPU time |
|---|---|---|---|---|
| `Illustrative_TSA_13X` | 18706 / 18392 (−2 %) | 58374 / 59265 (+2 %) | 1.85 / 1.87 (+1 %) | 7 % / 2 % |
| `Illustrative_DAC_TVSA_Degradation` | 23075 / 22497 (−3 %) | 52744 / 53883 (+2 %) | 1.50 / 1.46 (−3 %) | 9 % / 4 % |
| `Haghpanah2013_Fig5Benchmark` | 18712 / 17747 (−5 %) | 38724 / 37537 (−3 %) | 0.82 / 0.80 (−2 %) | 1 % / 6 % |
| `WardPini2022_13X_PL003` | 14798 / 14277 (−4 %) | 30646 / 31094 (+1 %) | 0.72 / 0.71 (−2 %) | 26 % / 3 % |
| `Illustrative_Humid_DAC_TVSA` | 26710 / 23991 (−10 %) | 52988 / 46863 (−12 %) | 2.63 / 2.37 (−10 %) | 6 % / 18 % |
| `Perez2019_A` | 21945 / 16739 (−24 %) | 44395 / 35743 (−19 %) | 5.18 / 3.94 (−24 %) | 1 % / 1 % |
| `Nguyen2023_Exp_I` | 27509 / 25809 (−6 %) | 104403 / 106986 (+2 %) | 6.23 / 6.26 (0 %) | 1 % / 1 % |
| `Nguyen2023_Exp_VI` | 20407 / 19239 (−6 %) | 59231 / 55351 (−7 %) | 4.67 / 4.54 (−3 %) | 1 % / 4 % |
| `Perez2019_CaseStudy_Base` | 24938 / 16867 (−32 %) | 58738 / 40801 (−31 %) | 6.18 / 4.32 (−30 %) | 2 % / 4 % |
| `Perez2019_CaseStudy_Base_LPP` | 22778 / 22578 (−1 %) | 49037 / 45997 (−6 %) | 5.87 / 5.72 (−3 %) | 1 % / 13 % |
| `Perez2019_C1` | 13078 / 11052 (−15 %) | 27931 / 21313 (−24 %) | 3.45 / 2.83 (−18 %) | 1 % / 1 % |
| `Perez2019_B` | 17568 / 13623 (−22 %) | 36171 / 28292 (−22 %) | 4.32 / 3.36 (−22 %) | 1 % / 4 % |
| `Perez2019_D1` | 14362 / 14103 (−2 %) | 31720 / 29875 (−6 %) | 3.85 / 3.79 (−1 %) | 1 % / 1 % |
| `Perez2019_E` | 12509 / 12730 (+2 %) | 26357 / 26719 (+1 %) | 3.45 / 3.49 (+1 %) | 1 % / 2 % |
| `Haghpanah2013_PL003` | 18854 / 17852 (−5 %) | 37093 / 36695 (−1 %) | 1.73 / 1.66 (−4 %) | 1 % / 1 % |
| `Vysyaraju2024_PSA_exp1` | 35671 / 35264 (−1 %) | 97765 / 94832 (−3 %) | 5.73 / 5.63 (−2 %) | 0 % / 1 % |
| `Ward2024` | 29596 / 26597 (−10 %) | 75819 / 79360 (+5 %) | 7.01 / 6.87 (−2 %) | 11 % / 7 % |
| `Ferre2026_NaYF` | 52718 / 50703 (−4 %) | 158455 / 160721 (+1 %) | 16.18 / 16.36 (+1 %) | 5 % / 3 % |
| `Arora2021_LiLSX_PVSA` | 32130 / 30485 (−5 %) | 92257 / 72457 (−21 %) | 7.11 / 5.55 (−22 %) | 57 % / 44 % |
| `Perez2019_F` | 11881 / 11816 (−1 %) | 24915 / 23243 (−7 %) | 3.32 / 3.26 (−2 %) | 7 % / 1 % |

- The geometric mean of the CPU-time ratio is 0.92. The change is −18 to −30 % on `Perez2019_A`, `B`, `C1` and `CaseStudy_Base`, and −10 to +1 % on the other decks, but for `Arora2021_LiLSX_PVSA`. Its spread (44 to 57 %) is larger than its change (−22 %), so that value is only an indication.
- The gain in the first cycles is smaller than at CSS: on `Perez2019_A` it is 24 % of the steps here and 37 % at CSS.
- On some decks the steps decrease, but the residual evaluations do not (`Nguyen2023_Exp_I`, `Ward2024`). The time then does not decrease.
- Before this measurement, single runs one after the other gave differences of −45 to +63 % for the same decks. Do not compare the schemes with single runs on a shared machine.

**Breakthrough decks.** The outlet mole fractions on the deck's own grid, against the mean of the two schemes on four times the cells.

| Deck | RMS error (worst component) | Steps | Error-test failures |
|---|---|---|---|
| `Casas2012_Fig4_50_50_15bar_25C` | 2.2×10⁻³ / 2.1×10⁻³ | 4170 / 4281 | 15 / 9 |
| `Nguyen2022_Fig4` | 3.6×10⁻⁴ / 3.5×10⁻⁴ | 774 / 922 | 6 / 7 |
| `Nguyen2022_Fig4_100pct` | 4.9×10⁻⁴ / 4.7×10⁻⁴ | 995 / 1019 | 14 / 9 |
| `Ward2022_Q100ccm` | 2.3×10⁻³ / 2.1×10⁻³ | 1685 / 1665 | 8 / 7 |
| `Illustrative_DAC_Breakthrough` | 4.1×10⁻⁶ / 3.9×10⁻⁶ | 997 / 1058 | 68 / 70 |
| `Illustrative_Humid_DAC_Breakthrough` | 3.6×10⁻⁶ / 3.5×10⁻⁶ | 2314 / 1891 | 59 / 27 |

The errors are the same or a little smaller. The steps change by −18 % to +19 %, thus there is no gain in time on these decks. No outlet curve goes above the maximum of the reference by more than 10⁻⁷.

**Paper validation.** The paper tests ran on a local build that uses the scaled $\varepsilon$ in each WENO run. The stability maps of `Fernandez2015` did not run, because they use `weno_scaled` already.

- All the tests pass, and all the 677 metrics (122 cases) stay in their tolerances.
- The largest change of an error is 0.20 of its tolerance. It is an improvement: the CO<sub>2</sub> purity of `ZIF_PL010` (Ward and Pini 2022).
- Of the 515 metrics that have a tolerance, 204 go nearer to the reference, 298 go further from it, and 13 do not change. Thus the paper tests do not show that one scheme is more accurate. Their errors come from the model and the data, not from the grid.

**Other tests.** Four tests of the fast tier fail on that build. They examine the properties or the recorded values of the plain scheme:

- `ManufacturedSolutions.WenoOrder`: the interior order of $y$ is 1.6 to 1.9, and the test must have 2.3. The order with the bed ends stays at 2.1.
- `ManufacturedSolutions.NonUniformGridOrder`: the order of $T$ is 1.7, and the test must have 1.8.
- `ReactionFrontAdvection.LinearisedFaceIsAntiDissipativeOnTheSteadyFront`: it examines the defect of plain WENO that `weno_scaled` removes.
- `HumidDacTvsaHoldup.BothOffMatchesTheParityGolden`: recorded values of a WENO run, which move by up to 4×10⁻⁴ (relative).

**Limits of the study.**

- `Ferre2026_NaYF` and `Arora2021_LiLSX_PVSA` have no run on four times their cells, because it needs more than 8 GB of memory. The two Streb breakthrough decks were too slow on four times the cells and did not finish. The paper tests include them.
- The decks that need more than 150 cycles have no cold run on their finer grids, and no deck has one on more than twice its cells, but for `Illustrative_Humid_DAC_TVSA` (12 cycles for both schemes on 80 cells). Those grids start from the CSS of the coarser grid.
- The first run of `Illustrative_Humid_DAC_TVSA` on 80 cells with `weno_scaled` stopped with a Newton convergence failure, in an accelerated run from the state of the 40-cell grid. The same run with Newton-Krylov acceleration completed, and so did runs of the deck as shipped on 60, 80 and 100 cells.
- The integrator tolerance (10⁻⁶) is the same in all the runs. Its own effect on the recovery (about 5×10⁻⁵ on a [test cycle](#convergence-of-the-results)) is common to both schemes.

**Condensed water (hold-up or wall film).** The two example decks with condensed water run `weno_scaled`, as the other decks do. *Changed in 0.30* (they stored `weno`). All three schemes reach CSS at the same cycle on 20 cells:

| Deck (20 cells) | `weno` | `van_leer` | `weno_scaled` |
|---|---|---|---|
| `Illustrative_Humid_DAC_TVSA_Wall_Film` | CSS at cycle 12 | CSS at cycle 12 | CSS at cycle 12 |
| `Illustrative_Humid_DAC_TVSA_Holdup` | CSS at cycle 17 | CSS at cycle 17 | CSS at cycle 17 |

With `weno_scaled` the CSS cycle is the same on 40 and 60 cells, and with `settings.reltol` = 10⁻⁷. *Changed in 0.29.* Before, these decks could fail to reach CSS with `weno_scaled` and Upwind: the state test read the integrator noise of the dry bed as a change ([Cyclic Steady State](cyclic-steady-state.md#state-test), [issue #576](https://github.com/samaffleck/skarstrom/issues/576)).

The other illustrative temperature-swing decks, which have no condensed water, reach CSS at the same cycle with both schemes at 10⁻⁶, and with `weno_scaled` also at 0.99×10⁻⁶, 1.1×10⁻⁶ and 10⁻⁷.

**Result: `weno_scaled` is the default.** *Changed in 0.28.* The points for and against the change were:

- *For.* The two schemes have the same limit. `weno_scaled` has the smaller error in most KPIs, no cyclic deck takes significantly more time (CPU time −30 to +1 %), four Perez2019 decks take 36 to 40 % fewer steps at CSS, and it runs the reaction front on which WENO stops. One default for all decks is also simpler than a list of decks.
- *Against.* The gain is small on most decks: the median is 7.5 % fewer steps. A front that is not steep for its scale gets an overshoot of up to 5 % of the jump (above). The reconstruction is less accurate in the interior of a smooth profile.
- *What the change moves.* On most decks, KPIs move by less than their present grid error (`Perez2019_F` is an exception: 8×10⁻⁵ in recovery). The largest change is 1×10⁻³ (relative, `Perez2019_C1`, productivity) on the decks with 20 cells or more, and 2×10⁻³ on the 10-cell decks.
- *The alternative* was to set `weno_scaled` in `Perez2019_A`, `Perez2019_B`, `Perez2019_C1` and `Perez2019_CaseStudy_Base` only. These decks get nearly all the gain in time.

### Time integration: SUNDIALS IDA

After the discretisation, the model is a differential-algebraic system $F(t, \mathbf{y}, \dot{\mathbf{y}}) = 0$. **IDA** from SUNDIALS integrates it. IDA is a variable-order, variable-step **backward differentiation formula (BDF)** solver. At each step, IDA predicts the new state from a polynomial through the previous points. Then it corrects the prediction with a Newton iteration on the implicit BDF equations.

**Settings** (Solver → Solver Settings; `IDASettings`; registry path `settings.<name>`):

| Setting | Registry name | Default | Meaning |
|---|---|---|---|
| Max BDF order | `max_order` | 5 | highest order IDA can use (1–5) |
| Relative tolerance | `reltol` | 10⁻⁶ | one scalar for all unknowns |
| Initial step | `init_step` | 10⁻¹⁰ s | first step that IDA tries, and the first step after each restart |
| Min step | `min_step` | 10⁻¹⁵ s | IDA fails before it goes below this step |
| Max step | `max_step` | 0 = no limit | maximum internal step |
| Max nonlinear iterations / step | `max_nonlin_iters` | 15 | Newton iterations in one step attempt |
| Nonlinear convergence coef | `nonlin_conv_coef` | 0.1 | safety factor of the Newton convergence test (0 = the SUNDIALS default) |
| Max convergence failures | `max_conv_fails` | 200 | Newton failures permitted in one step |
| Max error-test failures | `max_err_test_fails` | 40 | local-error failures permitted in one step |
| Max number of steps | `max_num_steps` | 100 000 | IDA's limit of internal steps in one call |
| Max iterations per step | `max_iters_per_step` | 50 000 | one-step calls in one cycle step (0 = no limit) |

**Absolute tolerances.** The absolute tolerance is a vector with one value for each type of unknown. The code sets the values; they are in the last column of the [unknowns table](#spatial-discretisation-cell-centred-finite-volumes). A liquid deck (`fluid.phase = liquid`) scales the tolerance of each trace component: the mole fraction gets $s\thinspace x_{ref,i}$ and the loading $s\thinspace q^*(x_{ref,i})$. $s$ is `settings.trace_tolerance_factor` (default 10⁻⁴), and $x_{ref,i}$ is the largest inlet or initial mole fraction of the component, limited to $[10^{-30}, 10^{-8}]$ (`Equations::ScaleTraceTolerances`). `fluid.component_abstol[C]` overrides it. IDA accepts a step when the weighted norm of its local error estimate is less than 1. The weights are $1/(\text{rtol}\thinspace \lvert y\rvert + \text{atol})$.

**Differential and algebraic unknowns.** IDA must know which unknowns are differential and which are algebraic, for `IDACalcIC` and for the error test.

| Unknown | Type |
|---|---|
| pressure (ideal gas, liquid) | differential (`IDASettings::pressure_differential_`, on by default) |
| pressure (cubic equation of state) | algebraic |
| concentration (cubic equation of state) | differential |
| face velocities, ghost-cell values | algebraic |
| solid temperature in LTNE, the other temperatures, mole fractions, loadings, condensate | differential |

With `IDASettings::suppress_alg_` (on by default), IDA leaves the algebraic unknowns out of its local error test. Thus the jumps of the ghost cells and of the face velocities at a step switch do not fail the error test. `derived_concentration_`, `alias_lte_solid_temperature_`, `pressure_differential_`, `suppress_alg_` and `step_growth_threshold_` (see [The start of a cycle step](#the-start-of-a-cycle-step)) are transient C++ switches. A deck does not store them.

### Real gas: pressure-explicit residual and face roots

!!! note "New in 0.21"
    With a cubic equation of state (`fluid.equation_of_state`), new in 0.21.

With a cubic, the gas concentration $C$ is a differential unknown in each cell, and the pressure $P$ is algebraic. The overall balance has $\dot C/C$, not $\dot P$ ([Mass balance](mass-balance.md#real-gas-cubic-equation-of-state)). The `derived_concentration_` and `pressure_differential_` switches of `IDASettings` do not apply. The residual of the concentration row (`UpdateConcentration`) is

$$
r_C = \frac{P^{EOS}(T, 1/C, \hat y) - P}{R T}
$$

Because the pressure is algebraic, the integrator leaves it out of its error test (`suppress_alg_`), and the energy balance takes $\partial P/\partial t$ from the chain rule of the EOS instead of IDA's $\dot P$ ([Energy balance](energy-balance.md#real-gas-cubic-equation-of-state)). The residual is explicit in $C$: a cell needs no root of the cubic, and the Jacobian of $r_C$ is smooth through the whole vapour branch. Over $RT$ it is in mol m⁻³, the unit of $C$, and with $\Omega_a = \Omega_b = 0$ it is $C - P/(RT)$. `IDACalcIC` holds $C$, $T$ and $y$ and solves $P$ from it. A ghost cell's state is the boundary condition's mirror construct (its temperature $2T_{in} - T_1$ is below 0 K for a cold feed into a hot bed), and no balance reads its concentration, so a ghost cell takes the concentration of its boundary face, $C_g = C_f$.

The face concentration $C_f$ of the fluxes is the vapour root of the cubic at the face state: the largest real root $Z$ with $Z > B$, from Cardano's formula (one real root) or the trigonometric form (three), each polished by Newton steps. The root is never chosen by minimum Gibbs energy, which would jump to the liquid root at saturation and make the residual discontinuous. A state where the liquid root has the lower Gibbs energy is a metastable vapour; the run-health check SUPERSATURATION reports it, and a state with no vapour root.

The cell quantities of the real gas ($P^{EOS}$, $T\beta$, $c_p^R$, $h^R$, $\bar Z_i$, $\bar h_i^R$) and the face concentrations are computed once per residual evaluation from the unknowns, before the residuals (`UpdateRealGasFields`).

**Consistent initial conditions.** The initial conditions that you enter set the differential unknowns. They rarely satisfy the algebraic equations (the boundary conditions, the momentum balance, the equation of state). Before the first step, `IDACalcIC` in `IDA_YA_YDP_INIT` mode solves for the algebraic unknowns and the time derivatives of the differential unknowns, so that $F = 0$. The log records this corrected state at $t = 0$. If `IDACalcIC` fails, the run stops with *Initial condition calculation failed*. This almost always means that the initial conditions are far from the conditions of the first step (see [Running the Solver](solver-settings.md#troubleshooting-convergence)).

**Steps of a cycle.** For each cycle step, the solver (`CoupledSolver::IntegrateStep`) does these steps:

1. It sets the boundary conditions of the new step.
2. It restarts IDA with a new history and a new `IDACalcIC` (`SolverData::RestartForNewStep`). Thus the jump of the boundary conditions does not stay in the BDF history. If `IDACalcIC` fails, IDA continues from the end state of the previous step, with zero derivatives for the algebraic unknowns.
3. It sets the IDA stop time to the end of the step and integrates one internal step at a time (`IDA_ONE_STEP`). Thus IDA never steps over a step boundary.
4. If the step ends on a pressure (a step end condition), IDA's root finder stops the step when the bed-end pressure reaches the target.

**What the log keeps.**

- The in-memory log records each accepted IDA step. When one IDA step is longer than step time / `settings.max_log_points_per_step` (default 200), the solver adds points from IDA's interpolating polynomial. Thus each step has at least about 200 points. The first and the last point of each step are always in the log.
- `settings.thin_log` (off by default) keeps about one to two times `max_log_points_per_step` rows per step, plus the transient at the step start ([Running the Solver](solver-settings.md#thinning-the-result-log)).
- The profile CSV files are decimated to about `max_log_points_per_step` rows per step.
- The KPIs come from IDAS quadratures of the endpoint flows by default (`kpi_quadrature.h`, [Performance Metrics](performance-metrics.md)). The CSS check and the step integrals use each logged point.
- The log keeps only the last `settings.max_cycles_to_keep` cycles (default 1) of profiles and series. It always keeps the cycles that the CSS check reads. The KPIs and the CSS record of each cycle are always kept.

**Recovery from failures.** IDA can fail with a recoverable error: error-test failures, corrector (Newton) failures, a repeated residual error, a linear-solver setup or solve error, or too much work. Then the solver tries the step again, up to four times (`kMaxStepRetries`, `SolverData::PrepareStepRetry`):

- Before the first accepted IDA step, it restarts IDA at the same point with half the failed step as the initial step.
- After an error-test, corrector or residual failure at the minimum step, it restarts IDA from the last accepted point with a new history, zero algebraic derivatives and a new `IDACalcIC` (`RestartFromConsistentIC`). This removes the large derivative estimates that a sudden boundary switch can leave in the history.
- In the other cases, it continues from IDA's reduced step with a new failure budget.

The log gives each retry. After the fourth retry, the run fails with the IDA error and the unknown with the largest local error. The run-health check STEP_RETRIES counts the rejected attempts of each cycle ([Run Health](run-health.md)).

#### The start of a cycle step

A large part of the integrator steps of a cycle falls in the first second after a step switch. This section tells why, and which settings change it. Nothing here changes a default.

**Method.** `core/bench/bench_step_start.cpp` made the measurements. It runs a deck to CSS, then runs two more cycles from that state for each variant and reports the second one. With `--trace DIR` it writes one row for each attempted IDA step: the time, the step size, the BDF order, the result, and the unknown and the cell with the largest entry of the error test. The errors are differences from a run at a relative tolerance of 10⁻⁸. The wall times are medians of five runs of one cycle on a shared 4-core machine; they have a noise of 5–10 %, and the counters are exact.

| Deck | Steps per cycle | in the first 1 ms / 1 s of all cycle steps | Pressurisation, first 1 s | Error-test / Newton failures |
|---|---|---|---|---|
| `Haghpanah2013_Fig5Benchmark` | 1,793 | 149 / 900 | 556 | 25 / 20 |
| `Nguyen2023_Exp_I` | 2,764 | 165 / 714 | 410 | 21 / 20 |
| `Perez2019_A` | 3,182 | 165 / 1,560 | 1,120 | 186 / 19 |
| `Perez2019_D1` (connected steps) | 1,592 | 176 / 744 | 229 | 28 / 19 |
| `Illustrative_TSA_13X` | 2,090 | 154 / 407 | 172 | 43 / 26 |

**What limits the start.** The start has two phases:

- *The first millisecond.* The step grows from 10⁻¹⁰ s. The pressure limits it, first at the end that opens. IDA doubles the step 9 to 20 times without a break, then the error test takes over at about 5×10⁻⁸ to 10⁻⁴ s. This phase takes 25 to 56 steps in each cycle step, 5–11 % of the steps of a cycle. It has a larger share of the linear-solver setups, because a new step size needs a new iteration matrix: an `init_step` of 0 saves 9–34 % of the setups.
- *From 1 ms to 1 s.* In pressurisation, a mole fraction limits 84–96 % of the steps, in a cell that moves along the bed with the gas front. The BDF order is mostly 3 to 5.

The measurements separate the possible causes:

| Possible cause | Test | Result |
|---|---|---|
| Fast physics | cells × 2 and × 4; relative tolerance 10⁻⁵ to 10⁻⁷ | Main cause of the front phase. The front goes through most of the bed in the first second, and the integrator must follow the front through each cell. The first second of pressurisation takes 556 / 744 / 1,004 steps on 10 / 20 / 40 cells (`Haghpanah2013_Fig5Benchmark`), 655 / 1,071 / 1,474 on 40 / 80 / 160 (`Perez2019_A`) and 375 / 400 / 455 on 40 / 80 / 160 (`Nguyen2023_Exp_I`), but 159 / 151 / 146 on 30 / 60 / 120 (`Illustrative_TSA_13X`, no dependence on the grid). These runs start from cycle 12, not from CSS. A tolerance 10 times tighter takes 1.3 to 1.8 times the steps |
| IDA's step-growth rule | `step_growth_threshold_` | Large, in all phases. IDA keeps its step size until the error estimate permits a step twice as large. In the first second, 78–88 % of the pressurisation steps have the size of the step before, often with an error far below the limit. The rule costs 21–34 % of the steps of a cycle |
| WENO weights | `settings.advection_scheme` = `weno_scaled` | Large on `Perez2019_A` only: error-test failures 186 → 21 and steps −37 %. The nitrogen mole fraction limits the steps there, and the error estimate jumps as the front enters each cell. The other decks change by −4 to −12 % |
| The restart from 10⁻¹⁰ s | `settings.init_step`; the step size of the previous cycle | Small: +2 to −10 % of the steps |
| Newton tolerance | `settings.nonlin_conv_coef` = 0.01 | The Newton error adds noise to the error estimate. A tighter tolerance saves 8–23 % of the steps, but the wall time changes by −7 to +10 % because of the additional iterations |
| The smoothed upwind switch | $u_s$ = 10⁻⁴ and 10⁻³ m/s in place of 10⁻⁶ (local builds) | Not a cause: the steps per cycle change by −1 to +6 %, without a trend. A flow reversal at a face can still fail the error test: 3 of the 18 failures in the first second of pressurisation on `Haghpanah2013_Fig5Benchmark`, 6 of 91 on `Perez2019_A`, and 11 of 16 in the first second of evacuation on `Perez2019_D1` |

**Remedies.** Steps and wall time of one cycle at CSS, relative to the plain run:

| Variant | `Haghpanah2013_Fig5Benchmark` | `Nguyen2023_Exp_I` | `Perez2019_A` | `Perez2019_D1` | `Illustrative_TSA_13X` |
|---|---|---|---|---|---|
| `init_step` = 10⁻⁶ s | −6 / −9 % | −3 / −5 % | +1 / 0 % | −4 / −14 % | −7 / −17 % |
| `init_step` = 0 (IDA's estimate) | −6 / −10 % | −3 / −12 % | 0 / +3 % | −5 / −12 % | −10 / −18 % |
| 0.1 × the step size where the ramp of the same cycle step ended in the previous cycle | −5 / −8 % | −3 / −9 % | −1 / −3 % | −2 / −4 % | −9 / −16 % |
| 10⁻⁶ × the step time | −6 / −10 % | +2 / −3 % | +1 / −1 % | −4 / −5 % | −4 / −11 % |
| `step_growth_threshold_` = 1.5 | −21 / −9 % | −18 / −9 % | −17 / −3 % | −18 / −4 % | −26 / −19 % |
| `step_growth_threshold_` = 1.2 | −25 / −11 % | −28 / −19 % | −21 / +5 % | −21 / −5 % | −34 / −26 % |
| threshold 1.2 and `init_step` = 0 | −29 / −18 % | −30 / −25 % | −22 / 0 % | −27 / −11 % | −38 / −34 % |
| `weno_scaled` | −11 / −10 % | −12 / −9 % | −37 / −36 % | −4 / +3 % | −7 / −12 % |
| `weno_scaled` and threshold 1.2 | −33 / −14 % | −36 / −25 % | −57 / −45 % | −24 / +1 % | −34 / −26 % |

- **Accuracy.** With the same scheme, the largest error of a differential unknown at the end of the cycle (relative to the largest value of its field; fields below 10⁻⁶ everywhere are not included) is 4×10⁻⁷ to 2×10⁻⁶ for the plain runs and 4×10⁻⁷ to 1×10⁻⁵ for the variants. All purities and recoveries are within 1.5×10⁻⁶ of the reference. `weno_scaled` is a different discretisation: its KPIs differ from WENO by 7×10⁻⁵ to 3×10⁻⁴, and by 1.1×10⁻³ on the 10 cells of `Haghpanah2013_Fig5Benchmark`.
- **Error-test failures.** A lower threshold fails more error tests (`Perez2019_A`: 186 → 411 at 1.2), because it uses more of the permitted error. On that deck the failures use up the time that the fewer steps save.
- **A deck with a pulse at a step start.** `Vysyaraju2024_PSA_exp1` replays a short blowdown pulse, which a large first step can miss. After 25 cycles from its initial state, an `init_step` of 0, 10⁻⁶ or 10⁻³ s changes its steps by −3 to +1 %, and the error stays at that of the plain run (about 10⁻⁵). The threshold of 1.2 takes 24 % fewer steps, but its error is 5×10⁻⁵ against 1×10⁻⁵ for the plain run.
- **Not tested: a restart at a higher BDF order.** IDA has no public function for it. IDA raises the order at each of its first steps, so the low order is not what makes the ramp long.

**Recommendation.** The step sizes of the previous cycle give no more than IDA's own estimate, and they need stored state. Do not add them. Two changes are worth a decision, and each one moves results within the errors above:

1. A step-growth threshold between 1.2 and 1.5 as the default. It is the only remedy that saves steps on every deck, but on `Perez2019_A` it saves no time. The error can be larger (five times on `Vysyaraju2024_PSA_exp1`). [Full runs to CSS](#step-growth-threshold-full-runs-to-css) on all the example decks give 1.5 as the better value.
2. `weno_scaled` for decks such as `Perez2019_A`, where the error-test failures are many. This is a change of the discretisation, so it needed a [grid study](#grid-study-weno_scaled-against-weno). It is now the default scheme (*Changed in 0.28*).

An `init_step` of 0 is a smaller gain that you can use now. `IDASettings::step_growth_threshold_` is a transient C++ switch (0 = IDA's default of 2). A deck does not store it.

!!! note "New in 0.27"
    `IDASettings::step_growth_threshold_` and the `bench_step_start` tool.

#### Step-growth threshold: full runs to CSS

The section above measures one cycle at CSS on five decks. This section measures full runs, from the initial conditions to the CSS stop, on all 67 example decks. The variants are `step_growth_threshold_` = 1.2, 1.35 and 1.5, and 1.2 with `init_step` = 0. Nothing here changes a default.

**Method.** `core/bench/bench_css_sweep.cpp` runs one deck with one variant and writes the counters, the KPIs of each cycle and the end state. `core/bench/css_sweep_report.py` compares the runs.

- Each deck uses its own settings and its own CSS rule. The 25 decks with one cycle (breakthrough and single-cycle runs) run that cycle.
- The two Arora decks and `FiveStepProductPurge` have no CSS rule. They use the end-of-cycle state test here, with a maximum of 500 cycles.
- `Fernandez2015_RFR_Dry` and `Vysyaraju2024_PSA_exp1` stop at their own limit of 60 cycles before CSS. They ran again with a higher limit.
- The reference runs use a relative tolerance of 10⁻⁸ (10⁻⁹ for `Fernandez2015_RFR_Dry`, whose own tolerance is 10⁻⁷). They cover 20 decks: those with the largest differences, and some typical ones.

**Result.** All the runs completed, and no variant changed whether a deck reaches CSS. All 67 decks together:

| Relative to the plain run | 1.2 | 1.35 | 1.5 | 1.2 and `init_step` = 0 |
|---|---|---|---|---|
| Integrator steps (plain: 15.5 million) | −24 % | −22 % | −18 % | −27 % |
| Error-test failures (plain: 315,535) | × 3.0 | × 2.4 | × 2.1 | × 3.0 |
| Newton failures (plain: 129,392) | −6 % | −5 % | −2 % | −6 % |
| Residual evaluations | −11 % | −12 % | −11 % | −12 % |
| Linear-solver setups | +11 % | +9 % | +6 % | −15 % |
| Wall time, geometric mean of ten decks | −11 % | −9 % | −8 % | −16 % |
| Decks with a different number of cycles to CSS | 7 | 3 | 2 | 5 |

The wall times of the ten decks are medians of five runs, one run at a time, on a shared 4-core machine. The spread of the five runs is about 18 %, so the differences between the three thresholds are not significant. The three thresholds save the same number of residual evaluations. Thus the additional steps that a lower threshold saves do not become additional time: the rejected attempts and the setups use them up.

**Accuracy.**

- *Purity and recovery* change by 7×10⁻⁶ or less on all the decks and variants. This is less than the CSS tolerance (2×10⁻⁵).
- *Productivity* changes by 2×10⁻⁵ (relative) or less, with two exceptions. On `Arora2021_LiLSX_PSA` the change is 4×10⁻⁵ after 500 cycles. On `Fernandez2015_RFR_Dry` it is 7×10⁻⁴, but there the "product" is the 0.1 % of the methane that does not react, and the recovery changes by less than 10⁻⁶. The plain run of that deck is not more accurate: its error against the reference is 3×10⁻⁴.
- *Electrical energy* changes by 2×10⁻⁵ or less.
- *Thermal energy and cooling duty* change by up to 4×10⁻⁴ on the TSA and DAC decks. This is more than the solver tolerance. The error of the plain run against the reference is up to 3×10⁻⁴ (`Illustrative_Humid_DAC_TVSA`, cooling duty) and that of the variants is up to 5×10⁻⁴ (`Illustrative_TSA_13X`, thermal energy, where the plain run has 7×10⁻⁵). These KPIs are quadratures, and the error test does not include the quadratures (`IDASettings::quadrature_error_control_` is off).
- *End state.* The largest error of a differential unknown against the reference is 2×10⁻⁵ for the plain runs and 7×10⁻⁵ for the variants, both on `Vysyaraju2024_PSA_exp1` or `Fernandez2015_RFR_Dry`, for runs of the same number of cycles.

**Cycles to CSS.** Most changes are one cycle. The exception is `Vysyaraju2024_PSA_exp1` with a threshold of 1.2: 88 cycles in place of 73. The deck has a short blowdown pulse. With a threshold of 1.2, the integration error changes the end-of-cycle state by up to 4×10⁻⁵ from cycle to cycle, which is more than the CSS tolerance, so the necessary three consecutive cycles come late. The run then saves 9 % of the steps, not 25 %. The thresholds of 1.35 and 1.5 stop after 73 and 72 cycles.

**Paper validation.** The paper tests ran on a local build with each of the three thresholds as the default.

| | Plain | 1.2 | 1.35 | 1.5 |
|---|---|---|---|---|
| Tests that pass | 137 of 137 | 136 | 136 | 136 |
| Metrics within tolerance | 680 of 680 | 680 | 680 | 680 |
| Rejected attempts per step in the worst cycle of `Fernandez2015Test.RFR_Wet_Fig6b` | 0.19 | 0.30 | 0.30 | 0.26 |

- *Metrics.* The largest change of an error is 0.23 of its tolerance. It is on an error of 10⁻⁶ (`Dolat2025Test`, surface coverage at the start of hydrogenation). The other quantities move by 0.04 of their tolerance or less.
- *The test that fails* is the same one for the three thresholds. Its metric does not change (148.4 K), but the run gets a `STEP_RETRIES` [run-health](run-health.md) warning, and the test does not permit one. The warning compares the rejected attempts with the accepted steps (limit 0.25). At 1.2 the number of rejected attempts stays the same and the number of steps falls by 39 %, so the ratio increases without a less healthy run. No example deck gets this warning.
- *CSS stops.* The 28 runs of the Luberti 2026 tests stop up to 6 (1.2), 7 (1.35) and 9 (1.5) cycles earlier or later, of 23 to 64. Their KPIs stay within their tolerances.

**Recommendation.** If the default changes, use **1.5**. Do not use 1.2.

1. The three thresholds save the same time within the noise, about 10 %.
2. 1.5 has the fewest side effects: the fewest error-test failures, and one-cycle changes of the CSS stop on two example decks only. 1.2 delays the CSS stop of `Vysyaraju2024_PSA_exp1` by 15 cycles.
3. Before the change, make a decision on the `STEP_RETRIES` limit. Its value of 0.25 is for a threshold of 2, and one paper test gets the warning at each threshold.
4. The accuracy does not prevent the change. If the thermal energy KPIs must be better than 5×10⁻⁴, put the quadratures in the error test. That applies to the plain run too.

An `init_step` of 0 is the cheaper improvement: with 1.2 it saves 15 % of the setups, where the threshold alone adds 11 %. A threshold of 1.5 with an `init_step` of 0 is not measured.

**Results for each deck.** The three values are for the thresholds 1.2 / 1.35 / 1.5. One value of *Cycles* means that all the runs have the same number. *Purity, recovery* (absolute), *Other KPIs* (relative) and *End state* (relative to the largest value of the field) are the largest differences of the three variants from the plain run, at the last cycle of each run. An end-state difference near 2×10⁻⁴ comes from a stop one cycle earlier or later. A dash means that the deck tracks no KPI. The wall times are medians of three runs of at most 15 cycles, with four runs at the same time on the shared machine. Their spread is about 20 %, so use them only for the sum of the decks. The rows of `Fernandez2015_RFR_Dry` and `Vysyaraju2024_PSA_exp1` are the runs with the higher cycle limit.

| Deck | Cycles | Steps | Error-test failures | Newton failures | Wall time | Purity, recovery | Other KPIs | End state |
|---|---|---|---|---|---|---|---|---|
| `Arora2021_LiLSX_PSA` | 500 (no CSS) | 1,778,035: −26 / −23 / −20 % | 5,876 → 83,102 / 49,383 / 32,954 | 16,646 → 17,168 / 17,757 / 17,307 | +20 / +22 / +16 % | 2×10⁻⁶ | 4×10⁻⁵ | 4×10⁻⁶ |
| `Arora2021_LiLSX_PVSA` | 500 (no CSS) | 2,048,288: −24 / −22 / −18 % | 19,474 → 120,199 / 85,356 / 63,674 | 14,312 → 14,457 / 15,324 / 15,623 | −29 / −32 / −4 % | 7×10⁻⁷ | 2×10⁻⁶ | 2×10⁻⁶ |
| `Casas2012_Fig4_50_50_15bar_25C` | 1 | 4,170: −35 / −29 / −21 % | 15 → 184 / 126 / 91 | 63 → 63 / 72 / 76 | −57 / −55 / −3 % | – | – | 2×10⁻⁵ |
| `Casas2012_Fig6_25_75_15bar_25C` | 1 | 4,506: −43 / −35 / −28 % | 16 → 156 / 123 / 84 | 53 → 62 / 77 / 74 | −56 / −51 / −18 % | – | – | 3×10⁻⁵ |
| `Casas2012_Fig6_75_25_15bar_25C` | 1 | 4,370: −33 / −29 / −22 % | 40 → 213 / 137 / 87 | 57 → 46 / 54 / 60 | −25 / −14 / −16 % | – | – | 1×10⁻⁵ |
| `Dolat2025_DFM_Cycle` | 5 | 8,561: −23 / −20 / −17 % | 223 → 749 / 621 / 483 | 10 → 16 / 28 / 22 | +2 / +8 / +1 % | 1×10⁻⁷ | 1×10⁻⁷ | 6×10⁻⁶ |
| `Fernandez2015_LightOff` | 1 | 337: −19 / −19 / −17 % | 1 → 25 / 21 / 13 | 0 → 0 / 0 / 0 | +1 / 0 / 0 % | 7×10⁻⁹ | 1×10⁻⁸ | 3×10⁻¹⁴ |
| `Fernandez2015_RFR_Dry` | 72 → 71 / 72 / 72 | 172,323: −35 / −30 / −25 % | 3,661 → 5,714 / 5,995 / 6,399 | 5,457 → 4,509 / 5,129 / 5,040 | −13 / +11 / −7 % | 9×10⁻⁷ | 7×10⁻⁴ | 5×10⁻⁵ |
| `Ferre2026_NaYF` | 160 → 161 / 160 / 160 | 853,552: −27 / −24 / −19 % | 23,134 → 81,329 / 64,728 / 51,260 | 6,754 → 5,375 / 5,800 / 5,833 | −13 / −17 / −21 % | – | – | 2×10⁻⁴ |
| `FiveStepProductPurge` | 96 | 240,097: −22 / −21 / −17 % | 9,848 → 18,287 / 16,674 / 16,731 | 2,502 → 3,093 / 2,896 / 2,621 | +1 / +14 / +9 % | – | – | 4×10⁻⁵ |
| `Haghpanah2013_Fig5Benchmark` | 96 | 170,687: −25 / −24 / −20 % | 2,665 → 8,155 / 7,812 / 6,449 | 1,725 → 1,538 / 1,553 / 1,671 | −3 / +1 / +15 % | 8×10⁻⁷ | 1×10⁻⁶ | 2×10⁻⁶ |
| `Haghpanah2013_PL002` | 219 | 487,918: −20 / −18 / −15 % | 17,553 → 38,217 / 33,009 / 29,432 | 2,642 → 2,423 / 2,364 / 2,617 | −4 / −5 / −20 % | 3×10⁻⁷ | 9×10⁻⁷ | 9×10⁻⁶ |
| `Haghpanah2013_PL003` | 242 | 533,250: −20 / −19 / −16 % | 22,597 → 45,858 / 40,166 / 37,162 | 3,018 → 2,863 / 2,570 / 2,926 | +30 / −10 / −14 % | 5×10⁻⁷ | 2×10⁻⁵ | 8×10⁻⁶ |
| `Haghpanah2013_PL005` | 183 | 428,688: −20 / −19 / −15 % | 13,649 → 32,300 / 28,282 / 25,528 | 2,701 → 2,667 / 2,674 / 2,648 | −1 / −4 / −3 % | 7×10⁻⁷ | 1×10⁻⁵ | 5×10⁻⁶ |
| `Haghpanah2013_PL007` | 198 | 457,247: −22 / −21 / −17 % | 13,257 → 33,090 / 28,759 / 25,880 | 3,190 → 3,196 / 2,961 / 2,864 | −3 / −1 / −1 % | 2×10⁻⁶ | 8×10⁻⁶ | 8×10⁻⁶ |
| `Haghpanah2013_PL010` | 145 → 145 / 146 / 145 | 346,092: −22 / −20 / −17 % | 9,524 → 24,273 / 21,658 / 18,665 | 2,779 → 2,543 / 2,424 / 2,562 | −3 / −14 / −2 % | 2×10⁻⁶ | 2×10⁻⁶ | 2×10⁻⁴ |
| `Haghpanah2013_Sec61` | 514 → 515 / 514 / 514 | 854,031: −19 / −18 / −15 % | 35,854 → 75,808 / 67,903 / 63,325 | 1,820 → 1,213 / 1,217 / 1,351 | −2 / −9 / −6 % | 7×10⁻⁶ | 2×10⁻⁵ | 2×10⁻⁴ |
| `Illustrative_DAC_Breakthrough` | 1 | 997: −19 / −17 / −12 % | 68 → 101 / 99 / 105 | 14 → 12 / 16 / 19 | −10 / −4 / −3 % | 2×10⁻⁷ | 2×10⁻⁷ | 2×10⁻⁶ |
| `Illustrative_DAC_TVSA_Degradation` | 5 | 11,491: −21 / −20 / −17 % | 209 → 590 / 541 / 401 | 254 → 302 / 274 / 300 | −11 / −9 / −7 % | 9×10⁻⁷ | 1×10⁻⁴ | 3×10⁻⁶ |
| `Illustrative_Diluted_Bed` | 1 | 1,847: −42 / −34 / −28 % | 2 → 54 / 32 / 25 | 13 → 11 / 9 / 10 | −34 / −27 / −20 % | – | – | 2×10⁻⁶ |
| `Illustrative_Humid_DAC_Breakthrough` | 1 | 2,314: −36 / −28 / −22 % | 59 → 129 / 122 / 101 | 95 → 102 / 119 / 101 | −19 / −11 / −9 % | 6×10⁻⁷ | 2×10⁻⁶ | 6×10⁻⁶ |
| `Illustrative_Humid_DAC_TVSA` | 12 | 31,130: −23 / −21 / −17 % | 658 → 1,951 / 1,517 / 1,195 | 252 → 207 / 206 / 211 | −9 / −10 / −9 % | 3×10⁻⁷ | 2×10⁻⁴ | 4×10⁻⁶ |
| `Illustrative_Humid_DAC_TVSA_Holdup` | 17 | 52,906: −21 / −19 / −16 % | 2,087 → 4,176 / 3,787 / 3,470 | 782 → 748 / 718 / 770 | −16 / −11 / −22 % | 8×10⁻⁷ | 5×10⁻⁵ | 1×10⁻⁵ |
| `Illustrative_Humid_DAC_TVSA_Wall_Film` | 12 | 34,543: −22 / −20 / −16 % | 958 → 2,347 / 2,087 / 1,623 | 271 → 210 / 257 / 266 | −9 / −24 / −12 % | 2×10⁻⁶ | 3×10⁻⁴ | 1×10⁻⁵ |
| `Illustrative_TSA_13X` | 24 | 46,970: −31 / −28 / −22 % | 777 → 2,821 / 2,376 / 1,951 | 529 → 409 / 405 / 451 | −7 / −21 / −7 % | 2×10⁻⁷ | 4×10⁻⁴ | 6×10⁻⁶ |
| `Nguyen2022_Fig4` | 1 | 774: −35 / −20 / −18 % | 6 → 23 / 12 / 25 | 6 → 6 / 5 / 4 | −51 / −46 / −45 % | – | – | 2×10⁻⁶ |
| `Nguyen2022_Fig4_100pct` | 1 | 995: −43 / −40 / −27 % | 14 → 44 / 28 / 28 | 8 → 15 / 15 / 12 | −23 / −24 / −18 % | – | – | 1×10⁻⁶ |
| `Nguyen2022_Fig4_50pct` | 1 | 764: −38 / −25 / −19 % | 8 → 19 / 33 / 18 | 3 → 5 / 2 / 3 | −29 / −4 / −17 % | – | – | 2×10⁻⁶ |
| `Nguyen2022_Fig5` | 1 | 1,294: −32 / −27 / −19 % | 5 → 43 / 28 / 23 | 6 → 4 / 7 / 6 | −28 / −17 / −6 % | – | – | 2×10⁻⁶ |
| `Nguyen2022_Fig5_30pct` | 1 | 1,519: −42 / −34 / −30 % | 5 → 63 / 44 / 28 | 12 → 8 / 12 / 8 | −27 / −23 / −28 % | – | – | 3×10⁻⁷ |
| `Nguyen2022_Fig5_5pct` | 1 | 1,144: −42 / −36 / −34 % | 6 → 27 / 19 / 10 | 4 → 4 / 4 / 3 | −31 / −33 / −30 % | – | – | 2×10⁻⁶ |
| `Nguyen2023_Exp_I` | 37 | 103,649: −29 / −26 / −20 % | 704 → 4,961 / 3,745 / 2,465 | 698 → 710 / 731 / 762 | −30 / −27 / −21 % | 4×10⁻⁷ | 6×10⁻⁷ | 5×10⁻⁶ |
| `Nguyen2023_Exp_II` | 42 | 86,261: −29 / −26 / −20 % | 690 → 3,866 / 2,917 / 2,140 | 621 → 706 / 676 / 648 | −13 / −10 / −16 % | 3×10⁻⁷ | 5×10⁻⁷ | 1×10⁻⁵ |
| `Nguyen2023_Exp_III` | 45 | 84,405: −29 / −27 / −21 % | 718 → 3,682 / 3,044 / 2,196 | 644 → 687 / 628 / 641 | −6 / −7 / +9 % | 6×10⁻⁷ | 8×10⁻⁷ | 8×10⁻⁶ |
| `Nguyen2023_Exp_IV` | 46 | 81,972: −28 / −26 / −20 % | 665 → 3,500 / 3,023 / 2,159 | 603 → 624 / 635 / 579 | −16 / −12 / −1 % | 4×10⁻⁷ | 5×10⁻⁷ | 7×10⁻⁶ |
| `Nguyen2023_Exp_IX` | 351 → 352 / 351 / 351 | 443,296: −28 / −25 / −21 % | 8,212 → 18,903 / 16,303 / 15,919 | 5,390 → 4,295 / 4,710 / 5,035 | −7 / −9 / −11 % | 8×10⁻⁷ | 6×10⁻⁷ | 3×10⁻⁵ |
| `Nguyen2023_Exp_V` | 50 | 80,980: −30 / −27 / −21 % | 618 → 3,451 / 2,802 / 2,003 | 571 → 621 / 547 / 569 | −17 / +10 / −13 % | 9×10⁻⁷ | 1×10⁻⁶ | 1×10⁻⁵ |
| `Nguyen2023_Exp_VI` | 73 | 137,367: −26 / −24 / −19 % | 1,939 → 5,626 / 4,498 / 3,481 | 1,695 → 1,280 / 1,469 / 1,464 | −3 / −4 / −3 % | 2×10⁻⁶ | 2×10⁻⁶ | 7×10⁻⁶ |
| `Nguyen2023_Exp_VII` | 183 → 184 / 184 / 184 | 288,561: −26 / −24 / −20 % | 6,352 → 14,683 / 11,296 / 11,873 | 4,055 → 3,570 / 3,590 / 3,758 | +4 / −3 / −6 % | 2×10⁻⁶ | 2×10⁻⁶ | 3×10⁻⁵ |
| `Nguyen2023_Exp_VIII` | 216 | 293,741: −26 / −24 / −20 % | 6,095 → 13,026 / 11,676 / 11,223 | 3,504 → 3,339 / 3,296 / 3,417 | −12 / −12 / −6 % | 2×10⁻⁶ | 2×10⁻⁶ | 8×10⁻⁶ |
| `Nguyen2023_Exp_X` | 422 → 422 / 423 / 422 | 524,350: −28 / −25 / −21 % | 10,509 → 21,282 / 20,856 / 19,575 | 5,563 → 5,222 / 5,154 / 5,360 | −8 / +9 / −3 % | 5×10⁻⁶ | 6×10⁻⁶ | 2×10⁻⁵ |
| `Nguyen2024_A0` | 38 | 79,675: −27 / −23 / −18 % | 493 → 3,353 / 1,510 / 1,193 | 553 → 641 / 619 / 590 | −12 / −3 / −3 % | 4×10⁻⁷ | 4×10⁻⁷ | 7×10⁻⁶ |
| `Nguyen2024_B0` | 189 | 291,816: −27 / −24 / −20 % | 6,368 → 14,458 / 12,158 / 12,292 | 4,256 → 3,700 / 3,501 / 3,850 | −18 / −8 / −17 % | 4×10⁻⁶ | 5×10⁻⁶ | 1×10⁻⁵ |
| `Perez2019_A` | 68 | 201,793: −21 / −19 / −16 % | 11,708 → 23,861 / 20,426 / 18,020 | 1,349 → 1,401 / 1,386 / 1,375 | −7 / −7 / −11 % | 8×10⁻⁷ | 1×10⁻⁶ | 2×10⁻⁶ |
| `Perez2019_B` | 81 | 194,741: −20 / −18 / −15 % | 12,446 → 22,265 / 18,983 / 17,175 | 1,313 → 1,368 / 1,350 / 1,315 | −7 / −3 / −6 % | 2×10⁻⁶ | 4×10⁻⁶ | 2×10⁻⁶ |
| `Perez2019_C1` | 99 | 171,122: −20 / −19 / −16 % | 10,610 → 17,144 / 15,087 / 13,901 | 1,138 → 1,138 / 1,157 / 1,183 | +2 / +10 / −7 % | 2×10⁻⁶ | 3×10⁻⁶ | 3×10⁻⁶ |
| `Perez2019_CaseStudy_Base` | 49 | 150,685: −23 / −21 / −17 % | 7,690 → 17,205 / 14,869 / 12,523 | 1,130 → 1,252 / 1,177 / 1,298 | −4 / −3 / 0 % | 9×10⁻⁷ | 2×10⁻⁶ | 4×10⁻⁶ |
| `Perez2019_CaseStudy_Base_LPP` | 94 | 190,232: −21 / −20 / −16 % | 4,056 → 12,058 / 11,063 / 9,024 | 1,823 → 1,459 / 1,602 / 1,727 | −1 / +1 / −5 % | 2×10⁻⁶ | 2×10⁻⁶ | 7×10⁻⁶ |
| `Perez2019_D1` | 197 | 301,287: −24 / −22 / −19 % | 5,311 → 12,101 / 10,583 / 9,247 | 3,321 → 2,789 / 2,914 / 2,903 | −7 / −5 / −1 % | 1×10⁻⁶ | 2×10⁻⁶ | 4×10⁻⁶ |
| `Perez2019_E` | 462 | 599,206: −25 / −23 / −19 % | 6,250 → 19,919 / 17,319 / 13,794 | 5,016 → 4,878 / 4,774 / 4,839 | −13 / −15 / −3 % | 2×10⁻⁶ | 2×10⁻⁶ | 4×10⁻⁶ |
| `Perez2019_F` | 1016 | 1,195,088: −25 / −23 / −19 % | 9,500 → 32,865 / 27,772 / 20,926 | 8,633 → 8,083 / 8,198 / 8,891 | +3 / −4 / +6 % | 1×10⁻⁶ | 1×10⁻⁶ | 4×10⁻⁶ |
| `Streb2021_A1` | 1 | 17,038: −31 / −27 / −22 % | 713 → 1,464 / 1,283 / 1,158 | 437 → 445 / 388 / 379 | −22 / −27 / −15 % | – | – | 4×10⁻⁶ |
| `Streb2021_A2` | 1 | 12,351: −32 / −28 / −22 % | 363 → 1,126 / 1,011 / 840 | 243 → 201 / 258 / 243 | −21 / −4 / −28 % | – | – | 2×10⁻⁵ |
| `Streb2021_A3` | 1 | 10,338: −30 / −26 / −20 % | 298 → 856 / 733 / 608 | 320 → 290 / 286 / 347 | −21 / −20 / −10 % | – | – | 2×10⁻⁶ |
| `Streb2021_A4` | 1 | 8,939: −30 / −27 / −21 % | 219 → 652 / 538 / 489 | 228 → 335 / 300 / 306 | −15 / −17 / −11 % | – | – | 2×10⁻⁵ |
| `Streb2021_A5` | 1 | 7,727: −33 / −28 / −22 % | 117 → 547 / 425 / 320 | 156 → 188 / 180 / 158 | −22 / −21 / −23 % | – | – | 1×10⁻⁵ |
| `Streb2021_A6` | 1 | 9,543: −30 / −25 / −22 % | 212 → 784 / 643 / 488 | 178 → 133 / 171 / 179 | −17 / −11 / −2 % | – | – | 1×10⁻⁵ |
| `Streb2021_A7` | 1 | 8,545: −29 / −25 / −19 % | 122 → 618 / 432 / 356 | 146 → 174 / 172 / 129 | +6 / −9 / −3 % | – | – | 2×10⁻⁵ |
| `Streb2021_B1` | 1 | 17,229: −36 / −32 / −25 % | 74 → 421 / 348 / 232 | 1,591 → 1,833 / 1,874 / 1,826 | −11 / −8 / −12 % | – | – | 1×10⁻⁵ |
| `Streb2021_B2` | 1 | 14,883: −32 / −29 / −23 % | 350 → 943 / 780 / 605 | 504 → 761 / 686 / 579 | −21 / −20 / −8 % | – | – | 7×10⁻⁶ |
| `Vysyaraju2024_PSA_exp1` | 73 → 88 / 73 / 72 | 250,975: −9 / −23 / −20 % | 2,101 → 19,136 / 12,288 / 9,135 | 1,333 → 1,440 / 1,161 / 1,247 | 0 / −5 / −8 % | – | – | 9×10⁻⁵ |
| `Ward2022_Q100ccm` | 1 | 1,685: −40 / −28 / −18 % | 8 → 41 / 29 / 36 | 10 → 12 / 11 / 11 | −29 / −15 / +12 % | – | – | 7×10⁻⁷ |
| `Ward2022_Q200ccm` | 1 | 1,840: −39 / −31 / −27 % | 14 → 73 / 40 / 29 | 11 → 13 / 12 / 16 | −25 / −21 / −19 % | – | – | 1×10⁻⁶ |
| `Ward2022_Q50ccm` | 1 | 1,702: −45 / −34 / −29 % | 8 → 22 / 32 / 32 | 10 → 8 / 11 / 10 | −52 / −28 / −38 % | – | – | 8×10⁻⁶ |
| `Ward2024` | 160 | 516,356: −24 / −21 / −17 % | 10,136 → 40,068 / 33,784 / 26,311 | 3,063 → 2,700 / 2,897 / 3,000 | −11 / +21 / −2 % | 2×10⁻⁷ | 2×10⁻⁷ | 2×10⁻⁵ |
| `WardPini2022_13X_PL003` | 193 | 316,303: −21 / −21 / −18 % | 5,280 → 16,438 / 16,006 / 12,968 | 2,841 → 2,932 / 2,033 / 2,217 | −7 / −8 / −7 % | 4×10⁻⁷ | 6×10⁻⁷ | 2×10⁻⁵ |
| `WardPini2022_ZIF36FRL_PL007` | 166 → 165 / 166 / 166 | 273,852: −22 / −22 / −17 % | 3,483 → 14,446 / 12,623 / 9,356 | 2,018 → 1,183 / 1,317 / 1,555 | −3 / −12 / −4 % | 6×10⁻⁷ | 6×10⁻⁷ | 7×10⁻⁵ |

!!! note "New in 0.27"
    The `bench_css_sweep` tool.

### The linear solver and the Jacobian

Each Newton iteration solves a linear system with the iteration matrix $J = \partial F/\partial \mathbf{y} + c_j\thinspace \partial F/\partial \dot{\mathbf{y}}$. The order of the unknowns is **cell by cell**: all the unknowns of cell 0, then cell 1, and so on. Each equation couples only to its own cell and to its neighbours. Thus $J$ is **banded**. SUNDIALS' **banded direct LU solver** (`SUNLinSol_Band`) factorises it.

**Band width.** The full reach of the couplings (`BandReach`) is $2\,n_{eq}$ on each side, with $n_{eq}$ the number of unknowns per cell. With WENO, van Leer or WENOScaled and more than one component, it is $2\,n_{eq} + n_c - 1$, because the face rescaling couples each mole fraction to all mole fractions two cells away. By default (`IDASettings::band_from_probe_`), the solver sizes the matrix from the reach that a difference-quotient probe measures at the initial state (`BandedJacobian::ProbeBandwidth`). This is about 45 % less LU work, and the results are the same. The band audits of the coloured Jacobian (below) continue to scan the full reach. If an audit finds a coupling outside the matrix band, the solver rebuilds the linear solver with the full reach and continues from the current point (`SolverData::WidenBand`).

The engine calculates the Jacobian with difference quotients. It perturbs a group of unknowns, evaluates the residuals again and reads the columns. The **Jacobian mode** (`JacobianMode`, `IDASettings::jacobian_mode_`) sets how the engine selects the groups. The deck does not store it. The `bench_solver` tool selects it with `--jacobian ida|band|coloured`.

| Mode | What it does |
|---|---|
| **IdaInternal** | IDA's own banded difference-quotient Jacobian: columns a full bandwidth apart are perturbed together, so each Jacobian costs one residual evaluation per column of the band (upper + lower half-bandwidth + 1). |
| **BandDQ** | Skarstrom's own replica of IDA's banded algorithm, with exactly the same increments and column groups, so every entry is bit-identical to IdaInternal. Used as the reference for the coloured mode. |
| **Coloured** (default) | Difference quotients over a **learned sparsity pattern**. Columns whose rows do not overlap are perturbed together, which needs far fewer residual evaluations per Jacobian than the band stride. |
| **ColouredCheck** | Coloured, plus a full band evaluation at every Jacobian for comparison; a diagnostic that reports any mismatch. The comparison only observes (it learns nothing and changes no counter), so the run is exactly the Coloured run and a missed coupling shows up as mismatches until an audit adds it. |

How the Coloured mode stays safe:

- The pattern is learned from band evaluations: at three randomised "generic" states near the current one at the start of each step of the first cycle (so couplings that vanish only at special states such as $u = 0$ or $y = 0$ still show up), and at the first ten real evaluations of every step in the first cycle, since each step has its own boundary conditions.
- Interior columns share a translation-invariant pattern keyed by variable and cell offset; the three cells at each end keep their own exact patterns, because boundary conditions overwrite those residuals, and also take the interior pattern. A boundary column's own pattern is learned from one column only, and with WENO or van Leer some of its couplings did not show up in the first cycle's learning (for example the first cell's mole fractions on the inlet ghost cell's other mole fractions, through the face rescaling); the interior pattern has seen the same coupling all along the bed. With it, the coloured Jacobian equals the band DQ Jacobian entry for entry for all three advection schemes on the decks `test_coloured_jacobian.cpp` runs.
- Every 50th Jacobian is a full band evaluation that audits the pattern; any coupling found outside it is added and the columns are recoloured, so a missed dependency corrects itself.
- The Jacobian requested after a Newton convergence failure is always a full band evaluation, so in rare regimes (a boundary whose flow reverses, for example) the solver is never less robust than IDA's own Jacobian.

The benchmark output of `bench_solver` reports the number of colours, audits and pattern misses for each deck.

#### Does a more accurate Jacobian reduce Newton failures?

The difference-quotient Jacobian has a truncation error of order $h$, about $10^{-6}$ relative with the increments the error weights give. To find out whether this error causes Newton convergence failures, the seven decks below were run with the Coloured Jacobian and with a centred variant of it. The centred variant used the same colour groups and increments, but every Jacobian (coloured, learning, audit and after-failure evaluations) was the centred quotient $(F(\mathbf{y} + h) - F(\mathbf{y} - h)) / 2h$. It costs two residual evaluations per group, and its truncation error is of order $h^2$. The variant was an experiment and is not part of the engine.

The measurements used `bench_solver` (Release, GCC 13 `-O3`) on a shared 4-core machine. There was one run per deck; for Casas, the wall time is the median of 5 runs. The counters are exact, and the wall times are noisy. The net wall time is the centred run's wall time less its extra residual evaluations (one per group) at the run's mean cost per evaluation.

| Deck | Jacobian | Steps | Jacobians | Newton conv. failures | Residual evaluations (of which Jacobian) | Wall [s] | Net wall [s] |
|---|---|---|---|---|---|---|---|
| `Casas2012_Fig4_50_50_15bar_25C` | Coloured | 4,170 | 114 | 63 | 23,080 (4,406) | 4.06 | 4.06 |
| | Centred | 4,143 | 113 | 62 | 26,108 (8,478) | 4.24 | 3.87 |
| `Illustrative_TSA_13X` | Coloured | 46,970 | 4,697 | 529 | 262,842 (115,411) | 6.06 | 6.06 |
| | Centred | 47,014 | 4,748 | 510 | 380,348 (232,196) | 7.85 | 6.55 |
| `Haghpanah2013_Fig5Benchmark` | Coloured | 170,687 | 17,220 | 1,725 | 757,391 (401,766) | 10.12 | 10.12 |
| | Centred | 170,293 | 17,245 | 1,712 | 1,157,993 (803,520) | 12.55 | 10.33 |
| `Nguyen2023_Exp_I` | Coloured | 100,301 | 6,400 | 615 | 541,839 (155,600) | 31.56 | 31.56 |
| | Centred | 100,614 | 6,358 | 629 | 698,808 (309,016) | 36.36 | 32.34 |
| `Illustrative_Humid_DAC_TVSA` | Coloured | 31,130 | 3,293 | 252 | 155,138 (93,979) | 4.22 | 4.22 |
| | Centred | 31,158 | 3,259 | 238 | 246,961 (184,946) | 5.16 | 4.13 |
| `Perez2019_A` | Coloured | 201,793 | 24,222 | 1,349 | 1,003,202 (577,314) | 66.31 | 66.31 |
| | Centred | 201,945 | 23,972 | 1,379 | 1,573,313 (1,142,540) | 83.45 | 65.50 |
| `Fernandez2015_LightOff` (reactions) | Coloured | 337 | 37 | 0 | 1,986 (1,497) | 0.11 | 0.11 |
| | Centred | 337 | 37 | 0 | 3,254 (2,766) | 0.16 | 0.12 |

The centred Jacobian changes the Newton convergence failures by −5.6 % to +2.3 %. It leaves the number of steps and Jacobians the same to within 1 %, and the net wall time changes by −5 % to +13 %, which is within the run-to-run noise. A Jacobian that is many orders of magnitude more accurate therefore does not reduce the Newton convergence failures. They come from the lagged iteration matrix of the modified Newton iteration (IDA reuses each Jacobian for many steps) and from step-size changes, not from the difference-quotient error. For the same reason, an exact (for example, automatically differentiated) Jacobian is not expected to reduce them.

### Cyclic steady state: detection and acceleration

After the last step of each cycle, the solver applies the [cyclic steady state](cyclic-steady-state.md) rule of the deck (`CyclicSteadyState::CheckCSS`). If the rule is true, the run stops and the status becomes *Cyclic steady state reached at cycle n*. Each method has a single-cycle test (below). The rule is true when:

- the test passed on `css.consecutive_cycles` cycles in a row (default 3; a value below 1 counts as 1), and
- at least `css.min_cycles` cycles have run (default 5).

The check reads only the equation log. Thus the log keeps at least the cycles that the check needs.

| Parameter | Default | Used by |
|---|---|---|
| `css.method` | `end_of_cycle_state` | choices `none`, `molar_profile`, `mass_balance_total`, `mass_balance_component`, `end_of_cycle_state` |
| `css.state_tolerance` | 2×10⁻⁵ | End-of-cycle state; the step durations of Molar Profile |
| `css.molar_absolute_tolerance`, `css.molar_relative_tolerance` | 10⁻⁴, 10⁻⁴ | Molar Profile |
| `css.mass_balance_tolerance` | 0.005 | the two Mass Balance methods |
| `settings.acceleration_method` | `none` | choices `none`, `aitken`, `anderson`, `newton_krylov`, `newton` |

The three deprecated methods stay so that old decks run as before. A run with a deprecated method logs a warning at the start.

| Method | Single-cycle test |
|---|---|
| None | never; the run does every cycle |
| End-of-cycle state (default) | $\Delta_{\text{state}} \le \varepsilon_{\text{state}}$, and inside the window no cycle whose $\Delta_{\text{state}}$ rose on the cycle before it |
| Molar Profile (deprecated) | $\lVert \mathbf{C}^{\text{curr}} - \mathbf{C}^{\text{prev}}\rVert_2 \le \varepsilon_{abs} + \varepsilon_{rel}\lVert \mathbf{C}^{\text{curr}}\rVert_2$, where $\mathbf{C}$ is the total-concentration profile over all cells at the end of the **first step** of the current and the previous cycle |
| Mass Balance (Total) (deprecated) | $\lvert n_{in} + G - n_{out}\rvert / n_{in} \le \varepsilon_{mb}$ over the whole cycle, with each face of each step counted by the sign of its net flow and $G$ the moles that reactions make in the bed (0 without reactions) |
| Mass Balance (Per-Component) (deprecated) | the balance for each component that is fed, taking the worst |

$\Delta_{\text{state}}$ (`CyclicSteadyState::EndOfCycleStateChange`) compares the last logged row of the last step of the cycle with that of the previous cycle. It is the largest value of $\operatorname{RMS}(x^{c} - x^{c-1}) / s$ over these fields:

| Field | Scale $s$ |
|---|---|
| the loading of each component, and the slow-site loading of a dual-rate component | the RMS total loading, at least 10⁻⁸ mol/kg (the absolute tolerance of the loadings). Thus the round-off loadings of an inert packing give zero change |
| the mole fraction of each component | 1 |
| the fluid, solid and wall temperatures | their own RMS |
| the wall liquid film | its RMS, at least 10⁻⁶ mol/m². Only the change above 10⁻⁶ mol/m² counts (`CondensateChange`) |
| the liquid hold-up | its RMS, at least 10⁻⁶ mol/m³. Only the change above 10⁻⁶ mol/m³ counts (`CondensateChange`) |
| the step durations, for a deck with a step that ends on a pressure | the relative change of each duration (`StepDurationChange`) |

A liquid deck scales each trace component by its reference mole fraction and loading. A cycle whose $\Delta_{\text{state}}$ is more than 1.5 times that of the cycle before it, and more than $\max(10^{-6}, 0.25\,\varepsilon_{\text{state}})$, does not pass inside the window (`StateChangeRising`).

Each method records $\Delta_{\text{state}}$ and the per-component balance as diagnostics. The balance calculates the boundary flux from the logged face values and integrates it over the logged points. Thus the balance has a small systematic error of its own. The state test does not have this error, and it does not cross zero as the balance does on its way to CSS. The [Cyclic Steady State](cyclic-steady-state.md#state-test) page gives the reasons and the measured stop cycles.

**Aitken (Graves–Morris) acceleration.** The approach to CSS is often a slow geometric decay: each cycle closes a fixed fraction of the remaining gap. With **CSS acceleration method** set to *Aitken (Graves-Morris)*, the solver extrapolates the end-of-cycle state towards the fixed point (`CSSAccelerator::Accelerate`):

1. From the third cycle on, it collects three successive natural end-of-cycle states $x_0, x_1, x_2$.
2. It computes one scalar coefficient shared by all fields,

$$
\mu = \frac{\sum_f w_f\thinspace r_{2,f}\cdot d_f}{\sum_f w_f\thinspace d_f\cdot d_f},\qquad r_1 = x_1 - x_0,\thickspace r_2 = x_2 - x_1,\thickspace d = r_2 - r_1,\thickspace w_f = \frac{1}{s_f^2}
$$

   where the scales $s_f$ are those of the state test $\Delta_{\text{state}}$: 1 for the mole fractions, the RMS total loading (at least 10⁻⁸ mol/kg) for every loading, and the field's own RMS for the temperatures. They stop fields of large magnitude (temperatures) from dominating fields of small magnitude (mole fractions), and it moves every field to $x^{*} = x_2 - \mu\thinspace r_2$. Sharing one coefficient keeps the moved fields consistent with one another. Earlier versions scaled every field by its own RMS. That fails for a component that is absent at the end of the cycle, such as N₂ after the evacuation of a CO₂ VSA cycle: its mole fraction (about 10⁻¹¹) and loading (10⁻¹⁴ mol/kg) are round-off of either sign, which weighed as much as the bed's real change, so the fit followed the round-off. On `Haghpanah2013_Fig5Benchmark` the jumps then did not move the state towards the CSS, and Aitken stopped at cycle 87 against 86 plain, Anderson at 249 (issue #466).
3. Only the slow differential fields are moved: the adsorbed loadings, the solid and wall temperatures and the mole fractions. The total concentration and gas temperature are left alone (they fix the pressure through the gas law and relax within the next step), and the algebraic unknowns are recomputed.
4. It checks the three samples before jumping. For a single geometric mode of decay rate $\rho$, $r_2 = \rho\thinspace r_1$ and $\mu = \rho/(\rho - 1)$, which is exact. The solver
   - skips the jump if the steps are not shrinking ($\lVert r_2\rVert_w \ge \lVert r_1\rVert_w$) or there is no curvature to fit;
   - skips it if $\mu$ has the wrong sign for the single-mode rate $\hat\rho = (r_1\cdot r_2)_w/(r_1\cdot r_1)_w$: a monotone decay ($\hat\rho > 0$) needs $\mu < 0$. A positive $\mu$ with steps that point the same way (typically a front drifting by the same amount every cycle) would move the state back along its own trajectory. A positive $\mu$ belongs to an oscillating mode ($\rho < 0$, $0 < \mu < 1/2$); one of 1 or more has no contracting mode behind it and is skipped too, so the limit below applies to negative $\mu$ only;
   - limits the jump to twenty natural steps ($\lvert\mu\rvert \le 20$, the coefficient of a decay rate of 0.95). A slower mode asks for more ($\mu \approx -28$ at $\rho = 0.965$, $-140$ at 0.993); the shortened jump undershoots the fixed point, multiplying the remaining error along that mode by $1 - 20(1-\rho)/\rho$ (0.27 at $\rho = 0.965$, 0.86 at 0.993). The limit also bounds what a jump does to faster modes still in the samples. It was chosen on measured decks: with limits up to 20 the KPIs at the CSS stop stayed within the error the stopping rule leaves on a plain run, while a limit of 50 stopped Perez 2019 F (10 cells) 1.6 times further from its CSS than the plain run.

   Each skipped window is logged as *CSS acceleration skipped (reason)*, and at the high log level each window's fit as *CSS acceleration fit: mu = …, step ratio …*. After the jump, negative values are clipped to zero and the mole fractions renormalised to sum to one.
5. The extrapolated state is first integrated for a short probe (the smaller of 2 s and a tenth of the first step) in a throwaway copy of the integrator. Only if that succeeds is it committed to the live run, with a fresh `IDACalcIC`; otherwise it is discarded and the log says *CSS acceleration skipped (re-seed not integrable)*.
6. The three samples are then discarded, so the next extrapolation uses three fresh cycles. Jumps are therefore at least three cycles apart and the bed relaxes between them.
7. No method jumps after a cycle that passed the CSS method's single-cycle test. The stopping rule then counts quiet cycles, and the cycle after a jump compares its end state with the state before the jump, so it fails the test and the count starts again. A jump there can only delay the stop. The cycle is still recorded (Aitken slides its window by one cycle), and the log says *CSS acceleration skipped (the CSS test passed on this cycle: …)*. On `Haghpanah2013_Fig5Benchmark` this moved the Aitken stop from cycle 50 to 44.

The gain depends on the deck. For the [Perez 2019 VPSA tutorial](perez-2019-vpsa.md) deck (`Perez2019_D1`: WENO, 80 cells, N₂-saturated start), acceleration brings CSS from cycle 197 to cycle 150, with purity within 3.6×10⁻⁶ and recovery within 1.1×10⁻⁵ of the plain run's (from the earlier feed-loaded start: 94 to 48). Nguyen 2023 experiment X on 20 cells (`CSSAcceleration.SlowGeometricModeReachesCssSooner`), whose approach to CSS is one slow mode of rate 0.984, reaches CSS at cycle 84 instead of 349; its purity and recovery differ from the plain run's by about 10⁻⁶, while the plain stop itself is 5×10⁻⁵ and 1.1×10⁻⁴ from the converged values. On the test cycle of `CSSAcceleration.ReducesCyclesToCSS*` acceleration reaches CSS in 24 to 26 cycles instead of 39 with each advection scheme. The shipped decks with Aitken and Anderson are compared on the [Cyclic Steady State](cyclic-steady-state.md#accelerating-the-approach-to-css) page.

**Anderson acceleration.** With the method set to *Anderson*, the solver combines several earlier cycle-to-cycle steps instead of fitting one geometric mode (`CSSAccelerator::AccelerateAnderson`). It moves the same slow fields, in the same weighted norm, through the same projection and the same throwaway-integrator probe as Aitken.

1. It keeps up to five pairs $(x_j, G(x_j))$ of a cycle's start and end state ($G$ is the cycle-to-cycle map). A pair is kept only when $x_j$ is known exactly: when the previous cycle ended without a jump, so $x_j$ is that cycle's natural end state. The cycle after a jump gives no pair, because the probe may have rejected the jump and the solver then continued from the natural state. The older pairs remain valid samples of $G$ and are kept, so the method is not restarted. Pairs start from the third cycle.
2. With residuals $f_j = G(x_j) - x_j$, the newest pair $n$ and the older pairs $j$, it solves the small least-squares problem
$$
\gamma = \arg\min_\gamma \Bigl\lVert f_n - \sum_j \gamma_j (f_n - f_j) \Bigr\rVert_w
$$
   by column-pivoted QR, dropping the oldest pairs until the columns are independent, and jumps to $x^{*} = G(x_n) - \sum_j \gamma_j \bigl(G(x_n) - G(x_j)\bigr)$. For a cycle map that is linear with $k$ error modes, $k$ independent steps put $x^{*}$ on the fixed point.
3. It skips the jump when the fitted residual is more than half of $\lVert f_n\rVert_w$ (little gain, and a late jump delays the stopping rule, which needs consecutive quiet cycles), and limits it to twenty natural steps $\lVert f_n\rVert_w$, as for Aitken. Jumps are at most every other cycle.

The depth (four earlier steps), the jump spacing and the skip threshold (one half) were chosen on Perez 2019 A and E and Nguyen 2023 X. With a threshold of 0.9, a depth of three or five, or a jump every third cycle, stopped Perez 2019 E at cycle 55 to 64 instead of 48, and Perez 2019 A between cycles 34 and 37 instead of 35. With depth four, thresholds of 0.7 and 0.9 stopped Perez 2019 A and E as late or later than one half, and 0.9 stopped Nguyen 2023 X at cycle 234 instead of 190. The stops and their KPI errors are tabulated on the [Cyclic Steady State](cyclic-steady-state.md#accelerating-the-approach-to-css) page.

Earlier versions skipped every window with $\lvert\mu\rvert > 5$ (a decay rate above 0.83) instead of limiting the jump, and accepted a $\mu$ of either sign. Once a run settled on a slow mode no window passed again (with WENO or van Leer, acceleration stopped after two jumps on the test cycle), and in a drifting-front phase the accepted positive $\mu$ moved the state backwards: Perez 2019 D1 with WENO reached CSS at cycle 250 accelerated against 237 plain.

**Newton–Krylov.** With the method set to *Newton-Krylov*, the solver solves G(x) − x = 0 for the cyclic steady state by Newton's method, with GMRES on finite-difference products J·v, one extra cycle per Krylov vector, run in a scratch copy of the simulation (`CSSAccelerator::AccelerateNewtonKrylov`, `SolveFixedPointNewtonKrylov` in `adsim/solver/newton_krylov.h`). The [Cyclic Steady State](cyclic-steady-state.md#newtonkrylov) page describes it. Two rules keep its extra cycles in check:

1. The first solve runs after the fourth cycle at the earliest, and only when the natural cycle-to-cycle change $\Delta_{\text{state}}$ is at most 0.05 (`kNewtonStartChange`). Further out, the map is too nonlinear for Newton's steps to pay.
2. One solve runs at most 40 extra cycles (`kNewtonMaxCyclesPerSolve`). GMRES is cut short to leave one cycle for the step, and the solve ends when fewer than two cycles are left. The run jumps to G of the best iterate. A solve that the cap ended counts as not converged, so Anderson runs for five cycles and the next solve runs its cycles at reltol/100.

!!! note "Changed in 0.20"
    The start rule and the cap. On the decks of the acceleration tests, Newton–Krylov now needs fewer cycles in total (logged plus extra) than no acceleration: Haghpanah 2013 Fig. 5 40 against 96 (97 before), Nguyen 2023 X 94 against 913 (129 before). Perez 2019 A and E are unchanged (34 and 47, against 48 and 164).

### Convergence of the results

A KPI reported at cyclic steady state carries three numerical errors: the grid, the integrator tolerance and the distance from CSS. The [verification tests](verification.md#convergence-of-cycle-results) measure each one on a synthetic cycle; this section summarises them and gives the grid study of three example decks.

**Grid.** Each deck was run to CSS on 10, 20, 40, 80 and 160 cells (`python scripts/verification/grid_convergence.py`, which writes the full table, with the productivity too; CSS state tolerance tightened to 10⁻⁶, everything else as in the deck). From the three finest grids, the observed order is $p = \log_2\big((f_{40}-f_{80})/(f_{80}-f_{160})\big)$, Roache's grid convergence index of the 160-cell value is $\text{GCI} = 1.25\thinspace\lvert(f_{160}-f_{80})/f_{160}\rvert/(2^p-1)$, and the Richardson extrapolation $f_{160} + (f_{160}-f_{80})/(2^p-1)$ estimates the grid-converged value $f^{*}$. The last column is the grid at which the error $\lvert f_N - f^{*}\rvert \approx \lvert f_{160} - f^{*}\rvert\thinspace(160/N)^p$ falls to 0.1 percentage points.

The same analysis is in the engine as `adsim/solver/grid_convergence.h`, for values on three or more grids at any constant refinement ratio $r$ (the formulas above with $\log_r$ and $r^p$ in place of $\log_2$ and $2^p$). `AnalyseGridConvergence(cells, values)` returns the observed order (of the three finest grids, and of every consecutive triple), the GCI, the extrapolated value and the cells for a target error (default 10⁻³, 0.1 points), with a status: *monotone*; *oscillatory* (the differences change sign) or *divergent* (a difference does not shrink), both outside the asymptotic range, so no order is reported; *grid independent* (the two finest values equal); or *too few levels*. The building blocks `ObservedOrder`, `RichardsonExtrapolation`, `GridConvergenceIndex` and `CellsForTargetError` are public too. The cycle-KPI grid test (`core/test/validation/test_grid_convergence.cpp`) uses it; the script above keeps its own Python copy of the formulas until the analysis is exposed to Python.

| Deck | Scheme | KPI | 10 | 20 | 40 | 80 | 160 | $p$ | GCI | $f^{*}$ | Cells for 0.1 pt |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `Perez2019_A` | Upwind | CO₂ recovery | 0.5772 | 0.5874 | 0.5921 | 0.5945 | 0.5957 | 0.96 | 0.26 % | 0.5969 | 200 |
| | WENO | | 0.5872 | 0.5934 | 0.5956 | 0.5965 | 0.5968 | 1.49 | 0.036 % | 0.5970 | 50 |
| | van Leer | | 0.5897 | 0.5951 | 0.5963 | 0.5967 | 0.5969 | 1.40 | 0.023 % | 0.5970 | 35 |
| | Upwind | CO₂ purity | 0.9942 | 0.9947 | 0.9949 | 0.9950 | 0.9950 | 1.14 | 0.004 % | 0.9951 | 10 |
| `Ward2024` | Upwind | CO₂ recovery | 0.8936 | 0.9054 | 0.9120 | 0.9149 | 0.9165 | 0.86 | 0.27 % | 0.9185 | 360 |
| | WENO | | 0.9040 | 0.9129 | 0.9166 | 0.9180 | 0.9187 | 1.14 | 0.074 % | 0.9192 | 95 |
| | van Leer | | 0.9097 | 0.9157 | 0.9176 | 0.9185 | 0.9189 | 0.96 | 0.062 % | 0.9193 | 70 |
| | Upwind | CO₂ purity | 0.9643 | 0.9628 | 0.9618 | 0.9613 | 0.9610 | 0.97 | 0.033 % | 0.9608 | 40 |
| `Illustrative_TSA_13X` | Upwind | CO₂ recovery | 0.6602 | 0.6634 | 0.6649 | 0.6655 | 0.6658 | 1.12 | 0.05 % | 0.6661 | 50 |
| | WENO | | 0.6648 | 0.6657 | 0.6660 | 0.6662 | 0.6662 | (3.2) | < 0.001 % | 0.6662 | 20 |
| | van Leer | | 0.6651 | 0.6658 | 0.6661 | 0.6662 | 0.6662 | – | < 0.001 % | 0.6662 | 15 |
| | Upwind | CO₂ purity | 0.8333 | 0.8343 | 0.8348 | 0.8350 | 0.8351 | 1.04 | 0.016 % | 0.8352 | 20 |

What the study shows:

- **Every deck converges monotonically**, and upwind at first order ($p$ = 0.86 to 1.14). WENO and van Leer have errors two to nine times smaller at the same grid, but on `Ward2024` their order also falls to about 1 on the finest grids: the two bed-end faces take the upwind value in every scheme (see [Advection schemes](#advection-schemes)), so a KPI read at a bed end is formally first order whatever the interior reconstruction; how soon that shows depends on the gradient at the product end. On the synthetic cycle of the tests, whose product end is almost flat, WENO and van Leer converge at $p \approx 2.5$ on 20 to 80 cells.
- **Recovery is the KPI that needs the grid; purity much less so.** At the 30 upwind cells these decks used up to engine 0.4, the recovery of `Perez2019_A` is about 0.6 points and that of `Ward2024` about 0.8 points below its grid-converged value (from the fitted error), while the purities are within 0.02 and 0.13 points. This matches the open-source benchmark, in which the reference code's 10-cell recovery rose from 91.6 % to 96.3 % at 100 cells.
- **The grid each deck needs.** For recovery within 0.1 points: `Perez2019_A` about 200 cells with upwind or 35 to 50 with WENO / van Leer; `Ward2024` about 360 with upwind or 70 to 95 with the higher-order schemes; `Illustrative_TSA_13X` 50 with upwind, 15 to 20 with WENO / van Leer. For a design study comparing small differences between runs, a higher-order scheme on 40 to 80 cells is far cheaper than upwind on several hundred. Every example deck has since been studied the same way; they now run `weno_scaled` on the counts listed under [Advection schemes](#advection-schemes) (`Perez2019_A` 80, `Ward2024` 100, `Illustrative_TSA_13X` 30). For a deck of your own, run the script before relying on a KPI to a fraction of a point.
- On the TSA deck the higher-order schemes are converged to about 10⁻⁵ by 80 cells, which is the level of the integrator and CSS tolerances of the study: their 80-to-160 differences are noise, so $p$ there is not meaningful (van Leer's is reported as oscillatory).

**Integrator tolerance.** IDA's error-per-step control gives a global error proportional to $\text{reltol}^{k/(k+1)}$ for BDF order $k$, a slope between 0.5 and 1 on a log-log plot: measured 0.68 on a breakthrough and 0.77 for the bed state of a cycle. Once $\text{reltol}\thinspace\lvert y\rvert$ falls below the absolute tolerance, the error stops falling and stays at about the absolute tolerance (10⁻⁸ for mole fractions and loadings). These KPI measurements used the trapezoid rule over the logged boundary flows; the KPIs now use IDAS quadratures by default (`KPIIntegration::QUADRATURE`), which integrate the flows at each IDA step. With the trapezoid rule, the KPIs converged more slowly (slope 0.42 for the recovery of the test cycle), because they integrated the logged boundary flows and the flow transient after a step opens a pressure boundary lasts only the pressure diffusion time of one cell (about $\mu\thinspace\varepsilon_b\thinspace\Delta z^2/(K P) \approx 2\times10^{-5}$ s), which only IDA's own steps resolve. At the default reltol of 10⁻⁶ the recovery error of the test cycle (with upwind) is 6×10⁻⁵, a quarter of the change from 20 to 40 cells; tighten reltol only when comparing runs that differ by less than that. With the default WENO scheme the grid error is much smaller (a 20 to 40 cell change of 1.8×10⁻⁵ on the same cycle), so there the reltol error, about 5×10⁻⁵, is the larger of the two; both are far below the 0.1-point level to which the example decks are grid-converged.

**Maximum step.** `max_step` caps IDA's step; it never relaxes the error test, so results do not depend on it beyond the integrator tolerance: in the tests a cap above IDA's own steps leaves a run bit-for-bit the same, and a 0.1 s cap (twice the steps) moves profiles and KPIs by less than the error of a 100 times looser reltol. Decks set it for robustness, not accuracy: `Vysyaraju2024_PSA_exp1` uses 0.5 s because with a 1 s cap IDA stalled at its minimum step in one equalisation step; with 0.5 s (or reltol 10⁻⁷ at 1 s) the run completes and the two agree to 0.01 points in purity and recovery.

**Cyclic steady state.** Near CSS the end-of-cycle map contracts by a fixed factor $\rho$ per cycle, so the state change decays geometrically and every KPI converges at the same rate. The error a KPI still carries when the stopping rule fires at a state change $\Delta \le \varepsilon$ is then $g\thinspace\Delta\thinspace\rho/(1-\rho)$, with $g$ the KPI change per unit state change: proportional to the [state tolerance](cyclic-steady-state.md#state-test) and to $1/(1-\rho)$. On the test cycle with its energy balance on ($\rho = 0.966$) the default rule stops at cycle 108 with a recovery error of 5.95×10⁻⁵ against 5.94×10⁻⁵ predicted; isothermal ($\rho = 0.106$) each decade of state tolerance costs one cycle and buys a decade of KPI accuracy. Aitken acceleration stops 45 cycles earlier on the same cycle, on KPIs 3.2 to 3.9×10⁻⁵ from the CSS value, inside the error the rule allows a plain run.

### The chunked solver for cooperative front ends

The C++ API (and the Python package) can run all the cycles in one call (`CoupledSolver::IntegrateCycle`). A single-threaded host, such as a browser worker, cannot do this: during a long blocking call, it cannot receive a *Cancel* message. For such hosts, the engine has `CoupledSolverChuncked`:

- It does the same steps, retries, CSS checks and acceleration, with the same integrator code.
- It works in slices. Each call to `Integrate(max_time_ms)` advances the current step until it uses the wall-clock budget or the step ends. Then it returns.
- A WebAssembly front end can call it in a loop with a short budget (for example, 50 ms). Between the slices, the host can process progress, log messages and cancel requests.

The results are the same as a native run, except for floating-point rounding differences between compilers.
