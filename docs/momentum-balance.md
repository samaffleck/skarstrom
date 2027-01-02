## Momentum Balance

This page gives the momentum balance of the bed: the pressure-drop laws, the structured-layer channel law, and how the solver gets the face velocity. Read [Governing Equations](equations.md) first for the unknowns and the grid. [Numerics](numerics.md) gives the finite-volume discretisation. [Equation of State](equation-of-state.md) gives the gas density $\rho$ and the viscosity $\mu$ that the laws use.

The momentum balance relates the axial pressure gradient to the **superficial** gas velocity $u$ (the volumetric flow per unit of column cross-section). The model ignores gas inertia and wall friction, as is usual for packed-bed adsorption columns. Thus the momentum balance is a packed-bed pressure-drop law. The engine does **not** solve a transient momentum equation, and it has no radial flow.

### Symbols

| Symbol        | Description                              | Unit           |
|---------------|------------------------------------------|----------------|
| $P$           | Pressure                                 | Pa             |
| $u$           | Superficial velocity                     | m s⁻¹          |
| $v$           | Interstitial velocity, $u/\epsilon_b$    | m s⁻¹          |
| $\mu$         | Gas dynamic viscosity                    | Pa s           |
| $\rho$        | Gas density, $\sum_i c_i M_i$            | kg m⁻³         |
| $K$           | Permeability of the packing              | m²             |
| $A$, $B$      | Viscous and inertial resistance per unit length (on a face: integrated over the distance between the cell centres) | Pa s m⁻², Pa s² m⁻³ (on a face: Pa s m⁻¹, kg m⁻³) |
| $\beta$       | Ergun inertial coefficient               | m⁻¹            |
| $g$           | Driving pressure difference across a face | Pa            |
| $z$           | Axial coordinate                         | m              |
| $\Delta z$    | Cell width                               | m              |
| $d_p$         | Particle diameter (for a cylinder: the extrudate diameter, used as an equivalent sphere) | m |
| $r_p$         | Particle radius, $d_p/2$                 | m              |
| $\epsilon_b$  | Bed void fraction                        | -              |
| $Re_p$        | Particle Reynolds number, $\rho\thinspace u\thinspace d_p/\mu$ | - |
| $\phi$        | Open frontal area of a structured layer  | -              |
| $D_h$         | Hydraulic diameter of a channel          | m              |
| $f\thinspace Re$ | Laminar Fanning friction factor times Reynolds number | - |

### Pressure-drop laws

Each packed layer has its own momentum model, `layer[ID].momentum_model`:

| Momentum model | Kind tag (builder, registry) | Registry value | Viscous term | Inertial term | Default for |
|----------------|------------------------------|----------------|--------------|---------------|-------------|
| **Ergun** | `ergun` | 1 | ✔ (constant 150) | ✔ (constant 1.75) | new layers (`sim.add_layer`, `build::AddLayer`) |
| **Darcy (Kozeny–Carman)** | `kozeny_carman` | 0 | ✔ (constant 180) | — | decks saved before Ergun was available |
| **Darcy (Blake–Kozeny)** | `blake_kozeny` | 2 | ✔ (constant 150) | — | — (select it to match papers that use it) |

To set the model, use `layer.set_momentum(kind)` or `sim.add_layer(..., momentum=kind)` in Python, or `build::SetMomentum(data, layer, kind)` in C++. The enumeration is `MomentumModel` in `core/include/adsim/objects/porous_media.h`. `GetLayerPermeability` and `GetLayerInertialCoefficient` in `core/src/objects/porous_media.cpp` give $K$ and $\beta$.

The three laws are special cases of

$$
-\frac{\partial P}{\partial z} = A\thinspace u + B\thinspace \lvert u\rvert\thinspace u
$$

where $A = \mu/K$ is the viscous (laminar) resistance and $B = \beta\thinspace\rho$ is the inertial (turbulent) resistance.

The packed-layer parameters that the laws read are:

| Path | Symbol | Unit | Registry bounds |
|---|---|---|---|
| `layer[ID].bed_void_fraction` | $\epsilon_b$ | - | 0.2 to 0.8 |
| `layer[ID].particle_diameter` | $d_p$ | m | 10⁻⁵ to 0.01 |
| `layer[ID].momentum_model` | — | - | 0, 1, 2 (table above) |

The laws do not read the core of a [core-shell pellet](kinetic-models.md#core-shell-pellets). $d_p$ is the outer diameter.

#### Darcy's law with the Kozeny–Carman permeability

$$
u = -\frac{K}{\mu}\frac{\partial P}{\partial z},
\qquad
K = \frac{d_p^2\thinspace \epsilon_b^3}{180\thinspace (1-\epsilon_b)^2}
$$

Thus $A = \mu / K$ and $B = 0$. The pressure drop is linear in the velocity. The law is accurate at a low particle Reynolds number $Re_p$ (creeping flow). Each deck from before the Ergun option used this law. Such decks continue to load as Darcy (Kozeny–Carman), and they give the same results.

#### Darcy's law with the Blake–Kozeny permeability

$$
u = -\frac{K}{\mu}\frac{\partial P}{\partial z},
\qquad
K = \frac{d_p^2\thinspace \epsilon_b^3}{150\thinspace (1-\epsilon_b)^2}
$$

Thus $A = 150\thinspace \mu\thinspace (1-\epsilon_b)^2 / (\epsilon_b^3\thinspace d_p^2)$ and $B = 0$. This is the viscous (Blake–Kozeny) term of the Ergun equation **without** its inertial term. Haghpanah *et al.* (2013) and Estupiñan Perez *et al.* (2019, SI Eq. S5) use this law. They write it with the interstitial velocity $v$ and the particle radius $r_p$:

$$
-\frac{\partial P}{\partial z} = \frac{150}{4}\thinspace \frac{1}{r_p^2}\left(\frac{1-\epsilon_b}{\epsilon_b}\right)^2 \mu\thinspace v .
$$

The solver uses the same linear Darcy face residuals for this law as for Kozeny–Carman, also at the boundaries. Its viscous resistance is 150/180 of the Kozeny–Carman resistance at all flow rates. For an isothermal ideal gas, $P_{in}^2 - P_{out}^2$ is exactly 150/180 of the Kozeny–Carman value. For a small pressure drop, the pressure drop itself has the same ratio. The law equals the Ergun pressure drop in the creeping-flow limit. As the Reynolds number increases, it falls below the Ergun pressure drop.

#### Ergun equation

$$
-\frac{\partial P}{\partial z} =
\frac{150\thinspace \mu\thinspace (1-\epsilon_b)^2}{\epsilon_b^3\thinspace d_p^2}\thinspace u
{}+ \frac{1.75\thinspace \rho\thinspace (1-\epsilon_b)}{\epsilon_b^3\thinspace d_p}\thinspace \lvert u\rvert\thinspace u
$$

- The first term (Blake–Kozeny) is the largest term at a low Reynolds number.
- The second term (Burke–Plummer) adds the kinetic-energy losses. These losses become important at the higher velocities of fast cycles and large particles (Ergun, *Chem. Eng. Prog.* 48 (1952) 89–94).
- $\rho = \sum_i c_i M_i$ is the local gas density. Thus the inertial resistance follows the pressure and the composition of the gas.

Most of the PSA literature uses the Ergun equation. Thus it is the default for new layers. Haghpanah *et al.* (2013) and the papers that use their model keep only the viscous term: for these, use Darcy (Blake–Kozeny).

At a low Reynolds number the inertial term goes to zero. Then Ergun is Darcy's law with the constant 150, not 180. Thus, in the creeping-flow limit, the Darcy (Kozeny–Carman) pressure drop is 180/150 = 1.2 times the Ergun pressure drop. A change of a layer between the two laws is a small physical change, not only a numerical change.

### Structured layers: laminar flow in channels

A layer can be a **monolith** (straight parallel channels in a honeycomb) or a **laminate** (parallel sheets with a gap between them) instead of a packed bed. To set the kind, use `layer.set_kind("monolith" | "laminate", ...)` in Python or `build::SetLayerKind(data, layer, kind)` in C++. A structured layer does not use its momentum model. The gas flows laminar through straight channels. The fully developed Hagen–Poiseuille law on the superficial velocity $u$ is

$$
-\frac{\partial P}{\partial z} = \frac{\mu}{K}\thinspace u, \qquad K = \frac{\phi\thinspace D_h^2}{2\thinspace (f\thinspace Re)}
$$

$f\thinspace Re$ is the value of the cross-section (Shah and London, *Laminar Flow Forced Convection in Ducts*, 1978). There is no inertial term ($\beta = 0$), so the face velocity uses the linear (Darcy) path below. The geometry is:

- pitch $p = 1/\sqrt{n}$, with $n$ the cell density [channels/m²];
- wall thickness $w$, sheet thickness $t$, gap $g$ and washcoat thickness $t_{wc}$;
- open width $a = p - w - 2 t_{wc}$.

| Kind | Open frontal area $\phi$ | $D_h$ | Specific surface $a_v$ | $f\thinspace Re$ |
|---|---|---|---|---|
| Monolith, square channels | $a^2/p^2$ | $a$ | $4a/p^2$ | 14.23 |
| Monolith, circular channels | $\pi a^2/(4p^2)$ | $a$ | $\pi a/p^2$ | 16 |
| Laminate | $(g - 2t_{wc})/(g + t)$ | $2(g - 2t_{wc})$ | $2/(g + t)$ | 24 |

The geometry parameters are:

| Path | Symbol | Unit | Default | Registry bounds | Kind |
|---|---|---|---|---|---|
| `layer[ID].channel_shape` | — | - | `square` (0); `circular` is 1 | — | monolith |
| `layer[ID].cell_density` | $n$ | m⁻² | 6.2 × 10⁵ (400 cpsi) | 1.55 × 10⁵ to 2.0 × 10⁶ | monolith |
| `layer[ID].wall_thickness` | $w$ | m | 1.65 × 10⁻⁴ | 5 × 10⁻⁵ to 10⁻³ | monolith |
| `layer[ID].sheet_thickness` | $t$ | m | 2 × 10⁻⁴ | 5 × 10⁻⁵ to 2 × 10⁻³ | laminate |
| `layer[ID].gap` | $g$ | m | 2 × 10⁻⁴ | 5 × 10⁻⁵ to 2 × 10⁻³ | laminate |
| `layer[ID].washcoat_thickness` | $t_{wc}$ | m | 0 (the wall is the adsorbent) | 0 to 2 × 10⁻⁴ | both |
| `layer[ID].entrance_effects` | — | - | false | — | both |

With the defaults, a monolith has $\phi \approx 0.76$.

- The open frontal area replaces the bed void fraction in all the terms that use it: the gas hold-up, the bulk density $(1-\phi)\thinspace\rho_s$, the dispersion area and the gas/solid split of heat.
- The deck checks (`CheckLayerGeometry`) refuse a geometry that has no open channel: $w + 2t_{wc} \ge p$, or $2t_{wc} \ge g$. They also refuse a cell density, a wall thickness, a sheet thickness or a gap that is not positive, and a negative washcoat thickness.
- `StructuredGeometry` and `LayerGeometrySummary` (`porous_media.h`) give the derived values: open fraction, $D_h$, $a_v$, diffusion length, channel count and washcoat fraction.
- `layer[ID].particle_diameter` stays in the registry of a structured layer, so that a change back to a packed bed keeps it. No closure that a structured layer accepts reads it.

Structured layers have their own transfer closures:

- Taylor–Aris dispersion;
- the channel film coefficients ([Transport Correlations](transport-correlations.md#film-coefficients-in-structured-layers));
- the slab linear driving force ([Kinetic Models](kinetic-models.md));
- channel conduction in the gas and the solid, and the column-wall flux through the solid ([Energy Balance](energy-balance.md#solid-conduction-in-structured-layers)).

The packed-bed correlations that read the particle diameter cause a deck error on a structured layer. These are Ruthven dispersion, Yagi–Kunii and Ruthven heat dispersion, and Dixon and Leva wall heat transfer. You can use local thermal equilibrium with a structured layer, but the deck checks give a warning that recommends LTNE.

The test `StructuredLayers.HagenPoiseuillePressureDropForEachShape` (`core/test/validation/test_structured_layers.cpp`) compares the simulated pressure drop of each shape with the closed form above.

### Solving for the velocity

The velocity is an algebraic unknown on each cell face. On a face, $A$ and $B$ are the resistances integrated over the distance between the two cell centres (refer to *Interior faces* below). There, $A$ has the unit Pa s m⁻¹ and $B$ has the unit kg m⁻³. The driving pressure difference $g$ across the face is in Pa. For a given $g$, the quadratic $g = A u + B\lvert u\rvert u$ has one physical root:

$$
u = \frac{2\thinspace g}{A + \sqrt{A^2 + 4\thinspace B\thinspace \lvert g\rvert}}
$$

This is $u = \mathrm{sign}(g)\left(-A + \sqrt{A^2 + 4B\lvert g\rvert}\right)/(2B)$, written so that it has no cancellation at a small $g$. It equals Darcy's $u = g/A$ exactly when $B = 0$ (`ErgunVelocity` in `porous_media.h`).

The solver does not use this explicit root on most faces. At a high Reynolds number the root behaves like $\sqrt{\lvert g\rvert/B}$, except within a fraction of a pascal of $g = 0$. Newton iterations on such a square-root characteristic fail at the sudden boundary changes of a PSA cycle (a bed end that closes, a valve that opens). Thus each face with an inertial resistance uses the momentum balance itself as its residual (`ErgunMomentumResidual`):

$$
r_u = u - \frac{g - B\thinspace \lvert u\rvert\thinspace u}{A} = 0
$$

- The residual is a smooth polynomial in the unknown $u$. Its slope is $(A + 2B\lvert u\rvert)/A \ge 1$, and it is continuous through flow reversal.
- The residual is linear in the pressures.
- Its solution is exactly the root above. For $B = 0$ it is the Darcy residual.

A face where neither side has an inertial resistance (two Darcy cells: Kozeny–Carman, Blake–Kozeny or a structured layer) keeps the original explicit Darcy residual. Thus Kozeny–Carman results do not change. `UpdateVelocity` and `ErgunFaceCoefficients` in `core/src/equations/adsorbent_equations.cpp` implement the face residuals.

#### Pressure and closed boundaries

On a face with an inertial resistance, a **pressure** or **closed** boundary condition replaces the implicit residual of its boundary face (`ImposeBoundaryFaceVelocity` in `core/src/boundary_conditions/boundary_conditions.cpp`). These conditions set the pressure drop of the face:

- A pressure condition sets the ghost-cell pressure so that the face is at the boundary pressure $P_{bc}$. This gives $g = 2\thinspace (P_{bc} - P_1)$ across the face, with the sign of the flow direction.
- A closed end has $g = 0$.

The face then imposes the explicit root of that $g$:

$$
r_u = u - \frac{2\thinspace g}{A + \sqrt{A^2 + 4\thinspace B\thinspace \lvert g\rvert}} = 0
$$

Here $g$ comes from the boundary value $P_{bc}$ and the first bed cell, not from the ghost pressure.

The reason: at a step switch, the boundary-face velocity must jump (a 15 bar feed face that closes, a vent that opens). With the implicit residual, the slope in $u$ changes by an order of magnitude between the old and the new velocity. For the feed face of the 8-step biogas cycle, the slope changes from approximately 33 to 1, because the inertial term is approximately 16 times the viscous term. The corrector of IDA is a Newton iteration with a Jacobian from before the jump, and it did not converge at any step size. The explicit root is linear in $u$ with slope 1, and it depends only on the first-cell pressure, which does not jump. Thus the corrector resolves the jump in one iteration. The solution is the same, so the results change only within the solver tolerance.

A Darcy face at a pressure or closed boundary keeps its Darcy residual.

#### Interior faces and layer interfaces

The solver treats a face between cells $i$ and $i+1$ as the two half-cells between the cell centres, in series. Each half-cell adds:

- its viscous resistance $\mu\thinspace \Delta z / 2K$;
- its inertial resistance $\beta\thinspace \rho\thinspace \Delta z / 2$, with $\beta = 1.75(1-\epsilon_b)/(\epsilon_b^3 d_p)$ for Ergun and $\beta = 0$ for the two Darcy laws and for a structured layer.

Each half-cell uses its own voidage, particle diameter, viscosity and density:

$$
A = \tfrac12\left(\frac{\mu_i\thinspace \Delta z_i}{K_i} + \frac{\mu_{i+1}\thinspace \Delta z_{i+1}}{K_{i+1}}\right),\qquad
B = \tfrac12\left(\beta_i\thinspace \rho_i\thinspace \Delta z_i + \beta_{i+1}\thinspace \rho_{i+1}\thinspace \Delta z_{i+1}\right)
$$

For two Darcy cells, this is exactly the harmonic-mean permeability. Thus a Darcy layer next to an Ergun layer, and an interface between two layers with different packings, have consistent face resistances.

On the two bed-end faces, the ghost cell holds the mirror values of the boundary condition, not a real gas:

- An Ergun face takes the viscosity and the density of the two halves from the first bed cell. The ghost pressure and density can jump by the full pressure swing at a step switch, and the corrector then diverged.
- A Darcy bed-end face uses the viscosity of the ghost cell for the ghost half.
- The voidage, the particle diameter, the permeability, $\beta$ and the cell width of the ghost cell are copies of the values of the first (or last) bed cell, not of a void region (`domain.cpp`).

#### Void regions

A void region (dead volume) is well mixed and has no packing resistance. The face between a void and the bed uses the resistance of the bed-side cell over its full width. That is $\mu\thinspace \Delta z / K$ and, for an Ergun layer, $\beta\thinspace \rho\thinspace \Delta z$. The optional void **resistance coefficient** (`bed.bottom_void.resistance_coefficient`, `bed.top_void.resistance_coefficient`, Pa s m⁻¹, default 0) adds in series. It is a linear term, and it applies only at the face between the void and the bed, not at the boundary face.

#### Flow boundaries

On a flow boundary, the molar flow of the streams must equal the flow through the boundary face. The face obeys the same law between the ghost cell and the first bed cell. The flow of the streams can itself depend on the face pressure (a valve or a pump). Thus the face velocity $u$ and the ghost pressure come from these two equations together:

$$
C_f(u)\thinspace A_c\thinspace u = F\big(P_{face}(u), t\big),
\qquad
P_{ghost}(u) = P_1 \pm \left(A\thinspace u + B\thinspace \lvert u\rvert\thinspace u\right)
$$

where $F$ is the total molar flow of the streams, $A_c$ is the cross-section, $C_f$ is the face concentration and $P_1$ is the pressure of the first bed cell.

- **Darcy face.** The two relations are linear, and the solver uses them as residuals.
- **Ergun face.** The face velocity can jump by a large factor at a step switch. An example is a feed step that opens a vent valve on a bed that the previous step pressurised above the downstream pressure of the valve: the face must go from zero to several m/s. Across such a jump, the slope of the implicit residual in $u$ changes by an order of magnitude, and the corrector of IDA failed.

Thus the flow boundary of an Ergun face solves the scalar face problem above for $u^\*$ inside the residual (`FlowBoundaryCondition::ImposeFlowFace`). The root find is bracketed, with Brent's method; the mismatch increases monotonically with $u$. The face then imposes

$$
r_u = u - u^\*,
\qquad
r_P = P_{ghost} - P_{ghost}(u^\*)
$$

The Jacobian block of these two residuals is the identity. $u^\*$ depends only on the state of the first bed cell (which is continuous through the switch), the ghost temperature and the time. Thus the corrector resolves the jump in one iteration. The solution is the same, so the results change only within the solver tolerance. If the face problem has no root with a positive ghost pressure (for example, a set outflow that the bed cannot supply), the solver uses the implicit residuals.

### Approach to fluidisation

The result variable `approach_to_fluidisation` is the upward pressure gradient divided by the weight of the packing less the gas:

$$
\frac{-\partial P/\partial z}{(\rho_b - \rho_g)\thinspace g}
$$

with $\rho_b$ the bulk density of the packing (with the cores of [core-shell pellets](kinetic-models.md#core-shell-pellets), *new in 0.32*), $\rho_g$ the gas density and $g$ the acceleration of gravity (`UpdateApproachToFluidisation`). Above 1, an unrestrained bed in upward flow lifts. At the end of a run, the solver gives a warning if any step of the last cycle goes above 1 (refer to [Wall Design and Operating Limits](wall-design.md#operating-limit-warnings)).

*New in 0.30.* In a [radial annulus bed](deck-file-format.md#radial-annulus-bed-shape-version-8), the gas flow is normal to gravity. The ratio is then not defined: all its values are NaN, and there is no warning.
