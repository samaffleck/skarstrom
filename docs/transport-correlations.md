## Transport Correlations

This page gives the closures of the bed model other than the isotherm and the rate model: the **axial dispersion**, the **effective axial thermal conductivity**, the **wall heat-transfer coefficients**, the **gas–particle heat transfer** of LTNE, the **film correlations** and the **molecular diffusivity**. Read [Mass Balance](mass-balance.md) and [Energy Balance](energy-balance.md) first: they show where each coefficient enters. The rate model, which also uses the film correlation and the molecular diffusivity, is on [Kinetic Models](kinetic-models.md).

The dusty-gas pore transport (Maxwell–Stefan with Knudsen diffusion and optional viscous flow) is on [Reactions](reactions.md#the-dusty_gas-mode). Only the effectiveness factor of a reaction uses it.

Each closure is a constant value or an empirical correlation. A correlation makes the coefficient follow the local velocity, temperature and gas properties.

| Closure | Set on | Python | Kind tags |
|---|---|---|---|
| Axial dispersion | each layer | `layer.set_dispersion(kind, **values)` | `constant`, `ruthven`, `taylor_aris`, `edwards_richardson`, `wakao_funazkri`, `chung_wen` |
| Axial thermal conductivity | each layer | `layer.set_heat_dispersion(kind, **values)` | `constant`, `ruthven`, `krupiczka`, `zehner_schlunder`, `channel` (`yagi_kunii`: legacy) |
| Internal (bed–wall) heat transfer | each layer | `layer.set_internal_heat_transfer(kind, **values)` | `constant`, `dixon`, `leva`, `li_finlayson`, `martin_nilles` |
| External (wall–ambient) heat transfer | each layer | `layer.set_external_heat_transfer(kind, **values)` | `constant`, `churchill_bernstein`, `churchill_chu_vertical`, `churchill_chu_horizontal`, `yang_vertical_cylinder`, `mixed_convection_vertical`, `mixed_convection_horizontal` (`holman`: legacy) |
| Gas–particle heat transfer (LTNE) | the bed | `sim.bed.set_particle_heat_transfer(kind, **values)` | `constant`, `film` |
| Film correlation (Sh and Nu) | each packed layer | `layer.film_correlation = kind` (registry `layer[ID].film_correlation`) | `wakao_funazkri`, `gunn`, `ranz_marshall`, `wilson_geankoplis` |

The parameters of a kind are registry leaves of the layer, `layer[ID].<name>` (for example `layer[ID].internal_htc`), or of the bed (`bed.particle_htc`). The kind of a closure is not a registry parameter: change it with the Python functions above or with the deck edits. `skarstrom.model_kinds()` gives each kind with its parameters, units, defaults, bounds and the layer types that accept it.

| Item | File |
|---|---|
| Kind descriptors (tags, parameters, units, defaults, bounds, layer types) | `core/src/objects/model_kinds.cpp` (`Dispersion`, `HeatDispersion`, `InternalHeatTransfer`, `ExternalHeatTransfer`, `ParticleHeatTransfer`) |
| Axial dispersion | `core/include/adsim/equations/dispersion_model.h`, `core/src/equations/dispersion_model.cpp` |
| Heat dispersion, internal and external heat transfer | `core/include/adsim/equations/heat_transfer_model.h`, `core/src/equations/heat_transfer_model.cpp`, `core/include/adsim/equations/ambient_air.h` |
| Film correlations | `core/include/adsim/equations/film_correlation.h` |
| Molecular diffusivity | `core/include/adsim/equations/binary_diffusion_model.h`, `UpdateMolecularDiffusionCoefficient` in `core/src/equations/adsorbent_equations.cpp` |
| Layer-type checks | `core/src/objects/reactor.cpp` (`Bed::PerformChecks`) |

### Symbols

| Symbol | Description | Unit |
|--------|-------------|------|
| $u$ | Superficial velocity | m s⁻¹ |
| $u_i = \lvert u\rvert/\epsilon_b$ | Interstitial velocity | m s⁻¹ |
| $\epsilon_b$ | Bed void fraction | - |
| $\phi$ | Open frontal area of a structured layer | - |
| $d_p$ | Particle diameter (for a cylinder, the extrudate diameter used as an equivalent sphere) | m |
| $D_h$ | Hydraulic diameter | m |
| $D_c$ | Column internal diameter | m |
| $d_e$ | Column external diameter | m |
| $D_{m,i}$ | Molecular diffusivity of component $i$ in the mixture | m² s⁻¹ |
| $D_{ax,i}$ | Axial dispersion coefficient of component $i$ | m² s⁻¹ |
| $\lambda$ | Effective axial thermal conductivity | W m⁻¹ K⁻¹ |
| $k_g$, $k_s$ | Gas and solid thermal conductivity | W m⁻¹ K⁻¹ |
| $\rho_g$, $\mu$, $C_{p,g}$ | Gas density, viscosity and heat capacity | kg m⁻³, Pa s, J kg⁻¹ K⁻¹ |
| $\mathrm{Re} = \rho_g\lvert u\rvert d_p/\mu$ | Particle Reynolds number (superficial velocity) | - |
| $\mathrm{Pr}$, $\mathrm{Sc}$ | Prandtl and Schmidt numbers | - |
| $h_i$, $h_o$ | Internal (bed–wall) and external (wall–ambient) heat-transfer coefficients | W m⁻² K⁻¹ |

---

## Axial Mass Dispersion

Sets the axial dispersion coefficient $D_{ax}$ in the [component mass balance](mass-balance.md).

| Kind | Layers | Per component | Parameters |
|---|---|---|---|
| `constant` | packed, structured | no | `dispersion_coefficient` [m² s⁻¹], default 0, bounds 0 to 10⁻² |
| `ruthven` | packed | yes | none |
| `taylor_aris` | structured | yes | none |
| `edwards_richardson` | packed | yes | none |
| `wakao_funazkri` | packed | yes | none |
| `chung_wen` | packed | no | none |

### Constant

Kind `constant`.

$$
D_{ax} = \text{constant}
$$

Input: **Dispersion coefficient** [m² s⁻¹] (`layer[ID].dispersion_coefficient`).

### Ruthven (1984)

Kind `ruthven`. The sum of molecular diffusion and mechanical (eddy) dispersion, for each component $i$:

$$
D_{ax,i} = 0.7\thinspace D_{m,i} + 0.5\thinspace \frac{|u|}{\epsilon_b}\thinspace d_p
$$

| Symbol | Description | Unit |
|--------|-------------|------|
| $D_{m,i}$ | Mixture-averaged molecular diffusivity of component $i$ ([below](#molecular-diffusivity-of-each-component)) | m² s⁻¹ |
| $u$ | Superficial velocity | m s⁻¹ |
| $\epsilon_b$ | Bed void fraction | - |
| $d_p$ | Particle diameter (the extrudate diameter of a cylinder, used as an equivalent sphere; [Kinetic Models](kinetic-models.md#particle-shape)) | m |

The model takes no input.

---

### Taylor–Aris (channels)

Kind `taylor_aris`. In a structured layer (monolith or laminate; see [Momentum Balance](momentum-balance.md#structured-layers-laminar-flow-in-channels)), laminar flow in straight channels spreads a solute by the velocity profile across the channel. This adds to molecular diffusion (Taylor 1953; Aris 1956). For each component $i$:

$$
D_{ax,i} = D_{m,i} + \frac{u_{ch}^2\thinspace D_h^2}{\kappa\thinspace D_{m,i}}, \qquad u_{ch} = \frac{|u|}{\phi}
$$

- $\phi$ is the open frontal area, and $D_h$ is the hydraulic diameter.
- $\kappa = 192$ for a circular tube. This is Taylor's $a^2 U^2/(48 D)$ on the radius $a = D_h/2$.
- $\kappa = 119.382$ for a square channel, on the channel side ($D_h$ equals the side). The laminar profile of a square duct has no short closed form, so this is a numerical result of Aris's theory: $1/\kappa = -\overline{(v-1)\,g}$, with $\nabla^2 g = v - 1$ and zero flux of $g$ at the walls. $v$ is the velocity divided by its mean, and the lengths are divided by the side. In the form $1 + f\,Pe^2/210$ (Lee et al. 2021, $Pe$ on the channel height), $f = 210/\kappa = 1.759$.
    - *Changed in 0.29.* Earlier versions used 192 for a square channel. That value made the velocity term 38 % too small.
- $\kappa = 840$ for parallel plates. This is Aris's $W^2 U^2/(210 D)$ on the gap $W$, with $D_h = 2W$.
- The model takes no input.
- The deck checks refuse this model on a packed layer, and refuse Ruthven's packed-bed model on a structured layer. When a layer changes to a structured kind (`build::SetLayerKind`), the engine installs this model.
- In a cell that is not a channel, the model gives $D_{ax,i} = D_{m,i}$.

### Edwards–Richardson (1968)

Kind `edwards_richardson`. A gas-phase correlation for packed beds. It changes smoothly from the molecular limit to $Pe = 2$, where Ruthven's form adds the two terms. For each component $i$:

$$
D_{ax,i} = 0.73\thinspace D_{m,i} + \frac{0.5\thinspace u_i\thinspace d_p}{1 + 9.49\thinspace D_{m,i}/(u_i\thinspace d_p)}, \qquad u_i = \frac{|u|}{\epsilon_b}
$$

This is $1/Pe = 0.73\,\epsilon_b/(Re\,Sc) + 0.5/(1 + 13 \cdot 0.73\,\epsilon_b/(Re\,Sc))$ with $Pe = u_i d_p/D_{ax}$ and $Re\,Sc = |u| d_p/D_{m}$ ($u$ superficial), as Knox et al. (2016, eqs. 10b and 11) give it. $9.49 = 13 \times 0.73$. At $u \to 0$, it gives $0.73\,D_{m,i}$. At high flow, $Pe \to 2$. Edwards and Richardson measured gas dispersion in beds of glass spheres of 0.0377–0.607 cm. The model takes no input. The deck checks refuse it on a structured layer.

### Wakao–Funazkri (1978)

Kind `wakao_funazkri`. Wakao and Funazkri reduced again the packed-bed mass-transfer data of the default film correlation, with this dispersion. Thus it is the consistent pair of that Sherwood number ([Kinetic Models](kinetic-models.md)). For each component $i$:

$$
\frac{\epsilon_b\thinspace D_{ax,i}}{D_{m,i}} = 20 + 0.5\thinspace Sc_i\thinspace Re, \qquad\text{i.e.}\qquad D_{ax,i} = \frac{20\thinspace D_{m,i}}{\epsilon_b} + 0.5\thinspace u_i\thinspace d_p
$$

with $Re\,Sc_i = |u| d_p/D_{m,i}$ ($u$ superficial). At high flow, $Pe \to 2$. **Its limit at $u \to 0$, $20\,D_{m,i}/\epsilon_b$, is much larger than molecular diffusion through the bed.** At $\epsilon_b = 0.4$, it is approximately 70 times the $0.73\,D_{m,i}$ of Edwards–Richardson. Use it in the flow range of the mass-transfer data of its fit, not in an almost stagnant bed. The model takes no input. The deck checks refuse it on a structured layer.

**Selection of a correlation.** At $u_i d_p/D_m \gg 1$, the mechanical term is the largest, and Ruthven, Edwards–Richardson and Wakao–Funazkri agree ($Pe \to 2$). They are different where the molecular term is important. Ruthven and Edwards–Richardson go to the molecular limit ($0.7$ and $0.73\,D_m$). Wakao–Funazkri goes to $20\,D_m/\epsilon_b$. Delgado (2006) reviews the measured dispersion in packed beds over the range of $Pe_m = u_i d_p/D_m$ and $Sc$. Use the review to find which form agrees with which regime.

- M. F. Edwards and J. F. Richardson, "Gas dispersion in packed beds", Chem. Eng. Sci. 23 (1968) 109–123.
- N. Wakao and T. Funazkri, Chem. Eng. Sci. 33 (1978) 1375–1384, doi:10.1016/0009-2509(78)85120-3.
- J. C. Knox, A. D. Ebner, M. D. LeVan, R. F. Coker and J. A. Ritter, "Limitations of breakthrough curve analysis in fixed-bed adsorption", Ind. Eng. Chem. Res. 55 (2016) 4734–4748, doi:10.1021/acs.iecr.6b00516 (eqs. 10a, 10b and 11: the forms used here).
- J. M. P. Q. Delgado, "A critical review of dispersion in packed beds", Heat Mass Transfer 42 (2006) 279–310, doi:10.1007/s00231-005-0019-0.

### Chung–Wen (1968): liquids

Kind `chung_wen`. A **liquid** correlation for packed beds, for a liquid mobile phase. The engine accepts it on a gas deck, but it is not a default and it is not correct for gases.

$$
\epsilon_b\thinspace Pe = 0.2 + 0.011\thinspace Re^{0.48}, \qquad\text{i.e.}\qquad D_{ax} = \frac{|u|\thinspace d_p}{0.2 + 0.011\thinspace Re^{0.48}}
$$

- $Pe = u_i d_p/D_{ax}$ is on the interstitial velocity $u_i = |u|/\epsilon_b$. $Re = \rho|u|d_p/\mu$ is on the superficial velocity $u$ (the Re of the engine).
- The fit is for fixed beds at $0.001 < Re < 10$. Outside this range, the model extrapolates.
- It reads no molecular diffusivity. Thus it has one coefficient for all components. The model takes no input.
- The deck checks refuse it on a structured layer.
- At $u \to 0$, it gives $D_{ax} \to 5\,|u|\,d_p$. Thus $D_{ax} \to 0$ with no flow: it has no molecular-diffusion floor.

The velocity and Re basis is *not confirmed* against the paper (checked: secondary sources only; the full text was not available).

- J. F. Chung and C. Y. Wen, "Longitudinal dispersion of liquid flowing through fixed and fluidized beds", AIChE J. 14 (1968) 857–866, doi:10.1002/aic.690140608.

### Molecular diffusivity of each component

The engine calculates $D_{m,i}$ in each cell (`UpdateMolecularDiffusionCoefficient` in `adsorbent_equations.cpp`). The dispersion models, the film correlations and the rate model use it.

**Gas.** $D_{m,i}$ is the mixture-averaged diffusivity of component $i$ at the composition, temperature and pressure of the cell:

$$
D_{m,i} = \frac{1 - y_i}{\sum_{j \ne i} y_j / D_{ij}}
$$

This is Wilke's equation (Blanc's law in the trace limit; [Equation of State](equation-of-state.md#molecular-diffusion-in-a-mixture)). The binary diffusivities $D_{ij}$ come from Chapman–Enskog theory and the Lennard-Jones parameters of each component.

With three or more components, the engine replaces each partner mole fraction $y_j$ with a smooth floor, $\hat y_j = \tfrac{1}{2}\left(y_j + \sqrt{y_j^2 + \delta^2}\right)$ with $\delta = 10^{-6}$. It then uses $D_{m,i} = \sum_{j \ne i} \hat y_j \big/ \sum_{j \ne i} \hat y_j / D_{ij}$.

- In a cell of pure $i$, the plain formula is $0/0$. The floor gives the unweighted harmonic mean of the $D_{ij}$.
- $D_{m,i}$ is always between the smallest and the largest $D_{ij}$, and it is a smooth function of the mole fractions.
- Where each partner has $y_j \ge 10^{-3}$, it is equal to Wilke's equation to $2 \times 10^{-7}$.
- Earlier versions gave $D_{m,i} = 0$ in a cell of pure $i$ with three or more components. All diffusion-based mass-transfer coefficients of $i$ were then 0, and $i$ did not adsorb in that cell.

The gas $D_{m,i}$ changes as $T^{3/2}/P$. Thus the coefficient increases at vacuum pressures. In a binary mixture, $D_{m,1} = D_{m,2} = D_{12}$, so the two components have one coefficient. In a pure gas, $D_{m}$ is the self-diffusivity. The components are most different in mixtures of three or more components with a light component (H₂, He), and where the molecular term is not small compared to the mechanical term (low velocity, small particles, the channels of a structured layer).

**Liquid.** On a liquid deck, $D_{m,i}$ is the [Wilke–Chang](#liquid-diffusivity-wilke-and-chang-1955) diffusivity of component $i$ in the solvent (the first component), at the temperature of the cell. It does not depend on the pressure. A value of `fluid.solute_diffusivity[<component>]` above 0 [m² s⁻¹] replaces it ([Equation of State](equation-of-state.md#liquid-fluid)).

**Use.** It is the same $D_{m,i}$ that the macropore and film resistances of the [kinetic models](kinetic-models.md) use. The Ruthven, Taylor–Aris, Edwards–Richardson and Wakao–Funazkri models use it.

- When the coefficients of the components are different, the component balance uses a corrected dispersive flux, so the total moles are conserved ([Mass Balance](mass-balance.md#dispersion-with-a-coefficient-per-component)).
- The logged **Axial Dispersion Coefficient** is the mole-fraction-weighted mean $\sum_i y_i D_{ax,i}$.
- The `constant` model always has one coefficient for all components. Use it to set a fitted or published $D_{ax}$.
- Earlier versions of the Ruthven and Taylor–Aris models used one molecular diffusivity $D_m$ for all components (the input **Molecular diffusivity**, registry path `layer[ID].molecular_diffusion_coefficient`). A deck that stored a $D_m$ loads, and the engine discards the value.

---

## Liquid diffusivity: Wilke and Chang (1955)

The diffusivity of a dilute solute A in a liquid solvent B. The C++ function is `WilkeChangDiffusivity` (`adsim/equations/binary_diffusion_model.h`). The solver uses it for the molecular diffusivity of each component of a liquid deck ([above](#molecular-diffusivity-of-each-component)), unless `fluid.solute_diffusivity[<component>]` is above 0.

$$
D_{AB} = 7.4\times10^{-8}\thinspace\frac{(\phi\thinspace M_B)^{1/2}\thinspace T}{\mu_B\thinspace V_A^{0.6}} \quad[\mathrm{cm^2\,s^{-1}}]
$$

- $M_B$ is in g mol⁻¹, $\mu_B$ in cP, and $V_A$ is the molar volume of the solute at its normal boiling point in cm³ mol⁻¹.
- The C++ function takes and returns SI base units (kg mol⁻¹, K, Pa s, m³ mol⁻¹; result in m² s⁻¹).
- The association factor $\phi$ of the solvent is 2.6 for water, 1.9 for methanol, 1.5 for ethanol and 1.0 for a solvent that does not associate.
- The usual error is approximately 10 %. It is a liquid correlation for dilute solutions.
- The factors are those that sources usually give (*not confirmed* against the paper: the full text was not available).

- C. R. Wilke and P. Chang, "Correlation of diffusion coefficients in dilute solutions", AIChE J. 1 (1955) 264–270, doi:10.1002/aic.690010222.

---

## Axial Thermal Conductivity

Sets the effective axial conductivity $\lambda$ in the [energy balance](energy-balance.md).

| Kind | Layers | Parameters |
|---|---|---|
| `constant` | packed, structured | `heat_dispersion_coefficient` [W m⁻¹ K⁻¹], default 0, bounds 0 to 100 |
| `ruthven` | packed | none |
| `krupiczka` | packed | `dynamic_coefficient`, default 0.75, bounds 0 to 2 |
| `zehner_schlunder` | packed | `dynamic_coefficient`, default 0.5, bounds 0 to 2 |
| `channel` | structured | none |
| `yagi_kunii` (legacy) | packed | none |

### Constant

Kind `constant`.

$$
\lambda = \text{constant}
$$

Input: `layer[ID].heat_dispersion_coefficient` [W m⁻¹ K⁻¹].

### Ruthven (1984)

Kind `ruthven`. The thermal analogue of the mechanical dispersion term:

$$
\lambda = 0.5\thinspace \frac{|u|}{\epsilon_b}\thinspace d_p\thinspace \rho_g\thinspace C_{p,g}
$$

It has no stagnant (no-flow) term: $\lambda = 0$ in still gas.

### Stagnant term plus dynamic term (packed beds)

Kinds `krupiczka` and `zehner_schlunder`. The effective axial conductivity of a packed bed is the sum of a stagnant (no-flow) term, conduction through the packing, and a dynamic term that increases with the flow:

$$
\lambda = k_0 + c\thinspace k_g\thinspace \mathrm{Pr}\thinspace \mathrm{Re}
$$

The kind selects the stagnant term $k_0$. The parameter `dynamic_coefficient` gives $c$ (bounds 0 to 2). The literature values are:

| $c$ | Source |
|-----|--------|
| 0.75 | Yagi and Kunii (1957). Default of `krupiczka`. |
| 0.5 | Wakao and Kaguei (1982). Default of `zehner_schlunder`. |
| $1/K_{ax}$, $K_{ax} \approx 2$ | Bauer and Schlünder (1978): $\mathrm{Pe}_0/K_{ax}$ with $\mathrm{Pe}_0 = \mathrm{Re}\thinspace\mathrm{Pr}$. The form and the constant are to be confirmed. |

`krupiczka` is the Krupiczka-type stagnant term of the correlation of Yagi and Kunii (the exact source reference is to be confirmed):

$$
\frac{k_0}{k_g} = \kappa^{n}, \qquad
n = 0.28 - 0.757 \log_{10}(\epsilon_b) - 0.057 \log_{10}\kappa, \qquad \kappa = \frac{k_s}{k_g}
$$

`zehner_schlunder` is the Zehner–Schlünder stagnant term (Zehner and Schlünder, Chem. Ing. Tech. 42 (1970) 933–941), with the deformation parameter $B$ as Bauer and Schlünder (1978) write it:

$$
\frac{k_0}{k_g} = 1 - \sqrt{1-\epsilon_b} + \frac{2\sqrt{1-\epsilon_b}}{N}
\left[\frac{(\kappa-1)B}{\kappa N^2}\ln\frac{\kappa}{B} - \frac{B+1}{2} - \frac{B-1}{N}\right]
$$

$$
N = 1 - \frac{B}{\kappa}, \qquad B = C\left(\frac{1-\epsilon_b}{\epsilon_b}\right)^{10/9}, \qquad C = 1.25
$$

- $C = 1.25$ is the value for spheres. The engine also uses it for other particle shapes.
- The model does not include radiation, gas rarefaction (Smoluchowski) or contact flattening.
- At $\kappa = B$ ($N = 0$), the bracket over $N$ has a finite limit. Near this point, the closed form loses its precision. Thus the engine sums the bracket as its series in $N$, $\sum_{k \ge 1} N^{k-1}\left[\frac{B-1}{k+2} + \frac{1}{k+1}\right]$.
- $\kappa = 1$ gives $k_0 = k_g$, and $\epsilon_b \to 1$ gives $k_0 \to k_g$.
- For example, $k_0/k_g$ = 3.643 at $\epsilon_b = 0.4$, $\kappa = 10$, and 8.887 at $\kappa = 100$.

| Symbol | Description | Unit |
|--------|-------------|------|
| $k_0$ | Stagnant (no-flow) conductivity | W m⁻¹ K⁻¹ |
| $k_g, k_s$ | Gas and solid thermal conductivity | W m⁻¹ K⁻¹ |
| $\mathrm{Pr}, \mathrm{Re}$ | Prandtl number $C_{p,g}\mu/k_g$ and particle Reynolds number $\rho_g\thinspace \lvert u\rvert\thinspace d_p/\mu$ (superficial velocity) | - |

$k_s$ is the effective solid conductivity of the layer: the solid-volume average over its solids ([Mixed Layers](mixed-layers.md#mixing-rules)).

`yagi_kunii` (Yagi and Kunii 1957) is `krupiczka` at $c = 0.75$. Decks that use it load and give the same results, bit for bit, but the engine no longer offers the kind. Use `krupiczka`.

Ruthven's correlation and the stagnant-plus-dynamic kinds are for packed beds. The deck checks refuse them on a structured layer.

Under local thermal non-equilibrium, the solid of a packed layer has no conduction term. Thus the conductivity of the selected model goes into the gas equation only. With the stagnant-plus-dynamic kinds, this includes the stagnant term $k_0$, which is conduction through the packing ([Energy Balance](energy-balance.md#local-thermal-non-equilibrium-ltne)).

### Channel conduction (structured layers)

Kind `channel`. In a monolith or laminate, the gas and the channel walls are side by side along the column. Thus axial heat flows through the two in parallel, each over its part of the cross-section. This is the parallel arrangement of the effective conductivity of a two-phase medium. It is exact for straight channels whose walls are continuous along the flow (see for example Kaviany 1995):

$$
\text{LTNE:}\quad \lambda_f = \phi\thinspace k_g, \qquad \lambda_s = (1-\phi)\thinspace k_s
$$

$$
\text{LTE:}\quad \lambda = \phi\thinspace k_g + (1-\phi)\thinspace k_s
$$

- $\phi$ is the open frontal area. $k_s$ is the effective solid conductivity of the layer (the solid-volume-weighted conductivity of its solids).
- Under local thermal non-equilibrium, $\lambda_f$ is the conductivity of the gas equation, and $\lambda_s$ conducts in the [solid energy balance](energy-balance.md#solid-conduction-in-structured-layers). Under local thermal equilibrium, the single temperature uses their sum.
- The model does not include thermal Taylor dispersion in the channels. It is small at the channel Péclet numbers of adsorption contactors.
- The model takes no input.
- The deck checks refuse it on a packed layer. When a layer changes to a structured kind (`build::SetLayerKind`), the engine installs it.

---

## Internal Heat Transfer Coefficient

The gas–wall coefficient $h_i$ in the [energy](energy-balance.md) and [wall energy](wall-energy-balance.md) balances.

| Kind | Layers | Parameters |
|---|---|---|
| `constant` | packed, structured | `internal_htc` [W m⁻² K⁻¹], default 0, bounds 0 to 10⁴ |
| `dixon` | packed | none |
| `leva` | packed | `leva_eta1`, `leva_eta2`, `leva_exp_coeff` |
| `li_finlayson` | packed | none |
| `martin_nilles` | packed | none |

### Constant

Kind `constant`.

$$
h_i = \text{constant}
$$

Input: **Heat transfer coefficient** [W m⁻² K⁻¹] (`layer[ID].internal_htc`). This is the most usual selection to fit experimental breakthrough data.

### Lumping a wall coefficient into the 1-D model

A packed-bed wall correlation gives the wall coefficient $h_w$ of a two-dimensional (radial) pseudo-homogeneous model, with a radial temperature profile in the bed. The bed model of the engine is one-dimensional, so it has no radial profile. Thus the kinds `dixon`, `li_finlayson` and `martin_nilles` put $h_w$ in series with the radial conduction resistance of the bed (effective radial conductivity $k_e$). The result is one apparent coefficient $h_i$ (Dixon 1996), with the wall Biot number $\mathrm{Bi} = h_w D_c / (2 k_e)$:

$$
\frac{1}{h_i} = \frac{1}{h_w} + \frac{D_c}{6 k_e}\cdot\frac{\mathrm{Bi} + 3}{\mathrm{Bi} + 4}
$$

$D_c$ is the column internal diameter. The radial term only adds resistance, so $h_i < h_w$, and $h_i \to h_w$ as $k_e \to \infty$. If $h_w = 0$, then $h_i = 0$. The three kinds have different $h_w$ and $k_e$:

| Kind | $h_w$ | $k_e$ |
|------|-------|-------|
| `dixon` | Dixon (below) | Dixon (below) |
| `li_finlayson` | Li and Finlayson (1977) | Dixon (below) |
| `martin_nilles` | Martin and Nilles (1993) | Zehner–Schlünder $k_0$ plus the radial dynamic term $\mathrm{Pe}_0/K_r$ |

### Dixon (1996)

Kind `dixon`. An apparent wall coefficient from a two-dimensional pseudo-homogeneous model. It puts the near-wall resistance and the effective radial bed conductivity into one 1-D coefficient. First, the wall film and stagnant contributions:

$$
h_w = \frac{k_g}{d_p}\left[2\epsilon_b + \frac{1-\epsilon_b}{\tfrac{1}{3}(k_g/k_s) + \theta_w}\right] + \frac{k_g}{d_p}\left(0.0835\thinspace \mathrm{Re}^{0.91}\right), \qquad \theta_w = 0.0024\left(\frac{D_c}{d_p}\right)^{1.58}
$$

Then the effective radial conductivity:

$$
k_e = k_g\left[\epsilon_b + \frac{1-\epsilon_b}{\tfrac{2}{3}(k_g/k_s) + 0.22\thinspace \epsilon_b^2}\right] + \frac{|u|\thinspace \rho_g C_{p,g}\thinspace d_p}{\mathrm{Pe}_H}, \qquad \mathrm{Pe}_H = 8.65\left[1 + 19.4\left(\frac{d_p}{D_c}\right)^2\right]
$$

Last, the apparent internal coefficient by the [lumping](#lumping-a-wall-coefficient-into-the-1-d-model), with the wall Biot number $\mathrm{Bi} = h_w D_c / (2 k_e)$:

$$
\frac{1}{h_i} = \frac{1}{h_w} + \frac{D_c}{6 k_e}\cdot\frac{\mathrm{Bi} + 3}{\mathrm{Bi} + 4}
$$

- $D_c$ is the column (internal) diameter, and $k_s$ is the effective solid conductivity of the layer.
- $\mathrm{Re} = \rho_g\thinspace|u|\thinspace d_p/\mu$ is the particle Reynolds number on the superficial velocity (0 if negative).
- The $|u|$ of the dynamic term of $k_e$ is the mean of the velocities at the two faces of the cell. Re uses the velocity at one face.
- The film term is valid for approximately $10 < \mathrm{Re} < 1200$.

### Leva (1947)

Kind `leva`. Leva's packed-bed wall correlation, in the form that Casas et al. (2012) use for the internal coefficient:

$$
h_i = \frac{k_g}{D_c}\thinspace \eta_1\thinspace \mathrm{Re}^{\eta_2}\thinspace \exp\negthinspace\left(-c\thinspace\frac{d_p}{D_c}\right)
$$

with $\mathrm{Re} = \rho_g\thinspace|u|\thinspace d_p/\mu$ the particle Reynolds number on the superficial velocity (0 if negative), and $D_c$ the column internal diameter.

| Symbol | Description | Default | Bounds | Parameter |
|---|---|---|---|---|
| $\eta_1$ | Reynolds coefficient | 0.813 (Leva) | 0.01 to 100 | `layer[ID].leva_eta1` |
| $\eta_2$ | Reynolds exponent | 0.90 (Leva) | 0.1 to 1.5 | `layer[ID].leva_eta2` |
| $c$ | Wall-decay coefficient | 6.0 | 0 to 20 | `layer[ID].leva_exp_coeff` |

Casas et al. fitted $\eta_1 = 41.13$ and $\eta_2 = 0.32$ to their breakthrough experiment.

### Li and Finlayson (1977)

Kind `li_finlayson`. The wall coefficient of the re-evaluation of packed-bed heat-transfer data by Li and Finlayson. The engine lumps it with the radial conductivity $k_e$ of Dixon ([above](#dixon-1996)). Li and Finlayson fitted only $h_w$. The pair with the $k_e$ of Dixon is a choice of this engine. It is not part of the source.

$$
\frac{h_w\thinspace d_p}{k_g} = 0.17\thinspace \mathrm{Re}^{0.79} \quad \text{(spheres)}, \qquad
\frac{h_w\thinspace d_p}{k_g} = 0.16\thinspace \mathrm{Re}^{0.93} \quad \text{(cylinders)}
$$

- The [particle shape](kinetic-models.md#particle-shape) of the layer selects the form.
- $\mathrm{Re} = \rho_g\thinspace|u|\thinspace d_p/\mu$ is the particle Reynolds number on the superficial velocity (0 if negative).
- The source gives a range of approximately $20 < \mathrm{Re} < 7600$ and $0.05 < d_p/D_c < 0.3$ for spheres. The constants and the ranges are to be confirmed against the paper.
- The correlation has no stagnant term. In still gas, $h_w = 0$, thus $h_i = 0$. The layer then exchanges no heat with the wall when the gas does not flow (for example, in a closed hold step). If the low-flow steps are important, use `martin_nilles` or `dixon`.

Source: C.-H. Li and B. A. Finlayson, "Heat transfer in packed beds — a reevaluation", Chem. Eng. Sci. 32 (1977) 1055–1066.

### Martin and Nilles (1993)

Kind `martin_nilles`. The wall Nusselt number of Martin and Nilles, as the VDI Heat Atlas gives it:

$$
\frac{h_w\thinspace d_p}{k_g} = \left(1.3 + 5\thinspace\frac{d_p}{D_c}\right)\frac{k_0}{k_g} + 0.19\thinspace \mathrm{Re}^{3/4}\thinspace \mathrm{Pr}^{1/3}
$$

$k_0$ is the Zehner–Schlünder stagnant bed conductivity, the same term as the [`zehner_schlunder` heat dispersion](#stagnant-term-plus-dynamic-term-packed-beds) ($C = 1.25$). The radial conductivity of the lumping is the stagnant term plus the radial dynamic term of the same model (Bauer and Schlünder 1978):

$$
k_e = k_0 + k_g\thinspace\frac{\mathrm{Re}\thinspace\mathrm{Pr}}{K_r}, \qquad K_r = 7\left[2 - \left(1 - 2\thinspace\frac{d_p}{D_c}\right)^2\right]
$$

- This pair follows the VDI Heat Atlas model of the wall Nusselt number: the same $k_0$ is in $\mathrm{Nu}_w$ and in $k_e$. The form of the radial term and the constant 7 of $K_r$ are to be confirmed against the source.
- $\mathrm{Re}$ is the particle Reynolds number on the superficial velocity (0 if negative), and $\mathrm{Pr} = C_{p,g}\mu/k_g$.
- In still gas, $h_w = (1.3 + 5\thinspace d_p/D_c)\thinspace k_0/d_p$ and $k_e = k_0$, so $h_i > 0$.
- With $\kappa = k_s/k_g = 1$, $k_0 = k_g$ and $\mathrm{Nu}_w = 1.3 + 5\thinspace d_p/D_c$.
- The constants are to be confirmed against the paper.

Sources: H. Martin and M. Nilles, "Radiale Wärmeleitung in durchströmten Schüttungsrohren", Chem. Ing. Tech. 65 (1993) 1468–1477; VDI Heat Atlas, 2nd ed. (2010), the chapter on heat transfer in packed beds with fluid flow.

**Structured layers.** The wall correlations (Dixon, Leva, Li–Finlayson, Martin–Nilles) are for packed beds (they read the particle diameter). The deck checks refuse them on a structured layer, which uses a constant $h_i$.

- When a layer changes to a structured kind, the engine replaces any of them with a constant coefficient. Its default is 0, an adiabatic contact, so set a value. A constant coefficient keeps its value.
- At the start of a run, the solver warns about a structured layer whose $h_i$ is 0 while the column wall exchanges heat (an outer coefficient $h_o > 0$, a fixed-temperature wall end or a heating medium). The warning names `layer[ID].internal_htc`.
- In a structured layer, all the bed-to-wall flux goes through the solid ([Wall Energy Balance](wall-energy-balance.md)).

---

## External Heat Transfer Coefficient

The wall–ambient coefficient $h_o$ in the [wall energy balance](wall-energy-balance.md). Like $h_i$, it is a model of each layer, and the engine evaluates it in the cells of the layer. During a step with a [heating medium](wall-energy-balance.md#heating-medium-jacket), the coefficient $h_m$ of the medium replaces it. All external kinds are accepted on packed and structured layers.

| Kind | Parameters |
|---|---|
| `constant` | `external_htc` [W m⁻² K⁻¹], default 0, bounds 0 to 10⁴ |
| `churchill_bernstein` | `external_velocity` |
| `churchill_chu_vertical`, `churchill_chu_horizontal` | none |
| `yang_vertical_cylinder` | none |
| `mixed_convection_vertical`, `mixed_convection_horizontal` | `external_velocity`, `mixed_convection_exponent` |
| `holman` (legacy) | `holman_c`, `holman_m`, `holman_n`, `external_velocity` |

### Constant

Kind `constant`.

$$
h_o = \text{constant}
$$

Input: `layer[ID].external_htc` [W m⁻² K⁻¹].

### Holman (2008)

Kind `holman` (legacy). For a new deck, use [`churchill_bernstein`](#churchill-and-bernstein-1977-cylinder-in-crossflow).

- **Why it is legacy:** the default constants are the form for turbulent flow in a pipe, not for air that crosses a column. For a small column they give a heat loss that is too low. For a column 30 mm across in air at 0.5 m/s, `holman` gives $h_o \approx 5$ W m⁻² K⁻¹ and `churchill_bernstein` gives approximately 14 W m⁻² K⁻¹.
- **Existing decks:** a deck that uses the kind loads and gives the same results. `build_kinds()` does not list the kind.
- **Custom power law:** `layer.set_external_heat_transfer("holman", ...)` continues to accept the kind, with your values of $c$, $m$ and $n$.

Forced convection of air over the outer surface of the column, as a power law in the Reynolds and Prandtl numbers of the air:

$$
h_o = \frac{\mathrm{Nu}\thinspace k_{air}}{d_e}, \qquad \mathrm{Nu} = c\thinspace \mathrm{Re}_{air}^{\thinspace m}\thinspace \mathrm{Pr}_{air}^{\thinspace n}, \qquad \mathrm{Re}_{air} = \frac{d_e\thinspace v_{ext}\thinspace \rho_{air}}{\mu_{air}}
$$

$d_e = d_i + 2\thinspace t_w$ is the external column diameter, and $\mathrm{Pr}_{air} = c_{p,air}\mu_{air}/k_{air}$. The air properties are those of dry air at one atmosphere, at the film temperature of each cell ([ambient air properties](#ambient-air-properties)). Earlier versions used fixed values at approximately 20 °C ($k_{air} = 0.0259$ W m⁻¹ K⁻¹, $\rho_{air} = 1.204$ kg m⁻³, $\mu_{air} = 1.81\times10^{-5}$ Pa s, $c_{p,air} = 1005$ J kg⁻¹ K⁻¹), for all ambient temperatures.

| Input | Default | Bounds | Parameter |
|---|---|---|---|
| External air velocity $v_{ext}$ [m s⁻¹] | 0.5 | 0 to 10 | `layer[ID].external_velocity` |
| Coefficient $c$ | 0.027 | 0.001 to 1 | `layer[ID].holman_c` |
| Reynolds exponent $m$ | 0.8 | 0.1 to 1 | `layer[ID].holman_m` |
| Prandtl exponent $n$ | 1/3 | 0.1 to 1 | `layer[ID].holman_n` |

The default constants give $\mathrm{Nu} = 0.027\thinspace\mathrm{Re}^{0.8}\mathrm{Pr}^{1/3}$. This is the form for turbulent flow in a pipe, not for a cylinder in cross-flow. To model cross-flow, use the [Churchill–Bernstein kind](#churchill-and-bernstein-1977-cylinder-in-crossflow), or set $c$ and $m$ from a cylinder correlation for the Reynolds number range of the column.

### Churchill and Bernstein (1977): cylinder in crossflow

Kind `churchill_bernstein`. Forced convection of air across the column. The column is a long cylinder of the external diameter $d_e$ in crossflow. The correlation of Churchill and Bernstein for the average Nusselt number applies over all the laminar, transition and turbulent range:

$$
\mathrm{Nu}_{d_e} = 0.3 + \frac{0.62\thinspace\mathrm{Re}_{air}^{1/2}\thinspace\mathrm{Pr}^{1/3}}{\left[1 + (0.4/\mathrm{Pr})^{2/3}\right]^{1/4}}\left[1 + \left(\frac{\mathrm{Re}_{air}}{282\,000}\right)^{5/8}\right]^{4/5}, \qquad h_o = \frac{\mathrm{Nu}_{d_e}\thinspace k_{air}}{d_e}
$$

with $\mathrm{Re}_{air} = d_e\thinspace v_{ext}\thinspace \rho_{air}/\mu_{air}$ as for Holman, and the air properties at the film temperature of each cell ([ambient air properties](#ambient-air-properties)). Each cell uses its own wall temperature, so $h_o$ changes along the column and in time.

| Input | Default | Bounds | Parameter |
|---|---|---|---|
| External air velocity $v_{ext}$ [m s⁻¹] | 0.5 | 0 to 10 | `layer[ID].external_velocity` |

- The correlation is valid for $\mathrm{Re}_{air}\thinspace\mathrm{Pr} > 0.2$. In air ($\mathrm{Pr} \approx 0.7$), this is $\mathrm{Re}_{air} > 0.3$. For a column 30 mm across at 300 K, this is an air velocity above approximately 0.16 mm/s.
- At lower velocities, $h_o$ goes to the constant term, $0.3\thinspace k_{air}/d_e$, and natural convection (not included in this kind) controls the heat loss. For still air, use a [natural-convection kind](#churchill-and-chu-1975-natural-convection).
- Example: a column 30 mm across with the wall at 310 K, in air at 300 K that crosses it at 0.1 m/s ($\mathrm{Re}_{air} \approx 186$), gives $h_o = 6.2$ W m⁻² K⁻¹. At 2 m/s on a column 0.1 m across ($\mathrm{Re}_{air} \approx 11\,000$, wall at 350 K), $h_o = 15.9$ W m⁻² K⁻¹.
- A change between `holman` and `churchill_bernstein` keeps the external velocity.

Source: S.W. Churchill, M. Bernstein, "A correlating equation for forced convection from gases and liquids to a circular cylinder in crossflow", *J. Heat Transfer* 99 (1977) 300–306. The formula above is the standard form, as in Incropera et al., *Fundamentals of Heat and Mass Transfer*, Sec. 7.4 (equation numbers in both *to be confirmed*).

### Churchill and Chu (1975): natural convection

Kinds `churchill_chu_vertical` and `churchill_chu_horizontal`. Natural convection from the column wall to still air.

A **vertical** column (`churchill_chu_vertical`) is a vertical plate whose height $L$ is the bed height (the sum of the layer lengths). The correlation of Churchill and Chu for the average Nusselt number over the plate applies for laminar and turbulent flow, at all Rayleigh numbers:

$$
\mathrm{Nu}_L = \left\{0.825 + \frac{0.387\thinspace\mathrm{Ra}_L^{1/6}}{\left[1 + (0.492/\mathrm{Pr})^{9/16}\right]^{8/27}}\right\}^2, \qquad h_o = \frac{\mathrm{Nu}_L\thinspace k_{air}}{L}
$$

A **horizontal** column (`churchill_chu_horizontal`) is a long horizontal cylinder of the external diameter $d_e$, for $\mathrm{Ra}_{d_e}$ up to approximately $10^{12}$:

$$
\mathrm{Nu}_{d_e} = \left\{0.60 + \frac{0.387\thinspace\mathrm{Ra}_{d_e}^{1/6}}{\left[1 + (0.559/\mathrm{Pr})^{9/16}\right]^{8/27}}\right\}^2, \qquad h_o = \frac{\mathrm{Nu}_{d_e}\thinspace k_{air}}{d_e}
$$

The Rayleigh number on the length $\ell$ ($L$ or $d_e$) is

$$
\mathrm{Ra}_\ell = \frac{g\thinspace\beta\thinspace|T_w - T_\infty|\thinspace\ell^3}{\nu_{air}^2}\thinspace\mathrm{Pr}, \qquad \beta = \frac{1}{T_f}, \qquad T_f = \frac{T_w + T_\infty}{2}
$$

- $T_w$ is the wall temperature of the cell, and $T_\infty$ is the ambient temperature of the bed (`bed.ambient_temperature`). $\nu_{air} = \mu_{air}/\rho_{air}$, and all air properties are at the film temperature $T_f$.
- Each cell uses its own wall temperature with the correlation for the full column. Thus $h_o$ changes along the column and in time as the wall heats and cools.
- The kinds have no parameters.

A slender vertical cylinder loses more heat than a plate of the same height, because of the curvature of its boundary layer. The plate correlation applies when $d_e/L \ge 35/\mathrm{Gr}_L^{1/4}$ (Incropera et al., Sec. 9.6.1), with $\mathrm{Gr}_L = \mathrm{Ra}_L/\mathrm{Pr}$. A usual laboratory column (1 m tall, a few centimetres across) does not meet this condition, and the model then predicts an $h_o$ that is too low. At the start of a run, the solver warns when a column with the vertical kind does not meet the condition for a wall 10 K above the ambient temperature. The warning names the [Yang vertical-cylinder kind](#yang-1985-natural-convection-from-a-vertical-cylinder), which applies at all $d_e/L$.

The model does not include radiation from the wall.

### Yang (1985): natural convection from a vertical cylinder

Kind `yang_vertical_cylinder`. Natural convection from a vertical column to still air at all height-to-diameter ratios. The column is a vertical cylinder of the bed height $L$ and the external diameter $d_e$:

$$
\mathrm{Nu}_L = \left\{\sqrt{0.36\thinspace\frac{L}{d_e}} + \sqrt{0.150\left(\frac{\mathrm{Ra}_L}{\left[1 + (0.492/\mathrm{Pr})^{9/16}\right]^{16/9}}\right)^{1/3}}\thinspace\right\}^2, \qquad h_o = \frac{\mathrm{Nu}_L\thinspace k_{air}}{L}
$$

- $\mathrm{Ra}_L$ and the air properties are as for Churchill–Chu above. The kind has no parameters.
- The formula is the vertical-plate correlation of Churchill and Chu ($0.150 \approx 0.387^2$), with the conduction term $0.825^2$ of the plate replaced by $0.36\thinspace L/d_e$.
- At small Ra, $h_o \to 0.36\thinspace k_{air}/d_e$, the conduction limit of a horizontal cylinder. Thus a slender column loses more heat than a plate of its height. For a 1 m column 30 mm across, with the wall 50 K above the air, $h_o$ is approximately 44 % above the plate value.
- When $L/d_e = 0.825^2/0.36$, the two correlations agree within 0.2 %.

Source: S.M. Yang, "General correlating equations for free convection heat transfer from a vertical cylinder", *International Symposium on Heat Transfer*, Peking, 1985, pp. 153–159. The formula here is as given by Popiel, Wojtkowiak and Bober, *Exp. Therm. Fluid Sci.* 32 (2007) 607–613, and Jaffer and Jaffer, arXiv:2512.06019 (2026). The original paper was not available to check *(to be confirmed)*.

Sources: S.W. Churchill, H.H.S. Chu, "Correlating equations for laminar and turbulent free convection from a vertical plate", *Int. J. Heat Mass Transfer* 18 (1975) 1323–1329; "Correlating equations for laminar and turbulent free convection from a horizontal cylinder", *Int. J. Heat Mass Transfer* 18 (1975) 1049–1053.

### Mixed convection: wind and buoyancy together

Kinds `mixed_convection_vertical` and `mixed_convection_horizontal`. A column in slow-moving air loses heat by natural and forced convection at the same time. The mixed-convection kinds add the two coefficients with Churchill's blend:

$$
h_o = \left(h_F^{\thinspace n} + h_N^{\thinspace n}\right)^{1/n}
$$

- $h_N$ is the natural-convection coefficient of the orientation. A **vertical** column (`mixed_convection_vertical`) uses [Yang's vertical cylinder](#yang-1985-natural-convection-from-a-vertical-cylinder) of the bed height $L$ and the external diameter $d_e$. A **horizontal** column (`mixed_convection_horizontal`) uses [the horizontal cylinder of Churchill and Chu](#churchill-and-chu-1975-natural-convection) of the external diameter.
- $h_F$ is the forced-convection coefficient of [Churchill and Bernstein](#churchill-and-bernstein-1977-cylinder-in-crossflow) on $d_e$, with the external air velocity, but without its constant term: $h_F = (\mathrm{Nu}_{CB} - 0.3)\thinspace k_{air}/d_e$.
- The blend is of $h$, not of Nu, because the two correlations use different lengths ($L$ or $d_e$ for $h_N$, $d_e$ for $h_F$).
- The two terms always add. The wind crosses the column, normal to the buoyant flow, so there is no opposing-flow form.
- The air properties are at the film temperature of each cell, for the two terms ([ambient air properties](#ambient-air-properties)).

| Input | Default | Bounds | Parameter |
|---|---|---|---|
| External air velocity $v_{ext}$ [m s⁻¹] | 0.5 | 0–10 | `layer[ID].external_velocity` |
| Blending exponent $n$ | 3 | 1–6 | `layer[ID].mixed_convection_exponent` |

**The constant 0.3 is not in $h_F$ (a modelling choice of this code).**

- The constant of Churchill and Bernstein is the conduction limit of a cylinder in still air. $h_N$ already has its own conduction limit ($0.36\thinspace k_{air}/d_e$ for Yang, the $0.60^2$ term for Churchill–Chu). If the two terms kept their constants, the stagnant conduction would count two times.
- Without the constant, $h_F \to 0$ as $v_{ext} \to 0$. Thus, with no wind, $h_o$ is exactly the natural-convection coefficient of the orientation.
- In strong wind ($\mathrm{Re}_{air} \ge 10^4$, $\mathrm{Nu}_{CB} \approx 53$ or more), $h_F$ is usually much larger than $h_N$, and $h_o$ is near the `churchill_bernstein` value. The difference depends on the column size and on the wall-to-air temperature difference. For a large column with a large temperature difference, $h_N$ is not small and $h_o$ stays clearly above `churchill_bernstein`.
- $h_o$ increases with the wind speed and with the wall-to-air temperature difference.

With $n = 3$, the usual value for crossflow over a cylinder, $h_o$ is at most approximately 26 % above the larger of the two terms ($2^{1/3}$, when they are equal). $n = 1$ is the plain sum $h_F + h_N$, the largest blend. A larger $n$ moves $h_o$ towards the larger term.

**Worked example.** A vertical column 1 m tall and 30 mm across, with the wall at 310 K, in air at 300 K that crosses it at 0.1 m/s ($\mathrm{Re}_{air} \approx 186$), $n = 3$:

| Term | $h$ [W m⁻² K⁻¹] |
|---|---|
| $h_N$, Yang vertical cylinder | 4.85 |
| $h_F$, Churchill–Bernstein without 0.3 (full value 6.18) | 5.91 |
| $h_o$, mixed convection | 6.85 |
| for comparison: the blend with the full Churchill–Bernstein value | 7.05 |
| for comparison: the full value blended with the vertical-plate (Churchill–Chu) $h_N = 3.13$ | 6.44 |

The horizontal kind gives 6.81 for the same column ($h_N = 4.77$).

Sources: S.W. Churchill, "A comprehensive correlating equation for laminar, assisting, forced and free convection", *AIChE J.* 23 (1977) 10–16, for the blend; Incropera et al., *Fundamentals of Heat and Mass Transfer*, Sec. 9.9, for the exponent $n = 3$ for transverse flow over a cylinder *(both to be confirmed)*. The removal of the constant 0.3 from $h_F$ is our choice. It is not a form from these sources.

### Ambient air properties

Holman, Churchill–Bernstein, Churchill–Chu, Yang and the mixed-convection kinds use the properties of dry air at one atmosphere (101 325 Pa), at the film temperature $T_f = (T_w + T_\infty)/2$ of each cell (`core/include/adsim/equations/ambient_air.h`):

| Property | Formula | Source |
|---|---|---|
| Viscosity $\mu_{air}$ | $1.716\times10^{-5}\thinspace (T/273)^{3/2}\thinspace \dfrac{273 + 111}{T + 111}$ Pa s | Sutherland's law (White, *Viscous Fluid Flow*, 2006) |
| Thermal conductivity $k_{air}$ | $0.0241\thinspace (T/273)^{3/2}\thinspace \dfrac{273 + 194}{T + 194}$ W m⁻¹ K⁻¹ | Sutherland's law (White 2006) |
| Density $\rho_{air}$ | $p\thinspace M_{air}/(R\thinspace T)$, $M_{air} = 0.0289647$ kg mol⁻¹ | ideal gas |
| Heat capacity $c_{p,air}$ | 1007 J kg⁻¹ K⁻¹ | Incropera et al., Table A.4, at 300 K |

The Sutherland fits agree with Table A.4 of Incropera et al. within 2 % from 300 to 400 K. (White gives approximately 2 % over a much wider range.) The constant $c_{p,air}$ is within 1 % from 250 to 400 K.

---

## Particle Heat Transfer (LTNE only)

When the [energy balance](energy-balance.md) uses **local thermal non-equilibrium (LTNE)**, the model needs a gas–particle coefficient. This is a setting of the bed, not of a layer: `sim.bed.set_particle_heat_transfer(kind, **values)`, with the kind `constant` or `film`. Under local thermal equilibrium (LTE, the default), the engine does not use this model.

The **Constant** model (kind `constant`) changes an input coefficient into a volumetric value with the specific surface area of the packing:

$$
h_p^{vol} = h_p\thinspace a_v, \qquad a_v = \frac{6(1-\epsilon_b)}{d_p}
$$

Input: **Heat transfer coefficient** $h_p$ [W m⁻² K⁻¹] (`bed.particle_htc`, default 100, bounds 1 to 10⁵).

- For a packed layer of cylindrical particles ([Kinetic Models](kinetic-models.md#particle-shape)), $a_v = 4(1-\epsilon_b)/d_p$. The film correlations continue to use $d_p$.
- For a structured layer, $a_v$ is the channel wall area per bed volume: $4a/p^2$ for a square monolith, $\pi a/p^2$ for a circular one, $2/(g+t)$ for a laminate.

The **Film** model (kind `film`) calculates the coefficient from correlations, $h_p^{vol} = h\thinspace a_v$:

- Packed layer: $\mathrm{Nu} = h\thinspace d_p/k_g$ from the [film correlation](#packed-bed-film-correlations) of the layer (default Wakao–Kaguei–Funazkri, $2 + 1.1\thinspace \mathrm{Pr}^{1/3}\mathrm{Re}^{0.6}$), with Re on the superficial velocity and $d_p$.
- Structured layer: $\mathrm{Nu} = h\thinspace D_h/k_g$, the channel value below.

When a layer changes to a structured kind, the engine sets the model to Film. When the last structured layer changes back to packed, the engine sets Constant again.

## Packed-bed film correlations

Each packed layer has one gas–particle **film correlation** (`layer[ID].film_correlation`; Python `layer.film_correlation = "gunn"`). By the heat–mass analogy, the same correlation gives the particle Nusselt number with the Prandtl number, and the Sherwood number with the Schmidt number:

- $\mathrm{Nu} = h\thinspace d_p/k_g$ goes into the **Film** gas–solid heat-transfer model (above), $h_p^{vol} = h\thinspace a_v$.
- $\mathrm{Sh} = k_f\thinspace d_p/D_m$ goes into the external-film resistance of the mass-transfer coefficient ([Kinetic Models](kinetic-models.md#resistances); for example the `haynes` preset).

In both, $\mathrm{Re} = \rho\thinspace |u|\thinspace d_p/\mu$ is on the superficial velocity $u$, $\mathrm{Pr} = c_p\thinspace\mu/k_g$, and $\mathrm{Sc} = \mu/(\rho\thinspace D_m)$ with the mole-fraction-weighted molecular diffusivity. A structured layer ignores the setting: its channels use the laminar Nu = Sh [below](#film-coefficients-in-structured-layers). The correlations are for gases, except `wilson_geankoplis` (liquids).

| Choice | Correlation ($X$ = Pr for Nu, Sc for Sh) | Limit at Re → 0 |
|---|---|---|
| `wakao_funazkri` (default) | $2 + 1.1\thinspace X^{1/3}\thinspace \mathrm{Re}^{0.6}$ | 2 |
| `gunn` | $(7 - 10\epsilon_b + 5\epsilon_b^2)(1 + 0.7\thinspace \mathrm{Re}^{0.2} X^{1/3}) + (1.33 - 2.4\epsilon_b + 1.2\epsilon_b^2)\thinspace \mathrm{Re}^{0.7} X^{1/3}$ | $7 - 10\epsilon_b + 5\epsilon_b^2$ (2 at $\epsilon_b = 1$) |
| `ranz_marshall` | $2 + 0.6\thinspace \mathrm{Re}^{1/2} X^{1/3}$ (single sphere) | 2 |
| `wilson_geankoplis` | $\dfrac{1.09}{\epsilon_b}\thinspace \mathrm{Re}^{1/3} X^{1/3}$ (**liquids**) | Re clamped at 0.0016 |

**Wakao–Funazkri (mass) and Wakao–Kaguei–Funazkri (heat).**

- The fits use packed-bed data that the authors reduced again with the axial dispersion included. This agrees with the dispersed plug-flow model of the engine.
- This is the Sherwood number that the engine has always used for the Haynes coefficient, so decks keep their results bit for bit. The engine evaluates the cube root as $X^{0.3333333}$, as before. It is different from $X^{1/3}$ by a relative $3.3\times10^{-8}\ln X$.
- The validity ranges given for these fits are approximately $3 < \mathrm{Re} < 10\,000$ for mass and $15 < \mathrm{Re} < 8\,500$ for heat. These are *not confirmed* (checked: no access to the 1978 and 1979 papers; the `ht` library documentation, which cites the book of Wakao and Kaguei, gives $3 < \mathrm{Re} < 3000$ for the heat form, which does not agree). Equation numbers: *not confirmed* (same reason).

**Gunn (1978).**

- It applies to fixed and fluidised beds over all the voidage range. At $\epsilon_b = 1$ and Re = 0, it gives the $\mathrm{Nu} = 2$ of an isolated sphere.
- The void fraction is the bed void fraction $\epsilon_b$ of the layer.
- Re is on the superficial velocity and $d_p$, the basis of the Re of the engine. Sources usually give Gunn's correlation with the superficial (empty-tube) slip velocity, which in CFD–DEM codes is $\epsilon\thinspace|u_f - u_p|$. The velocity basis is *not confirmed* against the paper (checked: Crossref metadata only; the full text was not available).
- The validity of $0.35 \le \epsilon_b \le 1$ and Re up to approximately $10^5$ is also *not confirmed* (checked: web search and the ANSYS DEM–CFD coupling help page, which give no numbers).
- At low Re in a packed bed ($\epsilon_b \approx 0.4$), its limit is $7 - 4 + 0.8 = 3.8$, above the 2 of Wakao.

**Ranz–Marshall (1952).**

- A correlation for a **single sphere** (evaporating drops), not for a packed bed. In a bed at moderate Re, it predicts coefficients that are too low.
- The engine has it so that you can reproduce papers that use it. The run log has a warning for each packed layer that selects it (a warning, not an error).
- Re is on the superficial velocity, as the papers that apply it to beds usually use.

**Wilson and Geankoplis (1966): liquids.**

- A liquid correlation: $\epsilon_b\, j_D = 1.09\,\mathrm{Re}^{-2/3}$ with $j_D = \mathrm{Sh}/(\mathrm{Re}\,\mathrm{Sc}^{1/3})$.
- The fit is for $0.0016 < \mathrm{Re} < 55$ and $165 < \mathrm{Sc} < 70\,600$ (liquids; a gas, Sc ≈ 1, is outside it).
- Re is on the superficial velocity and $d_p$, the Re of the engine.
- **Below Re = 0.0016, the engine clamps Re to that limit.** The film number does not extrapolate to 0.
- The heat form uses the same function with Pr (the heat–mass analogy). Its Pr range is outside the fit.
- The engine accepts it on a gas deck, but it is not a default.
- The Re basis and the ranges are *not confirmed* against the paper (checked: secondary sources only).

- C. R. Wilson and C. J. Geankoplis, Ind. Eng. Chem. Fundam. 5 (1966) 9–14, doi:10.1021/i160017a002.

Not included: older j-factor fits that were reduced without axial dispersion. They are not consistent with a dispersed plug-flow model.

**Sources.** Equation and table numbers: *not confirmed* (checked: the original papers were not available to this review, and no secondary source found gives them again with a citation). The DOIs and the Gunn title and page range were checked against Crossref.

- N. Wakao and T. Funazkri, "Effect of fluid dispersion coefficients on particle-to-fluid mass transfer coefficients in packed beds", Chem. Eng. Sci. 33 (1978) 1375–1384, doi:10.1016/0009-2509(78)85120-3.
- N. Wakao, S. Kaguei and T. Funazkri, "Effect of fluid dispersion coefficients on particle-to-fluid heat transfer coefficients in packed beds", Chem. Eng. Sci. 34 (1979) 325–336, doi:10.1016/0009-2509(79)85064-2.
- N. Wakao and S. Kaguei, *Heat and Mass Transfer in Packed Beds*, Gordon and Breach, 1982 (both correlations).
- D. J. Gunn, "Transfer of heat or mass to particles in fixed and fluidised beds", Int. J. Heat Mass Transfer 21 (1978) 467–476, doi:10.1016/0017-9310(78)90080-7.
- W. E. Ranz and W. R. Marshall, "Evaporation from drops", Chem. Eng. Prog. 48 (1952) 141–146 and 173–180 (no DOI).

The verification tests `FilmCorrelation.*` check the analytic limits of each correlation, hand-calculated values, the heat–mass symmetry and $h \propto 1/d_p$. They also check that the Film heat model and the Haynes coefficient both follow the selection of the layer ([Verification](verification.md)).

## Film coefficients in structured layers

In a laminar channel, the film Nusselt and Sherwood numbers have their fully developed values at constant wall temperature, $\mathrm{Nu}_T$ (Shah and London 1978), with $\mathrm{Sh} = \mathrm{Nu}$ by the heat–mass analogy:

| Channel | $\mathrm{Nu}_T = \mathrm{Sh}$ |
|---|---|
| Square | 2.976 |
| Circular | 3.657 |
| Parallel plates (laminate) | 7.541 |

When the **entrance effects** of the layer are on (`layer[ID].entrance_effects`), the engine uses the length-averaged developing-flow form of Hawthorn (1974) over the layer length $L$:

$$
\mathrm{Nu} = \mathrm{Nu}_T\left(1 + 0.095\thinspace \mathrm{Re}\thinspace \mathrm{Pr}\thinspace \frac{D_h}{L}\right)^{0.45}
$$

- For Sh, use Sc in place of Pr.
- The Reynolds number of a structured layer is the channel value $\mathrm{Re} = \rho\thinspace (|u|/\phi)\thinspace D_h/\mu$. The solver warns at the end of a run when it is above 2000 (the setting `settings.warn_channel_reynolds`), where these laminar closures stop being correct.
- The film mass-transfer coefficient is $k_f = \mathrm{Sh}\thinspace D_m/D_h$ (film resistance, [Kinetic Models](kinetic-models.md)). The film heat-transfer coefficient is $h = \mathrm{Nu}\thinspace k_g/D_h$ (the Film gas–solid model above).

**Sources** (the Shah and London table numbers, the equation number of Hawthorn and the Kaviany section are *not confirmed*: the texts were not available to this review; the results are as stated above):

- R. K. Shah and A. L. London, *Laminar Flow Forced Convection in Ducts*, Academic Press, 1978: fully developed $\mathrm{Nu}_T$ for square and circular ducts and parallel plates.
- R. D. Hawthorn, AIChE Symp. Ser. 70(137) (1974) 428: developing-flow Nu in monolith channels.
- G. I. Taylor, Proc. R. Soc. Lond. A 219 (1953) 186–203: dispersion in a tube.
- R. Aris, Proc. R. Soc. Lond. A 235 (1956) 67–77: the molecular term and the parallel-plate result.
- G. Lee, A. Luner, J. Marzuola and D. M. Harris, "Dispersion control in pressure-driven flow through bowed rectangular microchannels", Microfluid. Nanofluid. 25 (2021) 34, doi:10.1007/s10404-021-02436-9: the dispersion factor $f$ of a rectangular channel and the equations that give it.
- N. Wakao and T. Funazkri, Chem. Eng. Sci. 33 (1978) 1375–1384: the packed-bed film correlation.
- E. Glueckauf, Trans. Faraday Soc. 51 (1955) 1540–1551: the linear driving force, [Kinetic Models](kinetic-models.md).
- M. Kaviany, *Principles of Heat Transfer in Porous Media*, 2nd ed., Springer, 1995: the parallel arrangement of the effective thermal conductivity, the channel conduction model above (section *not confirmed*: book not available to check).

The verification tests `StructuredTransfer.*` check each closure against these results. They also check a parallel-passage breakthrough against the moment analysis of the LDF model. `StructuredHeat.*` check the heat closures ([Verification](verification.md)).
