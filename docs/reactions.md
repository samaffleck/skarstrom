# Reactions

This page describes heterogeneous reactions on a solid. It gives the rate laws and the rate basis, the effectiveness factor (the `thiele` and `dusty_gas` modes) and the external film. It also gives the source terms, the heat of reaction, reactions of adsorbed species, the step scope, the Python and C++ calls, and the start-up of fast reactions. Read [Mixed Adsorbent Layers](mixed-layers.md), [Mass Balance](mass-balance.md) and [Energy Balance](energy-balance.md) first.

A **reaction** belongs to an adsorbent (a solid), with its isotherm and its rate model. A catalyst is a solid with reactions, usually with an inert isotherm. To make a sorption-enhanced reactor, mix a catalyst and a sorbent in one layer by mass fraction. The engine needs nothing more.

| Item | Source file and function |
|---|---|
| Reaction, effectiveness modes, external film, heat of reaction | `core/include/adsim/objects/reaction.h`, `core/src/objects/reaction.cpp`: `Reaction::IntrinsicRate`, `Reaction::Effectiveness`, `Reaction::DustyGasModulus`, `Reaction::FilmLimitedRate`, `Reaction::HeatOfReaction` |
| Rate laws and activities | `core/include/adsim/equations/reaction_kinds.h` |
| Dusty-gas kernel | `core/include/adsim/equations/dusty_gas.h` |
| Source terms in each cell | `core/src/equations/adsorbent_equations.cpp` |
| Deck errors | `ReactionChecks` in `core/src/objects/reaction.cpp` |
| Deck warnings | `ReactionWarnings` in `core/src/solver/deck_warnings.cpp` |
| Builder and edit cascades | `core/include/adsim/objects/deck_builder.h`, `core/include/adsim/objects/deck_edit.h` |

## Rate laws and the rate basis

| Symbol | Description | Unit |
|---|---|---|
| $r$ | Intrinsic rate per kg of the solid that carries the reaction, in mol of reaction extent | mol kg⁻¹ s⁻¹ |
| $\nu_i$ | Stoichiometric coefficient of component $i$: $< 0$ for a reactant, $> 0$ for a product | – |
| $\eta$ | [Effectiveness factor](#effectiveness-factor) | – |
| $a_i$ | Activity of component $i$ (the rate basis) | bar or mol m⁻³ |
| $n_i$ | Reaction order of component $i$ | – |
| $Q$ | Reaction quotient, $\prod_i a_i^{\nu_i}$ | (activity)$^{\sum_i \nu_i}$ |
| $k(T)$, $K(T)$ | Rate constant and equilibrium constant | refer to the parameter table |
| $\mathrm{DEN}_k$, $m_k$ | LHHW denominator $k$ and its exponent | – |
| $K_{kj}$, $e_{kji}$ | Adsorption constant of term $j$ of denominator $k$, and the exponent of component $i$ in that term | – |

Component $i$ is produced at $\nu_i\,\eta\, r$ per kg of the solid that carries the reaction.

The rate laws other than `expression` use activities $a_i$. The **rate basis** (`basis`) sets the activity:

| Basis | Activity |
|---|---|
| `partial_pressure` (default) | $a_i = y_i P$ in **bar** |
| `concentration` | $a_i = y_i P/(RT)$ in mol/m³ |

The engine uses bar, not Pa, because most kinetics papers give the constants against bar.

| Rate law | Rate |
|---|---|
| `power_law` | $r = k(T) \prod_i a_i^{n_i}$ |
| `reversible_power_law` | $r = k(T) \prod_i a_i^{n_i} (1 - Q / K(T))$, $Q = \prod_i a_i^{\nu_i}$ |
| `lhhw` | $r = k(T) \prod_i a_i^{n_i} (1 - Q/K(T)) / \prod_k \mathrm{DEN}_k^{m_k}$, $\mathrm{DEN}_k = 1 + \sum_j K_{kj}(T) \prod_i a_i^{e_{kji}}$ |
| `expression` | A user expression of `T`, `P`, `c` and `p_<C>`, `c_<C>`, `y_<C>` (and `q_<C>`, `theta_<C>`, `theta_free`: refer to [Adsorbed species](#adsorbed-species)) |

All the constants that change with temperature have the Arrhenius form:

$$
k(T) = A\, e^{-E/RT}, \qquad K(T) = A_K\, e^{-E_K/RT}, \qquad K_{kj}(T) = A_{kj}\, e^{-E_{kj}/RT}
$$

| Symbol | Parameter (`adsorbent[ID].reaction[ID].rate.*`) | Description | Unit | Search range | Tunable |
|---|---|---|---|---|---|
| $A$, $E$ | `pre_exp_factor`, `activation_energy` | Rate constant | $A$: mol kg⁻¹ s⁻¹ (activity)$^{-\sum_i n_i}$, $E$: J mol⁻¹ | $A$: 0 to $10^{16}$, $E$: 0 to $3 \times 10^5$ | yes, yes |
| $n_i$ | `order[C]` | Reaction order. The default is $-\nu_i$ for reactants and 0 for products. | – | −3 to 3 | yes |
| $A_K$, $E_K$ | `equilibrium_pre_exp_factor`, `equilibrium_energy` | Equilibrium constant. You must enter it: the engine has no thermochemistry table. | $A_K$: (activity)$^{\sum_i \nu_i}$, $E_K$: J mol⁻¹ | $A_K$: $10^{-30}$ to $10^{30}$, $E_K$: $\pm 5 \times 10^5$ | $A_K$ yes, $E_K$ no |
| $m_k$ | `denominator[k].exponent` | Exponent of LHHW denominator $k$ (default 1) | – | 0 to 4 | no |
| $A_{kj}$, $E_{kj}$ | `denominator[k].adsorption[j].pre_exp_factor`, `denominator[k].adsorption[j].energy` | Adsorption constant of term $j$ of denominator $k$ | $A_{kj}$: (activity)$^{-\sum_i e_{kji}}$, $E_{kj}$: J mol⁻¹ | $A_{kj}$: 0 to $10^{10}$, $E_{kj}$: $\pm 3 \times 10^5$ | $A_{kj}$ yes, $E_{kj}$ no |
| $e_{kji}$ | `denominator[k].adsorption[j].exponent[C]` | Exponent of component $i$ in term $j$ of denominator $k$ | – | −3 to 3 | no |
| – | `reversible` | `lhhw` only: use the factor $(1 - Q/K)$ (default on) | – | – | – |
| – | `expression` | `expression` only: the rate formula | mol kg⁻¹ s⁻¹ | – | no |

The engine does not check the unit of a pre-exponential factor. An adsorbed species does not add to the unit of $A$, because its activity (a coverage) has no unit.

Notes on the rate laws:

- With $K_{kj} = A_{kj} e^{-E_{kj}/RT}$, an adsorption constant that decreases with temperature has $E_{kj} < 0$ (an adsorption enthalpy).
- With `rate.reversible` off, an `lhhw` rate has no factor $(1 - Q/K)$: $r = k \prod_i a_i^{n_i} / \prod_k \mathrm{DEN}_k^{m_k}$.
- The engine calculates the reversible factor as the difference of two monomials, $k\,[\prod_i a_i^{n_i} - K^{-1}\prod_i a_i^{n_i + \nu_i}]$, never through $Q$. Thus a zero product activity gives a finite rate.
- The engine clips each activity at 0. It floors an activity that has a negative power (refer to [Start-up of fast reactions](#start-up-of-fast-reactions)). Where the engine does not clip or floor an activity, the two forms of the reversible factor give the same value.

**Several denominators.** An `lhhw` rate has one denominator for each kind of site, numbered from 1. A new rate has one denominator, with exponent 1 and no terms ($\mathrm{DEN}_1 = 1$).

- A two-site Langmuir–Hinshelwood rate (for example, a steam-reforming rate on a metal site and a support site) is a product of two site balances, $r = k f(p) / (\mathrm{DEN}_1^{m_1}\, \mathrm{DEN}_2^{m_2})$. Give it two denominators: `rx.add_denominator()`, or `denominators=[4, 2]` in `add_reaction`.
- The alternative is one denominator that holds each cross term of the product. This is exact but long: 4 + 2 site terms expand to 14 terms.
- The activities of each denominator have the same floor as the rest of the rate. Thus a two-site rate with $p_{\mathrm{H_2}}^{-1}$ in a support-site term stays finite at zero hydrogen.
- The paths of the single-denominator layout, `rate.denominator_exponent` and `rate.adsorption[j].*`, still address denominator 1. Decks saved with one denominator load without change.

**The `expression` rate** gives $r$ in mol kg⁻¹ s⁻¹ directly, and it ignores the rate basis. Its variables:

| Variable | Description | Unit |
|---|---|---|
| `T` | Catalyst temperature | K |
| `P` | Pressure | Pa |
| `c` | Total concentration, $P/(RT)$ | mol/m³ |
| `p_<C>` | Partial pressure of C, $y_C P$ (**Pa**, not bar) | Pa |
| `c_<C>` | Concentration of C | mol/m³ |
| `y_<C>` | Mole fraction of C | – |

A partial-pressure law fitted in bar needs `p_<C>/1e5`.

**Temperature and composition.** The engine evaluates each rate with the gas composition and pressure of the cell, at the catalyst temperature. The catalyst temperature is the solid temperature under [local thermal non-equilibrium](energy-balance.md#local-thermal-non-equilibrium-ltne), and the gas temperature if not. With an [external film](#external-film), the composition is the composition at the catalyst surface.

### Other reaction parameters

| Path (`adsorbent[ID].reaction[ID].` + ...) | Description | Unit | Default | Search range | Tunable |
|---|---|---|---|---|---|
| `nu[C]` | Stoichiometric coefficient (`nu[C*]` for an adsorbed species). Change it with the edit cascades. | – | – | – | no |
| `basis` | `partial_pressure` or `concentration` | – | `partial_pressure` | – | – |
| `heat_of_reaction` | $\Delta H_\text{ref}$, per mol of extent | J mol⁻¹ | 0 | $\pm 10^6$ | yes |
| `heat_mode` | `constant` or `kirchhoff` | – | `kirchhoff` | – | – |
| `heat_reference_temperature` | $T_\text{ref}$ | K | 298.15 | 200 to 1500 | no |
| `external_film` | `none` or `correlation` | – | `none` | – | – |
| `effectiveness` | $\eta$ (only in the `constant` mode) | – | 1 | 0 to 1 | yes |
| `tortuosity` | $\tau$ (only in the `thiele` mode) | – | 3 | 1 to 10 | no |
| `viscous_flow` | Viscous flux on or off (only in the `dusty_gas` mode) | – | on | – | – |
| `adsorbent[ID].pore_structure.pore_radius` | Mean pore radius $r_p$ of the solid. 0 = not set. | m | 0 | 0 to $10^{-5}$ | yes |
| `adsorbent[ID].pore_structure.tortuosity` | Particle tortuosity of the solid (only when a reaction of the solid uses `dusty_gas`) | – | 3 | 1 to 10 | yes |
| `adsorbent[ID].pore_structure.permeability` | Effective pellet permeability $B_0$. 0 = derived. (Only when a reaction of the solid uses `dusty_gas`.) | m² | 0 | 0 to $10^{-10}$ | yes |
| `adsorbent[ID].reference_capacity[C]` | $q_{\text{ref},C}$ of an adsorbed species | mol kg⁻¹ | 1 | 0 to $10^3$ | yes |

The effectiveness mode, the key reactant, the rate kind and the step scope are structural. They are not registry values. Change them with the builder or the edit cascades.

### Checks

`ReactionChecks` examines the reactions of each solid that a layer uses, at the start of a run. These items are **errors** (the run does not start):

- a reaction without a rate law, without a reactant, or without a product.
- a species whose component is not in the deck.
- a reaction that does not balance the elements (for components with an element formula).
- a negative or non-finite pre-exponential factor; for a reversible rate, an equilibrium pre-exponential factor that is not above 0.
- a `thiele` or `dusty_gas` reaction without a key reactant, or with a key that is not a reactant.
- a `thiele` or `dusty_gas` reaction with an adsorbed species, or with a rate that reads the loading.
- a negative or non-finite pore radius or permeability of the solid.
- a `dusty_gas` reaction on a solid without a pore radius above 0, or without a finite tortuosity above 0.
- a `dusty_gas` reaction in a deck with a component that has no molar mass or no Lennard-Jones parameters.
- an `external_film` of `correlation` on a liquid deck, or on a reaction with an adsorbed species or a rate that reads the loading.
- an expression that names `q_<C>` or `theta_<C>` of a component that no reaction of the solid has as an adsorbed species.
- a reference capacity that is not finite and above 0, for an adsorbed species whose coverage a rate reads.

`ReactionWarnings` gives these **warnings** (the run starts):

- a solid with reactions that no layer uses.
- a nonzero heat of reaction in an isothermal run (the engine does not apply the heat).
- a reaction that turns gas C into adsorbed C\* on a solid whose isotherm for C is not `inert` (two parallel adsorption paths).
- a reaction whose step scope lists no step ("is active in no step").
- two `dusty_gas` reactions on one solid that share gas components, or `dusty_gas` reactions on one solid with different `viscous_flow` settings.
- an isobaric `dusty_gas` reaction (`viscous_flow` off) where $B_0 P/(\mu D^e_K) > 1$.
- notes: a reaction whose element balance the engine cannot check, and a reaction whose orders are not the elementary orders.

## Effectiveness factor

The effectiveness factor $\eta$ multiplies the intrinsic rate. There are three modes (`skarstrom.build_kinds()["effectiveness"]`):

| Mode | $\eta$ |
|---|---|
| `constant` (default) | The `effectiveness` value (default 1). |
| `thiele` | From the generalised Thiele modulus of a key reactant A, with one effective diffusivity $D_\text{eff}$. |
| `dusty_gas` | From the same modulus, with the diffusivity of A from the dusty-gas model along the composition path inside the particle. |

The two diffusion modes calculate $\eta$ in each cell. They use an isothermal particle without film resistance, and the generalised (Aris–Bischoff) modulus on the Aris length $L = V_p/S_x$ of the particle:

$$
\phi = \frac{L\,\rho_p\,|\nu_A|\,|r_s|}{\sqrt{2\displaystyle\int_{C_{A,\text{end}}}^{C_{A,s}} D_{\text{eff},A}(C_A)\, \rho_p\,|\nu_A|\, r(C_A)\, dC_A}}, \qquad
\eta = \eta_\text{shape}(\phi)
$$

| Symbol | Description | Unit |
|---|---|---|
| $\phi$ | Generalised modulus | – |
| $L$ | Aris length of the particle (table below) | m |
| $\rho_p$ | Particle density of the solid (`solid_density`) | kg m⁻³ |
| $r_s$ | Intrinsic rate at the gas state of the cell (the particle surface) | mol kg⁻¹ s⁻¹ |
| $C_{A,s}$ | Concentration of A in the gas of the cell | mol m⁻³ |
| $C_{A,\text{end}}$ | Concentration of A where the path inside the particle ends | mol m⁻³ |
| $D_{\text{eff},A}$ | Effective diffusivity of A in the particle | m² s⁻¹ |
| $\varepsilon_p$ | `particle_void_fraction` of the adsorbent | – |
| $r_p$ | `pore_structure.pore_radius` of the adsorbent (default 0 = not set) | m |

The two diffusion modes need plain pellets. With [core-shell pellets](kinetic-models.md#core-shell-pellets) *(new in 0.32)*, the deck checks give an error. Use `constant`.

**Key reactant.** The key reactant A is `key_component`. It must be a reactant of the reaction, or the deck checks give an error. Give it with `rx.set_effectiveness(mode, key_component=...)`, with `key_component=` in `add_reaction`, or as the last argument of `sim.edit.set_reaction_effectiveness`. `SetStoichiometricCoefficient` clears a key that stops being a reactant. Then give the key again.

- A reaction that runs backwards at the surface ($r_s < 0$) has the same treatment, with A as the product.
- Where the engine cannot calculate the modulus ($r_s = 0$, or $L$, $\rho_p$ or $D_\text{eff}$ not above 0), $\eta = 1$.

**Particle shape.** The shape comes from the layer of the cell. Thus a solid in two layers can have a different $\eta$ in each layer.

| Layer | $L$ | $\eta_\text{shape}(\phi)$ | Small $\phi$ |
|---|---|---|---|
| Packed spheres, radius $R = d_p/2$ | $R/3$ | $\dfrac{1}{\phi}\left[\dfrac{1}{\tanh 3\phi} - \dfrac{1}{3\phi}\right]$ | $1 - 0.6\,\phi^2$ |
| Packed cylinders, radius $R = d_p/2$ (without the end faces) | $R/2$ | $\dfrac{I_1(2\phi)}{\phi\, I_0(2\phi)}$ | $1 - \phi^2/2$ |
| Monolith or laminate (slab) | The diffusion length of the layer: the washcoat thickness, or half the wall or sheet | $\dfrac{\tanh\phi}{\phi}$ | $1 - \phi^2/3$ |

Each $\eta_\text{shape} \to 1/\phi$ at large $\phi$. For a first-order irreversible rate, the sphere gives $\eta = 3/\phi_1^2\,(\phi_1 \coth\phi_1 - 1)$ with $\phi_1 = R\sqrt{k_v/D_\text{eff}}$.

### The `thiele` mode

$$
D_{\text{eff},A} = \frac{\varepsilon_p}{\tau}\, D_{m,A}
$$

| Symbol | Description | Unit |
|---|---|---|
| $\tau$ | The `tortuosity` of the reaction (default 3) | – |
| $D_{m,A}$ | Molecular diffusivity of A in the gas of the cell ([Molecular diffusivity of each component](transport-correlations.md#molecular-diffusivity-of-each-component)) | m² s⁻¹ |

Assumptions of the `thiele` mode:

- $D_\text{eff}$ is constant inside the particle.
- The other components follow the stoichiometric line $C_j = C_{j,s} + (\nu_j/\nu_A)(C_A - C_{A,s})$, clipped at 0. Thus each component diffuses with the same effective diffusivity.
- Temperature and pressure are those of the surface.
- The model has no stoichiometric counter-diffusion.

$C_{A,\text{end}}$ is the concentration of A on that line where the rate is zero (the equilibrium, found by regula falsi). For a rate that does not change sign, it is where a concentration on the line becomes zero. The integral uses 8-point Gauss–Legendre quadrature.

**Knudsen diffusion.** Pores of 5–50 nm are partly in the Knudsen regime. In such pores, the molecular diffusivity alone gives an $\eta$ that is too high. When the `pore_structure.pore_radius` $r_p$ of the solid is above 0, the diffusivity in $D_\text{eff}$ is the Bosanquet mean of the Knudsen and molecular values. The engine calculates it in each cell at the catalyst temperature $T$:

$$
\frac{1}{D} = \frac{1}{D_{K,A}} + \frac{1}{D_{m,A}}, \qquad
D_{K,A} = \frac{2}{3}\, r_p \sqrt{\frac{8 R_g T}{\pi M_A}}, \qquad
D_\text{eff} = \frac{\varepsilon_p}{\tau}\, D
$$

- $M_A$ is the molar mass of the key reactant.
- The pore radius belongs to the solid. Thus all the reactions of the solid use it.
- A radius of 0 (the default) is "not set": $D = D_{m,A}$.
- A negative or non-finite radius is a deck error.
- The engine does not use a pore radius on a solid whose reactions all have the `constant` mode.
- On a liquid deck, the engine does not add the Knudsen term.

### The `dusty_gas` mode

The `thiele` mode gives each component the same diffusivity, and it ignores the change of the number of moles. The `dusty_gas` mode takes the transport inside the pores from the dusty-gas model (Mason and Malinauskas 1983): molecular (Stefan–Maxwell), Knudsen and viscous flux in parallel. An engine older than 0.19 reads this mode as unknown and runs the constant $\eta$ (the `effectiveness` value, default 1), without an error.

For each component $i$:

$$
\frac{N_i}{D^e_{K,i}} + \sum_{j \neq i} \frac{y_j N_i - y_i N_j}{D^e_{ij}}
= -\frac{1}{R_g T}\,\nabla p_i - \frac{y_i}{R_g T}\,\beta_i\,\nabla P, \qquad
\beta_i = \frac{B_0\, P}{\mu\, D^e_{K,i}}
$$

The effective values are $D^e_{ij} = (\varepsilon_p/\tau)\, D_{ij}$ and $D^e_{K,i} = (\varepsilon_p/\tau)\, D_{K,i}$. $D_{K,i}$ is the Knudsen formula above, with the molar mass of each component.

| Symbol | Leaf | Description | Unit |
|---|---|---|---|
| $N_i$ | – | Molar flux of component $i$ in the particle | mol m⁻² s⁻¹ |
| $\tau$ | `adsorbent[A].pore_structure.tortuosity` | Particle tortuosity (default 3, range 1–10). It belongs to the solid, not to the reaction. | – |
| $B_0$ | `adsorbent[A].pore_structure.permeability` | Effective pellet permeability. 0 (the default) gives $(\varepsilon_p/\tau)\, r_p^2/8$. Range 0 to $10^{-10}$. | m² |
| $r_p$ | `adsorbent[A].pore_structure.pore_radius` | Mean pore radius. It must be above 0. The first switch of a reaction to `dusty_gas` sets 10 nm on a solid that has no radius. | m |
| – | `adsorbent[A].reaction[R].viscous_flow` | On (the default): the full model. Off: the isobaric limit $B_0 \to \infty$, $\nabla P = 0$. | – |
| $D_{ij}$ | – | Chapman–Enskog binary diffusivities of the cell, at its pressure | m² s⁻¹ |
| $\mu$ | – | Gas viscosity of the cell, constant inside the particle | Pa s |

The tortuosity and permeability leaves exist only while a reaction of the solid uses `dusty_gas`. Such a reaction has the leaf `viscous_flow`, and it has no `effectiveness` or `tortuosity` leaf.

**Flux ratios.** In a steady particle with one reaction, each flux is a fixed multiple of the flux of A: $N_j = \alpha_j N_A$ with $\alpha_j = \nu_j/\nu_A$ ($\alpha_A = 1$, and 0 for an inert). The dusty-gas equations then give $\nabla p_i = -R_g T\, N_A\, H_i$ and $\nabla P = -R_g T\, N_A\, G$, with

$$
F_i = \frac{\alpha_i}{D^e_{K,i}} + \sum_{j \neq i} \frac{\alpha_i y_j - \alpha_j y_i}{D^e_{ij}}, \qquad
G = \frac{\sum_i F_i}{\sum_k y_k (1 + \beta_k)}, \qquad
H_i = F_i - y_i\, \beta_i\, G
$$

In the isobaric limit, $G = 0$ and $H_i = F_i - (y_i/D^e_{K,i}) \sum_k F_k / \sum_k (y_k / D^e_{K,k})$. Thus $N_A = -D_{\text{eff},A}\,\nabla C_A$ with $D_{\text{eff},A} = 1/H_A$, and the partial pressures inside the particle follow the path

$$
\frac{dp_i}{dp_A} = \frac{H_i}{H_A}
$$

**The path.** The engine integrates the path and the integral of the modulus together, from the surface state, with fixed-step classical Runge–Kutta (RK4):

1. It takes 16 steps over the range of $C_A$ of the stoichiometric line.
2. If the path did not end, it takes at most 16 more steps.
3. It finds the end inside the last step by regula falsi on the cubic Hermite interpolant of the step. Then it takes that step again, with the length up to the end.

The path ends at the first of these events:

- the rate changes sign (equilibrium).
- a component runs out.
- $H_A \le 0$. This is a guard: $\eta = 1$, and the engine reports it one time.

Other rules of the path:

- Fixed steps keep $\eta$ a smooth function of the cell state, which the Jacobian needs.
- Inerts move along the path, and $P = \sum_i p_i$.
- The engine scales $D_{ij}$ with $P_\text{surface}/P$ ($D_{ij} P$ is constant).
- $C_A = p_A/(R_g T)$ at the catalyst temperature.

Limits of a binary or trace system:

- With equal $D_{ij}$, an equimolar reaction and no Knudsen resistance, $D_{\text{eff},A} = (\varepsilon_p/\tau) D$, and the two modes agree.
- A non-equimolar reaction with equal $D_{ij}$ (isobaric) has $D_{\text{eff},A} = D^e/(1 - y_A \sum_k \alpha_k)$.
- One component has $D_\text{eff} = D^e_K + B_0 P/\mu$.
- A trace of A ($y_A \to 0$) gives the Bosanquet mean of the `thiele` mode, with Blanc's law $1/D_{A,m} = \sum_j y_j/D_{Aj}$ for the mixture.

**Limitations.**

- The particle is isothermal.
- The pores have one mean radius (no pore-size distribution).
- There is no surface diffusion and no binary friction model.
- The engine treats each reaction alone, with its own flux ratios. Two reactions of a solid that share components (for example, steam reforming and water-gas shift) each take the path that they would have alone. A deck warning names such pairs.
- [Accuracy of the effectiveness models](#accuracy-of-the-effectiveness-models) gives the error of these assumptions against an exact pellet solution.
- The mode costs 1 to 7 times the `thiele` mode for each reaction and cell (3.5 times over the three rates of a steam-reforming deck). A path that ends near the surface, near equilibrium, costs the least.

**Adsorbed species.** The two diffusion moduli have no meaning for an adsorbed reactant. Thus a reaction with an adsorbed species, or a rate that reads the loading (`q_<C>`, `theta_<C>`, `theta_free`), takes the `constant` effectiveness only.

### Accuracy of the effectiveness models

The test suite has a reference solution of the steady, isothermal pellet with the full dusty-gas model (`core/test/fixtures/pellet_reference.h`):

- It solves the balance of each gas component, $\frac{1}{\xi^s}\frac{d}{d\xi}(\xi^s N_i) = R\,\rho_p \sum_r \nu_{ri}\, r_r$, on a graded grid of finite volumes.
- The fluxes come from the full dusty-gas equations at the local state, and the total pressure changes inside the pellet.
- All the reactions of the solid run at the same time, each with its own rate law.
- The solution is extrapolated from 200 and 400 cells (Richardson). The test accepts it only when the two grids agree to $10^{-4}$.
- The reference agrees with the closed-form first-order $\eta$ of each shape to $10^{-4}$, and its mass balance closes to $10^{-12}$.
- $\eta_r$ is $\int r_r\, dV / (V\, r_r(\text{surface}))$.

The comparison of the modes with the reference used this grid (6300 points, all converged):

| Axis | Values |
|---|---|
| Reaction set | (i) butane → isobutane, first order (equal molar masses), 500 K; (ii) A → 3 B, first order, $M_B/M_A = 1/8$, 600 K; (iii) CO₂ + 4 H₂ ⇌ CH₄ + 2 H₂O, reversible power law, first order in CO₂ and H₂, 600 K; (iv) Xu–Froment steam reforming, water-gas shift and global reforming on one solid (LHHW), 800 K |
| Pore radius | 2, 5, 20, 100, 1000 nm |
| Pressure | 1, 5, 30 bar |
| Surface composition | stoichiometric feed (set iv: CH₄ : H₂O = 1 : 1 with 2 % H₂, which the negative H₂ orders need); key reactant at 1 %; half converted; 95 % of the way to equilibrium (sets iii and iv) |
| Modulus | rates scaled so that the `dusty_gas` $\phi$ of the first reaction is 0.1, 1, 3, 10 or 30 |
| Transport | full model; isobaric (`viscous_flow` off); $B_0 = 0$ (reference only) |
| Shape | sphere; also cylinder and slab for sets (i) and (iii) |

Other conditions: $\varepsilon_p/\tau = 1/6$, $\mu = 2 \times 10^{-5}$ Pa s, and the $D_{ij}$ are Chapman–Enskog values. The `thiele` mode uses the molecular diffusivity $D_{m,A}$ at the surface. "Bosanquet" adds the Knudsen term of the key reactant. The tables give $|\eta/\eta_\text{ref} - 1|$ as maximum / median over the full and isobaric points.

**Set (i)**, equimolar with equal molar masses: `thiele` + Bosanquet and `dusty_gas` agree with the reference to $10^{-8}$. The two are exact for a binary pair with equal Knudsen diffusivities. `thiele` without the Knudsen term is up to 370 % high in 2 nm pores.

**Set (ii)**, A → 3 B with a light product:

| Mode | $\phi \le 1$ | $1 < \phi < 10$ | $\phi \ge 10$ |
|---|---|---|---|
| `thiele` | 51 % / 0.79 % | 236 % / 92 % | 1140 % / 121 % |
| `thiele` + Bosanquet | 24 % / 0.21 % | 42 % / 2.8 % | 48 % / 3.0 % |
| `dusty_gas` | 4.1 % / 0.053 % | 1.6 % / 0.088 % | 0.47 % / 0.014 % |
| path frozen at the surface slopes | 4.1 % / 0.053 % | 1.6 % / 0.088 % | 0.47 % / 0.014 % |
| stoichiometric line with the dusty-gas $D_\text{eff}(C_A)$ | 4.7 % / 0.006 % | 11 % / 0.60 % | 14 % / 0.72 % |

**Set (iii)**, CO₂ methanation (reversible):

| Mode | $\phi \le 1$ | $1 < \phi < 10$ | $\phi \ge 10$ |
|---|---|---|---|
| `thiele` | 51 % / 0.65 % | 233 % / 59 % | 1510 % / 70 % |
| `thiele` + Bosanquet | 16 % / 0.21 % | 25 % / 11 % | 25 % / 12 % |
| `dusty_gas` | 2.1 % / 0.079 % | 0.72 % / 0.42 % | 0.21 % / 0.029 % |
| path frozen at the surface slopes | 2.2 % / 0.080 % | 0.99 % / 0.49 % | 0.50 % / 0.056 % |
| stoichiometric line with the dusty-gas $D_\text{eff}(C_A)$ | 16 % / 0.19 % | 25 % / 14 % | 25 % / 15 % |

For one reaction, the dusty-gas reduction is exact: the stoichiometry fixes the flux ratios. The remaining error of `dusty_gas` comes from the interpolation of the generalised modulus:

- The error is largest near $\phi = 1$, and in the stoichiometric and half-converted states, where $D_{\text{eff},A}$ changes most along the path.
- At small $\phi$, it goes to zero as $\phi^2$ (set ii, sphere: $1.5 \times 10^{-5}$, $1.4 \times 10^{-4}$ and $1.5 \times 10^{-3}$ at $\phi$ = 0.01, 0.03 and 0.1).
- At large $\phi$, it goes to zero as $1/\phi$ in spheres and cylinders, because their shape functions contain the curvature correction of a first-order rate ($1.1 \times 10^{-3}$ at $\phi = 30$, $3 \times 10^{-4}$ at 100). In a slab, it is $10^{-7}$ at $\phi \ge 30$.
- The tests assert only these limits: $10^{-4}$ at $\phi = 0.01$ and $10^{-3}$ at $\phi = 100$ in each shape, and $10^{-5}$ in a slab at $\phi \ge 30$. The values at $\phi$ = 0.1 and 30 in spheres and cylinders (up to $2 \times 10^{-3}$) are measured, not asserted.
- The frozen surface path is almost as accurate as the integrated path. The stoichiometric line with the dusty-gas $D_\text{eff}$ is not: the path, not only the diffusivity, carries the counter-diffusion.
- The viscous flux changes $\eta$ by at most 2.3 % (isobaric against full). $B_0 = 0$ against the default $B_0$ changes $\eta$ by at most 0.15 %.

**Set (iv)**, three reactions on one solid. The modes treat each reaction alone, with its own flux ratios and key reactant (CH₄, CO, CH₄):

| Reaction | Mode | $\phi \le 1$ | $1 < \phi < 10$ | $\phi \ge 10$ |
|---|---|---|---|---|
| SMR | `thiele` + Bosanquet | 85 % / 5.6 % | 112 % / 20 % | 123 % / 22 % |
| SMR | `dusty_gas` | 94 % / 6.4 % | 127 % / 37 % | 140 % / 26 % |
| SMR | one ratio for the solid (key CH₄) | 31 % / 2.6 % | 47 % / 18 % | 57 % / 19 % |
| WGS | `thiele` + Bosanquet | 51 % / 2.8 % | 69 % / 37 % | 74 % / 39 % |
| WGS | `dusty_gas` | 51 % / 2.8 % | 69 % / 38 % | 74 % / 40 % |
| WGS | one ratio for the solid (key CH₄) | 19 % / 3.0 % | 47 % / 29 % | 73 % / 32 % |
| Global | `thiele` + Bosanquet | 32 % / 5.7 % | 107 % / 12 % | 166 % / 11 % |
| Global | `dusty_gas` | 40 % / 11 % | 122 % / 38 % | 202 % / 51 % |
| Global | one ratio for the solid (key CH₄) | 45 % / 5.9 % | 52 % / 19 % | 64 % / 23 % |

Here the error comes from the coupling of the reactions, not from the transport model:

- Against a reference that runs the same reaction alone, `dusty_gas` has a median error of 0.02–2.2 % (SMR: 0.67 % at $\phi \le 1$, 0.23 % at $\phi \ge 10$).
- In the pellet, the shift and the global reaction make more hydrogen than SMR alone. With H₂ orders of −2.5 to −3.5, each rate decreases more inside the pellet than its own path predicts.
- The global reaction can run backwards inside the pellet when the shift makes CO₂. The table does not include the 140 points with $\eta_\text{ref} \le 0$.
- One flux ratio for the whole solid, $\alpha_j = \omega_j/\omega_{\text{CH}_4}$ from the net production rates $\omega$ at the surface, halves the median error of SMR. It is still not accurate. It is singular where the net production of the key reactant goes through zero. With CO as the key, the error reaches 2000 % where the net CO production at the surface is small (median 125 % where it is below 5 % of the CH₄ consumption).
- The `dusty_gas` mode is the most accurate model for one reaction. For coupled networks such as Xu–Froment, none of the three modes is accurate to better than tens of percent at $\phi > 1$.

**RK4 steps.** $M$ is the number of RK4 steps. The comparison value uses $M = 32$.

- For sets (i)–(iii), the step error of the path is below $10^{-4}$ at $M = 4$ (set ii: $6 \times 10^{-5}$ at $M = 4$, $2 \times 10^{-7}$ at $M = 16$). This is much less than the interpolation error. Thus $M = 4$ already reaches the floor.
- The stiff LHHW rates of set (iv) need more steps. The step error is at most 19 % at $M = 4$, 4.8 % at $M = 8$ and 0.7 % at $M = 16$ (medians $10^{-6}$ or less).
- The default $M = 16$ is sufficient.

**Caveats.** The reference has the same physics as the `dusty_gas` mode: the pellet is isothermal, the pores have one mean radius, and there is no surface diffusion and no film resistance. Thus the reference measures the error of the reductions inside that model. It does not measure the error of the model against a real catalyst. The slow test `PelletReferenceMap.FullGrid` writes the raw grid to `core/Results/pellet_reference/grid.csv` and these tables to `summary.md`.

## External film

By default, a rate sees the bulk gas of the cell: there is no film resistance between the gas and the catalyst. With `external_film` set to `correlation`, the engine evaluates the rate at the catalyst surface. In each cell, the surface concentration $C_{A,s}$ of the key reactant A balances the film flux against the consumption of A:

$$
k_f\, a_{v,k}\, (C_{A,b} - C_{A,s}) = -\nu_A\, \rho_{b,k}\, \eta(s)\, r(s), \qquad
k_f = \frac{\mathrm{Sh}\, D_{m,A}}{\ell}
$$

| Symbol | Description | Unit |
|---|---|---|
| $C_{A,b}$, $C_{A,s}$ | Concentration of A in the bulk gas and at the catalyst surface | mol m⁻³ |
| $k_f$ | Film mass-transfer coefficient | m s⁻¹ |
| $\mathrm{Sh}$ | The film Sherwood number of the cell: the `film_correlation` of the layer in a packed layer ([Packed-bed film correlations](transport-correlations.md#packed-bed-film-correlations)), the channel Sherwood number in a structured layer ([Film coefficients in structured layers](transport-correlations.md#film-coefficients-in-structured-layers)) | – |
| $D_{m,A}$ | Molecular diffusivity of A in the gas of the cell | m² s⁻¹ |
| $\ell$ | The particle diameter (packed), or the channel hydraulic diameter (structured) | m |
| $a_{v,k}$ | The gas–solid area per bed volume $a_v$, times the volume share of solid $k$ in the solids of the cell | m⁻¹ |
| $\rho_{b,k}$ | Bulk density of the solid that carries the reaction | kg m⁻³ |

Rules of the film model (`Reaction::FilmLimitedRate`):

- A is the key reactant, as for the [effectiveness factor](#effectiveness-factor). If the reaction has no key reactant, the engine uses the first reactant.
- The other gas components of the reaction follow A from the bulk along the stoichiometry, $C_{j,s} = C_{j,b} + (\nu_j/\nu_A)(C_{A,s} - C_{A,b})$, clipped at 0. Thus each component has the same film coefficient.
- The surface has the bulk pressure and the catalyst temperature.
- The engine evaluates $\eta$ at the surface state in each mode. Thus the film and the pore diffusion act in series.
- The engine solves the balance in each cell by regula falsi between the bulk and the point where the rate is zero on the line. A reaction that runs backwards has the same treatment, with A as the product.

For a first-order irreversible rate $r = k\,C_A$, the result is the series resistance

$$
\eta\, r_\text{obs} = \frac{C_{A,b}}{1/(\eta k) + \rho_{b,k}/(k_f a_{v,k})}.
$$

**When it is important.** The film limits the rate when $k_f a_{v,k}$ is not large compared with $\rho_{b,k}\,\eta\, k$. This occurs with fast catalysts, large particles, low flows, and at ignition. For the lean methane combustion of [Fernández et al. (2015)](#validation) at 500 °C, $k' \approx 0.06$ m³ kg⁻¹ s⁻¹ against $k_f a_v/\rho_b \approx 0.9$ m³ kg⁻¹ s⁻¹. Thus the film changes the result by less than 1 K.

**Limitations.**

- Gas decks only. On a liquid deck, `correlation` is a deck error.
- A reaction with an adsorbed species, or a rate that reads the loading, cannot have the film (deck error).
- The film belongs to each reaction. Two reactions of a solid that share a reactant each solve their own film balance.
- The film has no heat transfer term for the reaction. The heat goes to the catalyst, as without the film. Under LTNE, the [particle heat transfer](transport-correlations.md#particle-heat-transfer-ltne-only) model gives the solid–gas heat transfer.
- The cost is one scalar root for each reaction and cell, and each iteration evaluates $\eta$. With `thiele` or `dusty_gas`, this is several effectiveness evaluations for each cell.

## Source terms and heat of reaction

The reactions of solid $k$ act at the bulk density $\rho_{b,k}$ of that solid (its mass per bed volume, refer to [Mixed Adsorbent Layers](mixed-layers.md)). Component $i$ gains, per unit bed volume,

$$
S_i = \sum_k \rho_{b,k} \sum_r \nu_{r,i}\, \eta_{k,r}\, r_{k,r} \qquad [\text{mol m}^{-3}\,\text{s}^{-1}]
$$

$S_i$ goes into the [component balance](mass-balance.md) of $i$. The net $\sum_i S_i$ goes into the overall mole balance. Thus a reaction that changes the number of moles drives the velocity field, as adsorption does. Each reaction also releases

$$
Q_\text{rxn} = \sum_k \rho_{b,k} \sum_r \left(-\Delta H_r(T)\right) \eta_{k,r}\, r_{k,r} \qquad [\text{W m}^{-3}]
$$

into the [energy balance](energy-balance.md#heat-of-reaction) (the solid energy balance under LTNE). $T$ is the catalyst temperature. In an isothermal run, $Q_\text{rxn}$ is 0. $\Delta H_r$ is per mol of extent, and negative for an exothermic reaction. There are two modes (`heat_mode`):

| Mode | $\Delta H_r(T)$ |
|---|---|
| `kirchhoff` (default) | $\Delta H_\text{ref} + \sum_i \nu_i \int_{T_\text{ref}}^{T} C_{p,i}\, dT$, with the gas molar heat capacities that the energy balance uses |
| `constant` | $\Delta H_\text{ref}$ at each temperature |

$\Delta H_\text{ref}$ is `heat_of_reaction` [J mol⁻¹]. $T_\text{ref}$ is `heat_reference_temperature` (default 298.15 K). With the default mode, enter the heat of reaction at $T_\text{ref}$, not at the operating temperature.

**Real gas.** With a [cubic equation of state](equation-of-state.md#real-gas-cubic-equation-of-state) *(new in 0.21)*, the gas species go into and out of the gas with their real partial molar enthalpies. Thus the heat released uses $\Delta H_r(T) + \sum_i \nu_i \bar h_i^R$. $\bar h_i^R$ is the partial molar residual enthalpy of gas species $i$ at the state of the cell. Adsorbed species have no residual enthalpy. $\Delta H_r(T)$ is the ideal-gas heat of reaction above.

The **activities stay on the partial-pressure basis**: $a_i = y_i P$, or $y_i P/(RT)$ on the concentration basis. They are not fugacities or $y_i C$. This is an approximation at high pressure. Enter rate and equilibrium constants for the partial-pressure basis.

## Adsorbed species

A reaction can consume and produce the **adsorbed phase** of its own solid. Write the species as the component name followed by `*`: `"CarbonDioxide*"` is CO₂ adsorbed on the solid that carries the reaction.

- An adsorbed species stays on that solid. A mixed layer has no spillover between solids.
- A component name cannot end in `*`.

An adsorbed species is a source in the loading balance of its solid $k$:

$$
\frac{\partial q_{k,C}}{\partial t} = J_{k,C} + R_{k,C}, \qquad R_{k,C} = \sum_r \nu_{r,C^*}\, \eta_{k,r}\, r_{k,r} \qquad [\text{mol kg}^{-1}\,\text{s}^{-1}]
$$

| Symbol | Description | Unit |
|---|---|---|
| $q_{k,C}$ | Loading of C on solid $k$ | mol kg⁻¹ |
| $J_{k,C}$ | Transfer flux of the rate model and isotherm of the pair (refer to [Kinetic Models](kinetic-models.md)) | mol kg⁻¹ s⁻¹ |
| $R_{k,C}$ | Reaction source of the loading | mol kg⁻¹ s⁻¹ |
| $q_{\text{ref},C}$ | Reference capacity of C on the solid | mol kg⁻¹ |
| $\theta_C$ | Coverage, $q_C / q_{\text{ref},C}$ | – |

- When the isotherm of the pair is `inert`, there is no transfer flux ($J = 0$). The loading changes only through the reactions (a **reaction-only loading**). Such a pair is an unknown of the run only when a reaction of the solid names its adsorbed species, and the engine then ignores its rate model. The registry then lists none of its `kinetics[<C>].*` entries, and the deck view shows none.
- With another isotherm, $J$ and $R$ add: physisorption and the reaction run in parallel. The deck checks give a warning for this.

The source of component $i$ in the gas balances becomes its net generation over the two phases:

$$
S_i = \sum_k \rho_{b,k} \sum_r \left(\nu_{r,i} + \nu_{r,i^*}\right) \eta_{k,r}\, r_{k,r},
$$

Thus the gas sees $-\rho_b J + \rho_b \nu_{\text{gas}}\, \eta\, r$. The reaction KPIs, the logged `reaction_source`, the reaction generation and the mass-balance CSS tests read $S_i$. Thus they count what the reactions put on the solid. The element balance treats $C^*$ as $C$. A reaction such as $\mathrm{CO_2^* \rightarrow CO_2}$ is valid: a reactant and a product in either phase are sufficient.

**Rates.** In the `power_law`, `reversible_power_law` and `lhhw` kinds, the activity of $C^*$ is its **coverage** $\theta_C = q_C / q_{\text{ref},C}$ on either basis. The engine clips it at 0, and floors it at $10^{-10}$ (`kMinCoverage`) when it has a negative power.

- The orders and exponents of adsorbed species are ordinary registry leaves: `rate.order[CarbonDioxide*]`, `nu[CarbonDioxide*]`, `rate.denominator[k].adsorption[j].exponent[CarbonDioxide*]`.
- The unit of the rate constant sums the gas orders only.
- These kinds have no vacancy species. To write a rate with $(1 - \sum \theta)$, use the `expression` kind. It has these extra variables for each adsorbed species of the solid:

| Variable | Description | Unit |
|---|---|---|
| `q_<C>` | Loading of C on the solid of the reaction | mol kg⁻¹ |
| `theta_<C>` | Coverage $q_C / q_{\text{ref},C}$ | – |
| `theta_free` | $\max(0,\ 1 - \sum_C \theta_C)$ over the adsorbed species of the solid | – |

A user variable with the same name has priority. An expression that names `q_<C>` or `theta_<C>` of a component that no reaction of the solid has as an adsorbed species is a deck error.

**Reference capacity.** Each adsorbed species of a solid has a reference capacity $q_{\text{ref},C}$, `adsorbent[ID].reference_capacity[C]` [mol kg⁻¹] (default 1, tunable).

- The first reaction of the solid that names $C^*$ makes the capacity. The engine removes it when the last reaction stops naming $C^*$.
- It is an expression. Thus a capacity that changes with temperature can be a user variable.
- A capacity that is not above 0, for a species whose coverage a rate reads, is a deck error.

**Effectiveness.** The Thiele and dusty-gas moduli have no meaning for an adsorbed reactant. A reaction with an adsorbed species, or a rate that reads the loading, takes the `constant` effectiveness only.

**Heat.** Enter $\Delta H_r$ per mol of extent with the adsorbed species in their adsorbed state: $\Delta H_r(\text{ads}) = \Delta H_r(\text{gas}) + \sum_C \nu_{C^*} \Delta H_{\text{ads},C}$.

- The heat of adsorption multiplies the transfer flux $J$ only. Thus the engine does not also charge a desorption heat to a reaction that consumes $C^*$.
- Under `kirchhoff`, an adsorbed species takes the adsorbed-phase heat capacity of the energy balance: $\Delta C_p = \sum_i \nu_i C_{p,i} + \sum_C \nu_{C^*} C_{pa,C}$ (`fluid.adsorbed_heat_capacity_mode`).

**Outputs.** Each (solid, adsorbed species) pair logs $R_{k,C}$ as `"<C> Reaction Loading Source (<solid>)"` (a CSV file of `save_logs`). The loading itself is the usual adsorbed concentration of the solid. `sim.coverage(adsorbent, component)` divides it by the reference capacity.

**Example.** This is a dual-function material (DFM) for CO₂ capture and methanation, after the coverage form of its literature model. CO₂ adsorbs at $k_1 C_\mathrm{CO_2} \theta_\text{free}$, and the adsorbed CO₂ reacts with hydrogen. The solid has no isotherm. Thus each change of its coverage is a reaction.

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

To add one adsorbed entry at a time, give `phase="adsorbed"` (or the `*` key) to `sim.edit.set_stoichiometric_coefficient`. In C++, `SetStoichiometricCoefficient` takes a `Phase` (`Phase::Gas` or `Phase::Adsorbed`). The deck view writes each stoichiometry entry with its `"phase"` (`"gas"` or `"adsorbed"`) and the plain component name.

## Reactions in some steps only

By default, a reaction runs in each step of the cycle. A reaction can instead run in a list of steps. Outside these steps, its rate is 0 for each rate kind. It adds no generation, no heat and no loading source there, and its logged rate is 0.

Use this when the literature model changes the rate expression from step to step. A dual-function material for capture and methanation is an example. CO2 uptake runs only in adsorption, the Temkin desorption only in the purge, and the hydrogen-assisted release only in the hydrogenation. If the uptake stays on in the hydrogenation step, it can cancel a large part of the release.

Rules of the step scope:

- The scope holds step IDs, not names or positions. A rename or a new order of the steps does not change it.
- `RemoveStep` removes the ID from each scope. `DuplicateStep` adds the copy to each scope that lists the original.
- A scope that lists no step gives the warning "reaction X is active in no step".
- The integrator starts again at each step boundary. Thus the switch is not a discontinuity inside one integration.
- In cycle 0, the engine learns the Jacobian pattern again in each step. Thus a reaction that starts in a later step gets its couplings in that step.

The scope is structural. It is not a registry value, and it has no `--set` path. Change it with these calls:

| Call | Effect |
|---|---|
| `SetReactionStepScope` (`sim.edit.set_reaction_step_scope`) | Switches between `all` and `listed`. A switch from `all` to `listed` lists each step, so the run does not change. |
| `SetReactionStepActive` (`sim.edit.set_reaction_step_active`) | Adds or removes one step, and makes the scope `listed`. |
| `rx.set_steps` (Python) | Sets the list of steps, or `None` for each step. |

The cascades refuse an unknown step, reaction or solid, and then they do not change the deck. The deck view gives each reaction `"step_scope"` (`"all"` or `"listed"`) and `"steps"` (the step IDs).

!!! warning "Older engines"
    An engine older than 0.19 does not know the scope. It drops the scope when it loads the deck, and the reaction then runs in each step. Do not run a deck with a scope on an older engine.

## Building reactions in Python

Make the structure with `ads.add_reaction(name, nu, kind=, basis=, effectiveness=, key_component=, adsorption_terms=, denominators=)`. Then set each value through the returned `Reaction` object. The values are the registry paths `adsorbent[ID].reaction[ID].*`.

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

A two-site rate takes one denominator for each site. Here the metal site has two terms and the support site has one ($K\, p_\mathrm{H_2O}/p_\mathrm{H_2}$):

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

One switch gives a film between the gas and the catalyst ([External film](#external-film)):

```python
wgs.external_film = "correlation"
print(sim.get(wgs.path("external_film")))   # 1 (correlation; 0 is none)
```

The SMR heat of reaction, 206 100 J mol⁻¹, is the standard value at 298.15 K. With the default `kirchhoff` mode, the engine corrects it to the bed temperature (800 K here) through the gas heat capacities. Thus do not enter it at 800 K.

The structure setters of a `Reaction` replace the old structure. A new rate law keeps the parameters that it shares with the old one.

| Call | Effect |
|---|---|
| `ads.add_reaction(name, nu, kind="power_law", basis=None, effectiveness=None, key_component=None, adsorption_terms=0, denominators=None, **values)` | Makes a reaction. `kind` is one of `skarstrom.build_kinds()["reaction_rate"]`. `adsorption_terms` adds terms to denominator 1 of an `lhhw` rate. `denominators` gives one denominator for each entry, with that number of terms (not with `adsorption_terms`). `values` set fields such as `heat_of_reaction`. |
| `rx.set_kind(kind)` | Sets a new rate law. |
| `rx.set_stoichiometry({component: nu})` | Replaces the stoichiometry. |
| `rx.set_basis("partial_pressure" \| "concentration")` | Sets the activity of the rate. |
| `rx.set_effectiveness("constant" \| "thiele" \| "dusty_gas", key_component=None)` | Sets the effectiveness model. `"thiele"` and `"dusty_gas"` need a reactant of the reaction as `key_component`. Without one, the call raises `ValueError`. |
| `rx.external_film = "correlation"` | Sets the [external film](#external-film) between the gas and the catalyst. `"none"` (the default) evaluates the rate at the bulk gas. |
| `rx.add_denominator()` / `rx.remove_denominator(k)` | The denominators of an `lhhw` rate (one for each kind of site), numbered from 1. You cannot remove the last one. |
| `rx.add_adsorption_term(denominator=1)` / `rx.remove_adsorption_term(j, denominator=1)` | The terms of a denominator of an `lhhw` rate, numbered from 1. |
| `rx.set_steps(["Adsorption", ...])` / `rx.set_steps(None)` | Runs the reaction only in these steps (names, IDs or step objects), or in each step (`None`). An empty list runs it in no step and gives a warning. |
| `rx.steps` | The names of the steps of the scope, in cycle order, or `None` for each step. |
| `ads.remove_reaction(reaction)` | Removes a reaction. The engine does not use the ID again. |
| `ads.reactions` | The reactions: `ads.reactions["SMR"]`, `ads.reactions.by_id(1)`. |

`skarstrom.to_script(sim)` writes the reactions, their step scopes (by step name), their rate-law values, their denominators and their adsorption terms. The script gives the same deck. The raw operations (`sim._build("add_reaction", ...)`) are the C++ functions of `adsim/objects/deck_builder.h`. The reaction KPIs are in [Performance Metrics](performance-metrics.md).

## Editing reactions from a front end

A front end (or a script) that edits a deck one change at a time uses the edit cascades of `adsim/objects/deck_edit.h`. Each cascade takes simple arguments (the adsorbent ID of the solid, the reaction ID, a name, one coefficient, a kind). Thus each cascade can be one operation of an editor.

- You set the stoichiometry one entry at a time.
- A refused edit raises `ValueError` with the message of the engine, and it changes nothing.
- Set the values (rate constants, orders, exponents, heats of reaction) through the registry, as usual.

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
| `AddReaction` (`add_reaction(adsorbent, name="", kind="power_law")`) | Makes a reaction with an empty stoichiometry, the partial-pressure basis and a constant effectiveness. An empty name gives "Reaction N". If the solid already has the name, the cascade makes it unique. Returns the reaction ID. |
| `RemoveReaction` (`remove_reaction`) | Removes a reaction. The engine does not use the ID again. |
| `RenameReaction` (`rename_reaction`) | Refused for an empty name, or for a name of another reaction of the solid. |
| `SetReactionKind` (`set_reaction_kind`) | Sets a new rate law. The parameters that the two kinds share keep their values. |
| `SetStoichiometricCoefficient` (`set_stoichiometric_coefficient`) | Sets one coefficient. A new entry gets the default order ($-\nu$ for a reactant, 0 for a product). A changed coefficient keeps the order. 0 removes the entry and its order. If the Thiele key reactant stops being a reactant, the cascade clears the key. Refused for a component that the deck does not have. `phase="adsorbed"` sets the entry of the adsorbed species, and it adds or removes its reference capacity. Refused on a Thiele reaction. |
| `SetReactionBasis` (`set_reaction_basis`) | `partial_pressure` or `concentration`. |
| `SetReactionEffectiveness` (`set_reaction_effectiveness(adsorbent, reaction, mode, key_component="")`) | `constant`, `thiele` or `dusty_gas`. Refused for a key that is not a reactant. Refused for `thiele` or `dusty_gas` on a reaction with an adsorbed species or a rate that reads the loading. Give the key for `thiele` and `dusty_gas`: the cascade accepts an empty key, but the deck checks then refuse the deck. |
| `SetReactionStepScope` (`set_reaction_step_scope(adsorbent, reaction, "all" \| "listed")`) | The steps of the reaction: each step, or the listed steps. |
| `SetReactionStepActive` (`set_reaction_step_active(adsorbent, reaction, step, active=True)`) | Runs the reaction in a step, or not. The scope becomes `listed`. Refused for an unknown step. |
| `AddReactionDenominator` / `RemoveReactionDenominator` | The denominators of an `lhhw` rate, from 1. You cannot remove the last one. |
| `AddReactionAdsorptionTerm` / `RemoveReactionAdsorptionTerm` | The terms of denominator `k`, from 1. |

The cascades for LHHW refuse a rate that is not `lhhw`. The reaction KPIs name components, not reactions. Thus these edits do not change the KPIs. When you remove a component, the engine removes it from the reaction KPIs.

## Start-up of fast reactions

A catalyst frequently converts much more than the flow brings. A steam-reforming catalyst at 450 °C can convert 10<sup>4</sup> to 10<sup>6</sup> times the methane fed. Thus the gas reaches equilibrium within microseconds after it touches the catalyst. This is stiff. The integrator (BDF) uses long steps on a stiff problem only when its iteration matrix holds the coupling of the reaction correctly.

Start-up is the most difficult case. A bed that holds no product yet (for example, steam and argon before a methane feed) has components whose mole fractions are much less than their absolute tolerance (10<sup>-8</sup>): the products, and the reactants ahead of their front. Three facts then interact:

- The rate laws clip each activity at 0, and they floor an activity that has a negative power (`kMinActivityBar`, 10<sup>-10</sup> bar; `kMinActivityConcentration`, 10<sup>-6</sup> mol/m³).
- Several kinetics raise a product to a negative power (H<sub>2</sub> at −2.5 in the Xu–Froment steam-reforming rate).
- The difference quotients of the Jacobian perturb each mole fraction by its error weight, approximately 10<sup>-8</sup>, in the direction in which it moves.

For a mole fraction much less than the perturbation:

- A mole fraction that decreases is perturbed below zero, where the engine clips the rate. Thus even the slope of a linear term is too small, by the ratio of the mole fraction to the perturbation.
- A power below 1 has an unbounded slope at zero. The secant across 10<sup>-8</sup> is much flatter than the tangent (25 times for y<sup>−2.5</sup> at y = 10<sup>-9</sup>).

The Newton iteration then does not converge on the fast reaction, and the integrator keeps its step at the time scale of the reaction. A run that should take a second then takes minutes, or fails with "too much work".

Thus the engine gives a special treatment in the Jacobian to the mole fraction of each component that a reaction in the cell uses (its stoichiometry, an order or an exponent of its rate law):

- The engine perturbs it away from zero when the usual perturbation would cross zero.
- When the rate raises it to a power below 1, the engine perturbs it by 10<sup>-4</sup> of its own value (or of the mole fraction of the activity floor, for a negative power) when that perturbation is smaller.
- Decks without reactions, and all other unknowns, keep the usual perturbation bit for bit.
- The `expression` kind cannot report its powers. Thus the engine only perturbs its components away from zero.

The test case is a Xu–Froment steam-reforming bed (`core/test/integration/test_reaction_startup.cpp`): three reversible LHHW rates, 3.94 % CH<sub>4</sub>, steam to carbon 4, 0.1 % H<sub>2</sub> in argon, at 450 °C and 1.5 bar, a 4.2 cm bed fed for 1200 s. The bed starts with steam and argon only:

| Start | Wall time | Steps | Newton convergence failures |
|---|---|---|---|
| Steam and argon, usual perturbation (0.8) | 52 s | 11 600 | 5 522 |
| Steam and argon, reaction treatment | 0.7 s | 509 | 20 |
| Gas at the equilibrium of the feed | 0.23 s | 123 | 0 |

The outlet methane conversion before breakthrough is the same from the two starts. It is equal to the gas-phase equilibrium of the feed (0.529).

### When the step still collapses

When a reaction still holds the step much below the time scale of the flow, the run-health warning [`REACTION_STIFF`](run-health.md#reaction_stiff) names the reaction and the component whose near-zero mole fraction causes it. Remedies, from the least intrusive:

1. **Start the bed nearer to the state of the reaction.** Give the initial gas (`initial.y[<Component>]`) a small quantity of the product that the warning names. Alternatively, set the initial gas to the gas-phase equilibrium of the feed at the temperature and pressure of the bed: the first breakthrough is then the reacted gas immediately. Decks of fast reforming catalysts that fail from a bed without product run in seconds from the equilibrium gas.
2. **Put a trace of the product in the feed.** 0.1 % H<sub>2</sub> in a reformer feed is common practice for this reason.
3. **Examine the rate law.** A negative order on a component that is absent at the inlet makes the rate increase without limit as the component goes to zero, up to the activity floor. Make sure that the orders, the denominator exponents and the units of the constants (bar, not Pa, on the partial-pressure basis) are those of the source.

## Validation

The validation of the reaction models uses the reverse-flow catalytic oxidation of lean methane of Fernández et al. (2015): the light-off of a Pd monolith catalyst, the axial temperature profiles of a bench reverse-flow reactor, and its ignition/extinction map. Refer to [Validation](validation.md#fernandez-2015). The steady catalytic bed is the bundled example `Fernandez2015_LightOff`.

The validation of the reactions of the adsorbed phase and of the step scope uses the cyclic CO<sub>2</sub> capture and methanation on a NiRu–Ca/Al dual-function material of Dolat et al. (2025): the CO<sub>2</sub> breakthrough at 380 °C, and the CH<sub>4</sub>, H<sub>2</sub>O and CO<sub>2</sub> outlet of the hydrogenation step at 220, 300 and 380 °C. Refer to [Validation](validation.md#dolat-2025). The chained three-step cycle is the bundled example `Dolat2025_DFM_Cycle`.
