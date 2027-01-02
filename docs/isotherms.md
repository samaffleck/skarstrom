## Isotherm Models

This page gives each isotherm kind of the engine: its equation, its parameter names and units, and the limits of its implementation. It also describes the mixing rule (IAST), the pressure basis (partial pressure or fugacity), isotherm hysteresis and the kinds that a liquid deck accepts. Read [Model Conventions](model-conventions.md) first if you compare with another model. The rate at which the loading moves towards the isotherm is on [Kinetic Models](kinetic-models.md). To fit a kind to data, see [Isotherm Fitting](isotherm-fitting.md).

The **isotherm** gives the equilibrium loading $q_i^*$ of a component as a function of the local state: the pressure and composition of the gas in the cell, and the temperature of the solid. The [rate model](kinetic-models.md) moves the actual loading $q_i$ towards $q_i^*$.

Each component of each adsorbent has its own isotherm. In a deck, each component of each adsorbent has an **isotherm kind** and the parameters of that kind. The [mixing rule](#mixture-loadings-the-mixing-rule-and-iast) of the adsorbent sets how the isotherms of its components combine in a mixture. The default rule evaluates each isotherm independently. The other rule is Ideal Adsorbed Solution Theory (IAST) over the pure isotherms. To plot or check an isotherm without a simulation, call the engine code from Python: `skarstrom.evaluate_isotherm(kind, params, pressure, temperature)` (see [Isotherm Fitting](isotherm-fitting.md)).

**Source files.**

| Item | File and function |
|---|---|
| Kind tags, parameter layout, single-point evaluation, isosteric heat | `core/include/adsim/equations/isotherm_kinds.h`: `IsothermKindString`, `IsothermFields`, `EvalIsotherm`, `IsostericHeat` |
| Equations, parameter structs, defaults | `core/include/adsim/equations/isotherm.h` (`IsothermFunction::*`), `core/src/equations/isotherm.cpp` |
| Kind descriptors: tag, label, parameter units, defaults, bounds, flags | `core/src/objects/model_kinds.cpp` (`BuildIsothermKinds`) |
| IAST | `core/include/adsim/equations/iast.h`, `core/src/equations/iast.cpp` |
| Mixing rule, pressure basis, hysteresis, heat of adsorption from the isotherm | `core/include/adsim/objects/porous_media.h`, `core/src/objects/porous_media.cpp` |

### Symbols

| Symbol | Description | Unit |
|--------|-------------|------|
| $q_i^*$ | Equilibrium loading of component $i$ | mol kg⁻¹ |
| $P$ | Total pressure of the cell | Pa |
| $y_i$ | Gas mole fraction of component $i$ | - |
| $P_i = y_i P$ | Partial pressure of component $i$ | Pa |
| $C_i = P_i/(R T)$ | Gas concentration of component $i$ (concentration kinds) | mol m⁻³ |
| $\tilde y_i$ | Smoothed mole fraction (see *Mole fractions near zero* below) | - |
| $T$ | Temperature at which the isotherm is evaluated (the solid temperature) | K |
| $R$ | Ideal gas constant, 8.31446261815324 | J mol⁻¹ K⁻¹ |
| $\mathcal{S}(i)$ | Components that compete with $i$ in a competitive kind | - |

### Kinds at a glance

The kind tag is the name in decks, in `ads.set_isotherm(kind, ...)`, in `sim.edit.set_isotherm_kind(...)` and in `skarstrom.evaluate_isotherm(kind, ...)`. The label is the display name. **Competitive**: the kind couples the components that share it through one denominator. **Liquid**: a liquid deck accepts the kind. **Fitter**: `skarstrom.fit_isotherm` has a default set-up for the kind, and `skarstrom.isotherm_kinds()` lists it. `skarstrom.evaluate_isotherm` and `skarstrom.isotherm_parameters` accept every kind.

| Tag | Label | Section | Competitive | IAST | Liquid | Fitter |
|---|---|---|---|---|---|---|
| `inert` | Inert | [Inert](#inert) | - | yes (no loading) | yes | - |
| `henry` | Henry | [Henry](#henry) | - | yes | yes | yes |
| `single_site_langmuir_p` | Single Site Langmuir | [Single Site Langmuir](#single-site-langmuir) | - | yes | - | yes |
| `single_site_langmuir_c` | Single Site Langmuir (Concentration) | [Single Site Langmuir](#single-site-langmuir) | - | yes | yes | yes |
| `dual_site_langmuir_p` | Dual Site Langmuir | [Dual Site Langmuir](#dual-site-langmuir) | - | yes¹ | - | yes |
| `dual_site_langmuir_c` | Dual Site Langmuir (Concentration) | [Dual Site Langmuir](#dual-site-langmuir) | - | yes¹ | yes | yes |
| `extended_single_site_langmuir_p` | Extended Single Site Langmuir | [Extended Langmuir](#extended-competitive-langmuir) | yes | pure limit | - | yes |
| `extended_single_site_langmuir_c` | Extended Single Site Langmuir (Concentration) | [Extended Langmuir](#extended-competitive-langmuir) | yes | pure limit | yes | - |
| `extended_dual_site_langmuir_p` | Extended Dual Site Langmuir | [Extended Langmuir](#extended-competitive-langmuir) | yes | pure limit¹ | - | yes |
| `extended_dual_site_langmuir_c` | Extended Dual Site Langmuir (Concentration) | [Extended Langmuir](#extended-competitive-langmuir) | yes | pure limit¹ | yes | - |
| `multi_site_langmuir_p` | Multi-Site Langmuir (Nitta 1984) | [Multi-Site Langmuir](#multi-site-langmuir-nitta-1984) | - | yes | - | yes |
| `extended_multi_site_langmuir_p` | Extended Multi-Site Langmuir (Nitta 1984) | [Multi-Site Langmuir](#multi-site-langmuir-nitta-1984) | yes | pure limit | - | - |
| `anti_langmuir` | Anti-Langmuir | [Anti-Langmuir](#anti-langmuir) | - | yes | - | - |
| `freundlich` | Freundlich | [Freundlich](#freundlich) | - | yes² | - | yes |
| `freundlich_c` | Freundlich (Concentration) | [Freundlich in concentration](#freundlich-in-concentration) | - | yes² | yes | yes |
| `sips` | Sips | [Sips](#sips) | - | yes | yes | yes |
| `sips_2` | Sips 2 | [Sips 2](#sips-2-temperature-dependent) | - | yes | yes | yes |
| `extended_sips_2` | Extended Sips 2 | [Sips 2](#sips-2-temperature-dependent) | yes | pure limit | - | yes |
| `arrhenius_sips` | Arrhenius Sips (Schell 2012) | [Arrhenius Sips](#arrhenius-sips-schell-2012) | yes | pure limit | - | - |
| `dual_site_sips` | Dual Site Sips | [Dual Site Sips](#dual-site-sips) | - | yes | - | yes |
| `redlich_peterson` | Redlich-Peterson | [Redlich–Peterson](#redlichpeterson) | - | yes | yes | - |
| `toth` | Toth | [Toth](#toth) | - | yes | yes | yes |
| `toth_2` | Toth 2 | [Toth 2](#toth-2-temperature-dependent) | - | yes | yes | yes |
| `extended_langmuir_freundlich` | Extended Langmuir-Freundlich | [Extended Langmuir–Freundlich](#extended-langmuirfreundlich-temperature-dependent) | yes | pure limit | - | - |
| `toth_ad` | Toth-Aranovich-Donohue (water, Santos 2026) | [Toth–Aranovich–Donohue](#totharanovichdonohue-water-on-a-desiccant) | - | yes | - | yes |
| `gab` | GAB | [GAB and BET](#gab-and-bet-water-and-other-vapours) | - | yes | - | yes |
| `gab_young` | GAB (Young 2021 energies) | [GAB and BET](#gab-and-bet-water-and-other-vapours) | - | yes | - | yes |
| `toth_wadst` | Toth WADST (CO2 with water, Young 2021) | [CO2 with adsorbed water](#co2-with-adsorbed-water-toth-wadst-and-humid-toth) | - | no | - | yes |
| `toth_humid` | Toth humid (CO2 with water, Stampi-Bombelli 2020) | [CO2 with adsorbed water](#co2-with-adsorbed-water-toth-wadst-and-humid-toth) | - | no | - | yes |
| `toth_catso` | Toth CATSO (CO2 with water, Grossmann 2025) | [CO2 with the gas humidity](#co2-with-the-gas-humidity-toth-catso) | - | no | - | yes |
| `cubic_langmuir` | Cubic-Langmuir (type V water, Nguyen 2024) | [Water on CALF-20](#water-on-calf-20-cubic-langmuir-and-dual-site-langmuir-water-factors) | - | yes | - | yes |

¹ Only while the [water factors](#water-on-calf-20-cubic-langmuir-and-dual-site-langmuir-water-factors) are 0. ² IAST refuses an exponent below 0.2 (see [Trace levels](#mixture-loadings-the-mixing-rule-and-iast)).

**Parameters.** The sections below give the exact formula of each kind and its parameter names. These names are the same in deck files, in the parameter paths `adsorbent[<id>].isotherm[<component>].<name>`, and in `skarstrom.isotherm_parameters(kind)`. The registry gives the unit, the default and the bounds of each parameter (`sim.parameters(search="isotherm")`, or `skarstrom.model_kinds()` for each kind). All values are in SI base units. The registry gives the unit `-` to these dimensional parameters: `henry.k`, `anti_langmuir.a`, `anti_langmuir.b`, `freundlich.a`, `redlich_peterson.a` and `freundlich_c.K_f`. For these parameters, give a bare number in the unit of the table on this page. The engine does not convert a unit for them.

> **Partial pressure and concentration.** Several models have two forms. The *partial-pressure* forms use the partial pressure $P_i = y_i P$. The *concentration* forms use the molar concentration $C_i = P_i / (R T)$. The engine calculates $C_i$ from the ideal gas law, also with a cubic equation of state. The two forms are otherwise the same. Select the form that your isotherm parameters were fitted in. With a cubic equation of state, an isotherm can read the fugacity $f_i = \phi_i y_i P$ in place of $P_i$ (and $f_i/(RT)$ in place of $C_i$). See [the isotherm pressure basis](#partial-pressure-or-fugacity-the-isotherm-pressure-basis). On a liquid, the concentration kinds read $C_i = x_i C$ (see [Isotherms of a liquid fluid](#isotherms-of-a-liquid-fluid)).

> **Heat of adsorption.** Each component also has an isosteric heat of adsorption $\Delta H_i$. The adsorbent stores it (parameter `adsorbent[<id>].heat_of_adsorption[<component>]`). It couples the isotherm to the [energy balance](energy-balance.md). It is a separate input. It is *not* part of the isotherm equation. The temperature-dependent parameters in the models below (the $q$, $B_2$, $\Delta H_0$ terms) set how the loading changes with temperature. They do not set the heat that adsorption releases, except in the heat-of-adsorption mode `isotherm` ([Energy Balance](energy-balance.md#heat-of-adsorption-from-the-isotherm)). In the two modes, the engine reads the heat with the [heat of adsorption convention](energy-balance.md#heat-of-adsorption-convention) of the fluid.

> **Which temperature.** In a simulation, the engine evaluates each isotherm at the **solid temperature** $T_s$ of the cell. This also applies to the concentration $C_i = P y_i/(R T)$ of the concentration forms. Under local thermal equilibrium, $T_s$ is the single bed temperature. Under [local thermal non-equilibrium](energy-balance.md#local-thermal-non-equilibrium-ltne), $T_s$ is the temperature of the solid, not of the gas.

> **Mole fractions near zero.** Some kinds calculate their partial pressure from a smoothed mole fraction, $P_i = P\,\tilde y_i$. These kinds are Freundlich, Freundlich in concentration, Sips, Sips 2, Dual Site Sips, Redlich–Peterson, Toth, Toth 2, `toth_ad`, `toth_wadst`, `toth_humid` and `toth_catso`. $\tilde y_i$ is a smooth $\max(y_i, 0)$: $\tilde y_i = \tau \ln(1 + e^{y_i/\tau})$ with $\tau = 10^{-6}$ (`softplus`, `kSoftplusTau` in `isotherm.cpp`).
>
> - $\tilde y_i = y_i$ exactly for $y_i > 4\times10^{-5}$, and $\tilde y_i = 0$ for $y_i < -4\times10^{-5}$.
> - Between these limits, the difference from $y_i$ is important only at trace levels. At $y_i = 0$, $\tilde y_i = \tau \ln 2 \approx 6.9\times10^{-7}$. Thus a kind that uses $\tilde y_i$ in its numerator has a loading that is not zero at $y_i = 0$. At $y_i = 10^{-6}$, $\tilde y_i$ is 31 % above $y_i$. At $y_i = 10^{-5}$, the relative difference is $5\times10^{-6}$.
> - Freundlich, Freundlich in concentration, Sips, Sips 2, Dual Site Sips and Redlich–Peterson use $\tilde y_i$ in the numerator too.
> - Toth, Toth 2, `toth_ad`, `toth_wadst`, `toth_humid` and `toth_catso` use $\tilde y_i$ only inside the power, $(b P \tilde y_i)^v$. They use $y_i$ in the linear factor $b P y_i$ of the numerator. Thus their loading is exactly 0 at $y_i = 0$, and it follows the Henry line through 0. Before 0.19, Toth, Toth 2, `toth_wadst` and `toth_catso` also used $\tilde y_i$ in the numerator. The loading at $y_i = 0$ was then not zero. A component that was absent from the cycle took up and released loading as the pressure and temperature changed, and its gas mole fraction moved away from zero by up to approximately $10^{-5}$.
> - Henry, all Langmuir kinds, Anti-Langmuir, the GAB kinds and Cubic-Langmuir use $y_i$ itself.
> - The competitive Sips kinds and Extended Langmuir–Freundlich use a different continuation: see [Competitive Sips kinds near zero mole fraction](#competitive-sips-kinds-near-zero-mole-fraction).
> - Under the [IAST mixing rule](#mixture-loadings-the-mixing-rule-and-iast), the engine evaluates the pure isotherms at the partial pressure without this smoothing.
> - A single-component evaluation at mole fraction 1 (the default of `skarstrom.evaluate_isotherm`) is not affected.

---

## Inert

Kind `inert`. A component that does not adsorb. Its loading is always zero, so it is only a carrier gas. The kind has no parameters.

$$
q_i^* = 0
$$

---

## Henry

Kind `henry`. The linear (low-coverage) limit, with a Henry constant that changes with temperature.

$$
q_i^* = k \thinspace \exp\negthinspace \left(\frac{Q}{R T}\right) P_i
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $q_i^*$ | | Equilibrium loading of component $i$ | mol kg⁻¹ |
| $k$ | `k` | Henry coefficient | mol kg⁻¹ Pa⁻¹ |
| $Q$ | `Q` | Adsorption energy parameter | J mol⁻¹ |
| $P_i$ | | Partial pressure of component $i$ | Pa |

---

## Single Site Langmuir

The classic monolayer model. It has a partial-pressure form and a concentration form.

**Partial-pressure form** (kind `single_site_langmuir_p`, label `Single Site Langmuir`):

$$
q_i^* = \frac{m_1 \thinspace b_1 \exp\negthinspace \left(\frac{q_1}{R T}\right) P_i}{1 + b_1 \exp\negthinspace \left(\frac{q_1}{R T}\right) P_i}
$$

**Concentration form** (kind `single_site_langmuir_c`, label `Single Site Langmuir (Concentration)`). Replace $P_i$ with $C_i = P_i/(RT)$:

$$
q_i^* = \frac{m_1 \thinspace b_1 \exp\negthinspace \left(\frac{q_1}{R T}\right) C_i}{1 + b_1 \exp\negthinspace \left(\frac{q_1}{R T}\right) C_i}
$$

| Symbol | Name | Description | Unit (P-form / C-form) |
|--------|------|-------------|------------------------|
| $m_1$ | `m1` | Saturation capacity | mol kg⁻¹ |
| $b_1$ | `b1` | Affinity pre-factor | Pa⁻¹ / m³ mol⁻¹ |
| $q_1$ | `q1` | Adsorption energy | J mol⁻¹ |

---

## Dual Site Langmuir

Two independent Langmuir sites, for heterogeneous surfaces. It has a partial-pressure form and a concentration form.

**Partial-pressure form** (kind `dual_site_langmuir_p`, label `Dual Site Langmuir`):

$$
q_i^* = \frac{m_1 \thinspace b_1 \exp\negthinspace \left(\frac{q_1}{R T}\right) P_i}{1 + b_1 \exp\negthinspace \left(\frac{q_1}{R T}\right) P_i} + \frac{m_2 \thinspace b_2 \exp\negthinspace \left(\frac{q_2}{R T}\right) P_i}{1 + b_2 \exp\negthinspace \left(\frac{q_2}{R T}\right) P_i}
$$

The concentration form (kind `dual_site_langmuir_c`, label `Dual Site Langmuir (Concentration)`) uses $C_i$ in place of $P_i$ in the two terms.

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $m_1, m_2$ | `m1`, `m2` | Saturation capacity of each site | mol kg⁻¹ |
| $b_1, b_2$ | `b1`, `b2` | Affinity pre-factor of each site | Pa⁻¹ (P-form) / m³ mol⁻¹ (C-form) |
| $q_1, q_2$ | `q1`, `q2` | Adsorption energy of each site | J mol⁻¹ |

The dual-site kinds (pure and extended) also have four optional water factors, `lambda1`, `lambda2`, `lambda3` and `gamma2`. They decrease the loading as the adsorbed water loading increases. Their default 0 gives the formula above. See [Water on CALF-20](#water-on-calf-20-cubic-langmuir-and-dual-site-langmuir-water-factors).

---

## Extended (Competitive) Langmuir

The **Extended** kinds make adsorption *competitive*. A shared denominator decreases the loading of each component by the other components of the same kind. Use these kinds for mixtures where the components compete for the same sites. There are single-site and dual-site forms, each on a partial-pressure or a concentration basis:

| Kind | Label |
|---|---|
| `extended_single_site_langmuir_p` | Extended Single Site Langmuir |
| `extended_dual_site_langmuir_p` | Extended Dual Site Langmuir |
| `extended_single_site_langmuir_c` | Extended Single Site Langmuir (Concentration) |
| `extended_dual_site_langmuir_c` | Extended Dual Site Langmuir (Concentration) |

Extended single-site (partial pressure):

$$
q_i^* = \frac{m_{1,i} \thinspace b_{1,i} \exp\negthinspace \left(\frac{q_{1,i}}{R T}\right) P_i}{1 + \sum_{j \in \mathcal{S}(i)} b_{1,j} \exp\negthinspace \left(\frac{q_{1,j}}{R T}\right) P_j}
$$

The dual-site extended form adds a second competitive term with its own denominator, $1 + \sum_{j \in \mathcal{S}(i)} b_{2,j}\exp(q_{2,j}/RT)\thinspace P_j$. Give the parameters for each component with the same names as the ordinary Langmuir kinds (`m1`, `b1`, `q1` and, for the dual-site forms, `m2`, `b2`, `q2`). The engine applies the coupling between the components. Each extended Langmuir kind has a pure kind with the same parameters (for example `single_site_langmuir_p`). A change between the two keeps every parameter (`PairedIsothermKind` in `isotherm_kinds.h`).

**Who competes.** $\mathcal{S}(i)$ is the set of the components of the **same adsorbent** that have the **same kind** as component $i$, $i$ included.

- A component with a different kind is not in the denominator, even when that kind is also competitive.
- A component on a different adsorbent (in a [mixed layer](mixed-layers.md)) is never in the denominator.
- Example: CO₂ on `extended_dual_site_langmuir_p` and N₂ on `extended_single_site_langmuir_p` do **not** compete. To couple them, give them the same kind.
- The same rule applies to each competitive kind (Extended Multi-Site Langmuir, Extended Sips 2, Arrhenius Sips and Extended Langmuir–Freundlich below).

---

## Multi-Site Langmuir (Nitta 1984)

!!! note "New in 0.31"

One molecule of component $i$ occupies $a_i$ sites of a homogeneous surface. The model is from Nitta, Shigetomi, Kuro-oka and Katayama, *J. Chem. Eng. Japan* 17 (1984) 45, [doi:10.1252/jcej.17.45](https://doi.org/10.1252/jcej.17.45). The engine has the form without interactions between adsorbed molecules. There are two kinds with the same parameters:

- `multi_site_langmuir_p`: each component on its own.
- `extended_multi_site_langmuir_p`: the components compete for the same sites.

$$
\frac{q_i^*}{q_{max,i}} = K_i P_i \thinspace v^{a_i}, \qquad
v = 1 - \sum_{j \in \mathcal{S}(i)} \frac{q_j^*}{q_{max,j}}, \qquad
K_i = K_{0,i} \exp\negthinspace \left(\frac{\Delta H_i}{R T}\right)
$$

For `multi_site_langmuir_p`, the sum has only component $i$. With $a_i = 1$ for all components, the kinds are the (extended) single-site Langmuir.

| Symbol | Description | Unit |
|--------|-------------|------|
| $q_{max}$ (`q_max`) | Saturation capacity | mol kg⁻¹ |
| $K_0$ (`K0`) | Pre-exponential affinity | Pa⁻¹ |
| $\Delta H$ (`dH`) | Heat of adsorption, a positive number | J mol⁻¹ |
| $a$ (`a`) | Number of sites that one molecule occupies, 1 or more | - |

**How the engine solves it.** The equation is implicit. The engine finds one unknown for each cell, the vacant fraction $v$, for any number of components:

$$
\sum_{j \in \mathcal{S}(i)} K_j P_j \thinspace v^{a_j} = 1 - v
$$

For $P_j \ge 0$ there is exactly one root in $0 < v \le 1$. The engine uses a Newton iteration with bisection as the safeguard. The integrator can make a small negative partial pressure. The root can then be above 1, where the engine replaces $v^{a}$ with its tangent $1 + a (v - 1)$. Thus the loading is smooth through $P_i = 0$.

**Derivatives.** With $D = 1 + \sum_k a_k K_k P_k v^{a_k - 1}$, the derivative of the vacant fraction is $\partial v / \partial P_j = -K_j v^{a_j} / D$. In C++, `EvalMultiSiteLangmuir` (`isotherm.h`) gives the loadings with their analytic derivatives in the partial pressures and the temperature.

**Isosteric heat.** The loadings depend on $T$ and $P_i$ only through $K_i P_i$. Thus the isosteric heat of component $i$ is $\Delta H_i$ at every loading, also in a mixture. The heat-of-adsorption mode `isotherm` uses this value.

**Thermodynamic consistency.** The competitive kind is thermodynamically consistent only if the site density $a_i \thinspace q_{max,i}$ is the same for all components that compete. Published parameter sets frequently do not obey this condition. The engine accepts them and runs with the parameters as given. It gives a deck warning if the values of $a_i \thinspace q_{max,i}$ on one adsorbent differ by more than 1 %.

<!-- no-run: a fragment; give your own adsorbent -->
```python
ads.set_isotherm("extended_multi_site_langmuir_p", {
    "CO2": {"q_max": 4.71, "K0": 5.15e-9, "dH": 23387, "a": 1.84},
    "CH4": {"q_max": 4.03, "K0": 1.31e-9, "dH": 20065, "a": 2.77},
})
```

---

## Anti-Langmuir

Kind `anti_langmuir`. For systems where the loading increases faster than the concentration (for example, some cases of cooperative adsorption).

$$
q_i^* = \frac{a \thinspace P_i}{1 - b \thinspace P_i}
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $a$ | `a` | Linear coefficient | mol kg⁻¹ Pa⁻¹ |
| $b$ | `b` | Non-linearity coefficient | Pa⁻¹ |

The loading has a pole at $b P_i = 1$. The engine does not limit $P_i$. Keep $b P_i < 1$ over the pressures of the cycle.

---

## Freundlich

Kind `freundlich`. An empirical power-law model.

$$
q_i^* = \left(a \thinspace P_i\right)^{1/v}
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $a$ | `a` | Freundlich coefficient | (mol kg⁻¹)$^{v}$ Pa⁻¹ |
| $v$ | `v` | Heterogeneity exponent | - |

---

## Freundlich in concentration

Kind `freundlich_c`, label `Freundlich (Concentration)`. The Freundlich form in the molar concentration. This is the usual form for adsorption from a liquid:

$$
q_i^* = K_f\thinspace C_i^{\,n}, \qquad C_i = \frac{P\thinspace \tilde y_i}{R T}\ \text{(gas)},\quad C_i = \tilde x_i C\ \text{(liquid)}
$$

$\tilde y_i$ is the smoothed mole fraction of [Mole fractions near zero](#isotherm-models).

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $K_f$ | `K_f` | Freundlich coefficient | mol kg⁻¹ (mol m⁻³)⁻ⁿ |
| $n$ | `n` | Exponent | - |

The unit of $K_f$ depends on $n$, so the engine cannot convert it from a unit text. To convert a $K_f$ that is given for $q$ in one unit and $c$ in another unit, use $K_f = f_q K_\text{user} / f_c^{\,n}$. Here $f_q$ and $f_c$ convert the loading and the concentration of the user to mol kg⁻¹ and mol m⁻³. For a solute of molar mass $M$ [kg mol⁻¹] with $q$ in ng mg⁻¹ and $c$ in ng L⁻¹, $f_q = 10^{-6}/M$ and $f_c = 10^{-9}/M$. In C++, `FreundlichCFromUserUnits` (`isotherm.h`) does this conversion.

Under IAST, `freundlich_c` is the Freundlich family with $a = K_f^{1/n}/(R T)$ on a gas ($K_f^{1/n}$ on a liquid) and the exponent $n$.

---

## Sips

Kind `sips`. A Langmuir–Freundlich hybrid with a heterogeneity exponent.

$$
q_i^* = q_{sat}\thinspace \frac{\left(b \thinspace P_i\right)^{1/v}}{1 + \left(b \thinspace P_i\right)^{1/v}}
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $q_{sat}$ | `q_sat` | Saturation capacity | mol kg⁻¹ |
| $b$ | `b` | Affinity coefficient | Pa⁻¹ |
| $v$ | `v` | Heterogeneity exponent | - |

---

## Sips 2 (temperature-dependent)

Kind `sips_2`. A Sips form in which the capacity, the affinity and the exponent change with temperature about a reference temperature $T_{ref}$.

$$
b_i = B_1 \exp\negthinspace \left(\frac{B_2}{R T}\right), \qquad
s_i = C_1 + C_2\negthinspace \left(\frac{T}{T_{ref}} - 1\right), \qquad
q_{max} = A_1 \exp\negthinspace \left[A_2\negthinspace \left(\frac{T}{T_{ref}} - 1\right)\right]
$$

$$
q_i^* = q_{max}\thinspace \frac{\left(b_i P_i\right)^{s_i}}{1 + \left(b_i P_i\right)^{s_i}}
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $A_1$ | `A1` | Saturation capacity at $T_{ref}$ | mol kg⁻¹ |
| $A_2$ | `A2` | Capacity temperature coefficient | - |
| $B_1$ | `B1` | Affinity pre-factor | Pa⁻¹ |
| $B_2$ | `B2` | Affinity energy | J mol⁻¹ |
| $C_1, C_2$ | `C1`, `C2` | Exponent and its temperature coefficient | - |
| $T_{ref}$ | `T_ref` | Reference temperature | K |

**Extended Sips 2** (kind `extended_sips_2`) is the competitive form for mixtures. It has the same parameters. It shares the denominator $1 + \sum_{j \in \mathcal{S}(i)} (b_j P_j)^{s_j}$ over the components that have this kind ([who competes](#extended-competitive-langmuir)). Below a mole fraction of $10^{-5}$, the engine continues each term as [Competitive Sips kinds near zero mole fraction](#competitive-sips-kinds-near-zero-mole-fraction) describes.

---

## Arrhenius Sips (Schell 2012)

Kind `arrhenius_sips`. The temperature-dependent Sips form of Schell et al. (*Adsorption* 18 (2012) 49, Eqs. 5–7). The paper fits it to CO₂, H₂ and N₂ on activated carbon. The saturation capacity and the affinity follow an Arrhenius law. The exponent is S-shaped (an inverse tangent). The kind is competitive. Its shared denominator has the same form as Extended Sips 2 (the empirical mixture Sips of Ruthven), over the components that have the kind `arrhenius_sips` ([who competes](#extended-competitive-langmuir)). Thus an Arrhenius Sips component does not compete with an Extended Sips 2 component.

$$
n_{\infty,i} = a \exp\negthinspace \left(\frac{b}{R T}\right), \qquad
k_i = A \exp\negthinspace \left(\frac{B}{R T}\right), \qquad
c_i = c_{ref} + c_{amp}\thinspace \frac{2}{\pi} \arctan\negthinspace\left[\beta \left(T - T_c\right)\right]
$$

$$
q_i^* = n_{\infty,i}\thinspace \frac{\left(k_i P_i\right)^{c_i}}{1 + \sum_{j \in \mathcal{S}(i)} \left(k_j P_j\right)^{c_j}}
$$

| Symbol | Name | Description | Unit |
|--------|-----------|-------------|------|
| $a$ | `n_inf_a` | Saturation capacity pre-factor | mol kg⁻¹ |
| $b$ | `n_inf_b` | Saturation capacity energy ($0$ for a constant capacity) | J mol⁻¹ |
| $A$ | `k_A` | Affinity pre-factor | Pa⁻¹ |
| $B$ | `k_B` | Affinity energy | J mol⁻¹ |
| $c_{ref}$ | `c_ref` | Exponent at $T = T_c$ | - |
| $c_{amp}$ | `c_amp` | Exponent amplitude ($0$ for a constant exponent) | - |
| $\beta$ | `c_beta` | Exponent steepness | K⁻¹ |
| $T_c$ | `c_Tref` | Exponent centre temperature | K |

Below a mole fraction of $10^{-5}$, the engine continues each term as the next section describes.

---

## Competitive Sips kinds near zero mole fraction

In Extended Sips 2 and Arrhenius Sips, the term of each component is $z_i = (b_i P y_i)^{s_i}$. In [Extended Langmuir–Freundlich](#extended-langmuirfreundlich-temperature-dependent), the term is $z_i = b_i (P y_i / P_{ref})^{n_i}$, and the power is $(P y_i / P_{ref})^{n_i}$. When $s_i < 1$, the power has an infinite slope at $y_i = 0$. The Newton iteration of the integrator cannot linearise that slope. A component that is absent from part of the bed (in front of its front, or after a purge) has $y_i$ at this point. Thus, below the mole fraction $y_0 = 10^{-5}$, the engine replaces the power with a quadratic in $y_i$. The quadratic is zero at $y_i = 0$, and it has the value and the slope of the power at $y_0$ (`SipsTraceTerm` in `isotherm.cpp`):

$$
z_i = \left(b_i P y_0\right)^{s_i}\thinspace t\left[(2 - s_i) - (1 - s_i)\thinspace t\right], \qquad t = \frac{y_i}{y_0}, \qquad 0 \le y_i < y_0
$$

- **Exact above $y_0$.** For $y_i \ge 10^{-5}$ (10 ppm), the engine uses the published isotherm. Thus the loading of a trace component is exact down to 10 ppm, at all pressures and temperatures. Below $y_0$, the term has a finite Henry slope, $(2 - s_i)(b_i P y_0)^{s_i} / y_0$ at $y_i = 0$. The slope of the power is infinite there. At $y_i = y_0/10$, the term is 40 % of the power for the most singular exponent in the adsorbent library ($s = 0.425$, CO₂ on 13X).
- **Smooth and favourable.** The continuation has the value and the slope of the power at $y_0$. For $s_i < 1$, it is concave and increasing on $[0, y_0]$. Thus the isotherm has no inflection down to $y_i = 0$, where the loading is exactly 0. A slightly negative mole fraction (the integrator can make one in front of a front) gives $z_i = (2 - s_i)(b_i P y_0)^{s_i} \tanh t$. This continues the slope at 0, and it stays bounded.
- $y_0$ is 1000 times the absolute tolerance of the integrator on mole fractions ($10^{-8}$). Thus a Newton correction near $y_i = 0$ sees an almost linear term.
- For $s_i \ge 2$, the quadratic is not monotone (no published fit is near this value). The engine then uses the power down to $y_i = 0$, and $z_i = 0$ below it.

The single-component evaluation of these kinds uses the same function. This applies to `skarstrom.evaluate_isotherm` (its `mole_fraction` default is 1) and to the [isotherm fitter](isotherm-fitting.md). Thus the plot and the fit use the same isotherm as the solver. Under the [IAST mixing rule](#mixture-loadings-the-mixing-rule-and-iast), the engine evaluates the pure isotherms in partial pressure, and the absent components take the infinite-dilution limit. Thus this continuation is not used there. Inside the IAST solve, a pure Sips term with $s_i < 1$ has its own continuation (see [Trace levels](#mixture-loadings-the-mixing-rule-and-iast)).

> Before this continuation (see the changelog), the two Sips kinds multiplied each term by $y_i^2 / (y_i^2 + 10^{-6})$, in the solver only. That factor decreased the loading of a component by 50 % at $y_i = 10^{-3}$, by 1 % at $10^{-2}$ and by 99 % at $10^{-4}$. Extended Langmuir–Freundlich used $y_i^2 / (y_i^2 + 10^{-10})$ in the solver and in the single-component evaluation. That factor decreased the loading by $10^{-4}$ at $y_i = 10^{-3}$, by 1 % at $10^{-4}$ and by approximately 50 % at $10^{-5}$.

---

## Dual Site Sips

Kind `dual_site_sips`. Two independent Sips sites.

$$
q_i^* = q_{sat,1}\thinspace \frac{\left(b_1 P_i\right)^{1/v_1}}{1 + \left(b_1 P_i\right)^{1/v_1}} + q_{sat,2}\thinspace \frac{\left(b_2 P_i\right)^{1/v_2}}{1 + \left(b_2 P_i\right)^{1/v_2}}
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $q_{sat,1}, q_{sat,2}$ | `q_sat1`, `q_sat2` | Saturation capacity of each site | mol kg⁻¹ |
| $b_1, b_2$ | `b1`, `b2` | Affinity of each site | Pa⁻¹ |
| $v_1, v_2$ | `v1`, `v2` | Heterogeneity exponent of each site | - |

---

## Redlich–Peterson

Kind `redlich_peterson`, label `Redlich-Peterson`. A three-parameter model between the Henry and the Langmuir behaviour.

$$
q_i^* = \frac{a \thinspace P_i}{1 + \left(b \thinspace P_i\right)^{v}}
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $a$ | `a` | Linear coefficient | mol kg⁻¹ Pa⁻¹ |
| $b$ | `b` | Affinity coefficient | Pa⁻¹ |
| $v$ | `v` | Exponent ($0 < v \le 1$ in the usual form) | - |

The engine does not enforce $v \le 1$. The registry bounds of $v$ are 0.1 to 5.

---

## Toth

Kind `toth`. A common heterogeneous model. It is the Langmuir model when $v = 1$.

$$
q_i^* = \frac{q_{sat}\thinspace b \thinspace P_i}{\left[1 + \left(b \thinspace P_i\right)^{v}\right]^{1/v}}
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $q_{sat}$ | `q_sat` | Saturation capacity | mol kg⁻¹ |
| $b$ | `b` | Affinity coefficient | Pa⁻¹ |
| $v$ | `v` | Heterogeneity exponent | - |

---

## Toth 2 (temperature-dependent)

Kind `toth_2`. A Toth form in which the capacity, the affinity and the exponent change with temperature about a reference temperature $T_0$.

$$
q_{s} = q_{sat}\exp\negthinspace \left[x\left(1 - \frac{T}{T_0}\right)\right], \qquad
b = b_0 \exp\negthinspace \left[\frac{\Delta H_0}{R T_0}\left(\frac{T_0}{T} - 1\right)\right], \qquad
w = w_0 + \alpha\left(1 - \frac{T_0}{T}\right)
$$

$$
q_i^* = \frac{q_{s}\thinspace b \thinspace P_i}{\left[1 + \left(b \thinspace P_i\right)^{w}\right]^{1/w}}
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $q_{sat}$ | `q_sat` | Saturation capacity at $T_0$ | mol kg⁻¹ |
| $x$ | `x` | Capacity temperature coefficient | - |
| $T_0$ | `T_0` | Reference temperature | K |
| $b_0$ | `b0` | Affinity at $T_0$ | Pa⁻¹ |
| $\Delta H_0$ | `dH0` | Isosteric heat parameter | J mol⁻¹ |
| $w_0$ | `w0` | Exponent at $T_0$ | - |
| $\alpha$ | `alpha` | Exponent temperature coefficient | - |

---

## Toth–Aranovich–Donohue (water on a desiccant)

!!! note "New in 0.31"

Kind `toth_ad`. A Toth isotherm multiplied by the multilayer factor of Aranovich and Donohue. It describes water on a mesoporous desiccant, for example activated alumina: a steep start, a plateau and then the strong rise of capillary condensation. The engine has the form of Santos, Sousa, Relvas and Mendes, *Ind. Eng. Chem. Res.* 65 (2026) 17315, [doi:10.1021/acs.iecr.6c00750](https://doi.org/10.1021/acs.iecr.6c00750) (Eqs. 2–4):

$$
q_i^* = \frac{q_m\thinspace b_2 \thinspace P_i}{\left[1 + \left(b_2 \thinspace P_i\right)^{f}\right]^{1/f}} \cdot \frac{1}{\left(1 - b_3 \thinspace P_i\right)^{n}}
$$

$$
b_k = b_{k,0} \exp\negthinspace \left[\frac{Q_k}{R T_0}\left(\frac{T_0}{T} - 1\right)\right] \thinspace (k = 2, 3), \qquad
f = f_0 + \alpha\left(1 - \frac{T_0}{T}\right)
$$

| Symbol | Name | Description | Unit | Default |
|--------|------|-------------|------|---------|
| $q_m$ | `q_m` | Capacity of the Toth term | mol kg⁻¹ | 13.5 |
| $T_0$ | `T_0` | Reference temperature | K | 273.15 |
| $b_{2,0}$ | `b2_0` | Affinity of the Toth term at $T_0$ | Pa⁻¹ | 0.03262 |
| $Q_2$ | `Q2` | Heat of the Toth term | J mol⁻¹ | 46170 |
| $f_0$ | `f0` | Toth exponent at $T_0$ | - | 0.286 |
| $\alpha$ | `alpha` | Temperature coefficient of the exponent | - | 0.0073 |
| $b_{3,0}$ | `b3_0` | Affinity of the multilayer term at $T_0$ | Pa⁻¹ | 7.1×10⁻⁵ |
| $Q_3$ | `Q3` | Heat of the multilayer term | J mol⁻¹ | 41370 |
| $n$ | `n` | Exponent of the multilayer term | - | 23.6 |

The defaults are water on activated alumina (Table 6 of the paper, fitted to measurements at 20, 30 and 40 °C). The library entry [activated alumina](adsorbent-library.md#activated-alumina-santos2026) has these values and the hydrogen isotherm of the same paper.

**Limits of the alumina parameters.**

- **Trace water.** The lowest measured points are at approximately 1 % relative humidity (approximately 40 Pa). Below that, the loading is an extrapolation. For example, 5 ppm of water at 7.8 bar is 4 Pa. Compare the isotherm with measured data before you use it to predict a very low dew point.
- **Henry constant.** With $f_0 = 0.286$, the slope at zero pressure is $q_m b_2$, which is very large. The isotherm leaves its Henry line far below the measured range. Do not use the Henry constant without a check.

**The pole.** The formula has a pole at $b_3 P_i = 1$. For the alumina parameters, the pole is at 18 to 23 times the saturation pressure of water (0 to 120 °C). A real state does not reach it, but an iterate of the solver can. Thus the engine uses the exact factor only for $b_3 P_i \le u_c$. Here $u_c$ is the value at which the factor is 1000, and it is 0.95 or less (`TothAdLimit`). For $n = 23.6$, $u_c$ = 0.25. Above $u_c$, the factor follows its tangent. For $P_i < 0$, the factor is 1. The loading is finite, smooth (continuous slope) and increasing everywhere. The isotherm does not model condensation above saturation.

**Isosteric heat.** With $w = (b_2 P_i)^f$ and $G = n b_3 P_i/(1 - b_3 P_i)$:

$$
q_{st} = \frac{\dfrac{Q_2}{1 + w} + Q_3 G - R T^2 f' \left[\dfrac{\ln(1 + w)}{f^2} - \dfrac{w \ln(b_2 P_i)}{f (1 + w)}\right]}{\dfrac{1}{1 + w} + G}, \qquad f' = \frac{\alpha T_0}{T^2}
$$

The heat-of-adsorption mode `isotherm` uses this value. For the alumina parameters at 28.5 °C, it is 46 kJ mol⁻¹ at low loading and 42.7 kJ mol⁻¹ at 7 mol kg⁻¹. In C++, `EvalTothAd` and `TothAdIsostericHeat` (`isotherm.h`) give the analytic derivatives and this heat.

**Mixtures.** The kind is not competitive. Under the default mixing rule, water adsorbs independently of the other components. Under the [IAST mixing rule](#mixture-loadings-the-mixing-rule-and-iast), it is a pure isotherm like the others, for example with a Langmuir isotherm for hydrogen.

```python
import skarstrom as sk

q = sk.evaluate_isotherm("toth_ad", {}, pressure=[100.0, 1000.0, 2000.0], temperature=301.65)
print(q)   # 0.840, 3.26 and 5.70 mol/kg
```

---

## Extended Langmuir–Freundlich (temperature-dependent)

Kind `extended_langmuir_freundlich`. The competitive Langmuir–Freundlich form of Yang (*Gas Separation by Adsorption Processes*, 1987). The capacity is linear in $T$, the affinity follows an Arrhenius law, and the inverse of the exponent is linear in $1/T$. It is the "extended Langmuir–Freundlich" isotherm of toPSAil. Its $k_1$–$k_6$ map one to one to the parameters below (with $P_{ref} = 10^5$ Pa for the bar-based $k_3$ of toPSAil).

$$
q_{s,i} = k_1 + k_2\thinspace T, \qquad
b_i = k_3 \exp\negthinspace \left(\frac{k_4}{T}\right), \qquad
\frac{1}{n_i} = k_5 + \frac{k_6}{T}
$$

$$
q_i^* = q_{s,i}\thinspace \frac{b_i \left(P_i / P_{ref}\right)^{n_i}}{1 + \sum_{j \in \mathcal{S}(i)} b_j \left(P_j / P_{ref}\right)^{n_j}}
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $k_1$ | `k1` | Saturation capacity at 0 K (intercept) | mol kg⁻¹ |
| $k_2$ | `k2` | Capacity temperature slope | mol kg⁻¹ K⁻¹ |
| $k_3$ | `k3` | Affinity pre-factor (per $P_{ref}^{\,n}$) | - |
| $k_4$ | `k4` | Affinity temperature | K |
| $k_5$ | `k5` | Inverse exponent intercept | - |
| $k_6$ | `k6` | Inverse exponent temperature | K |
| $P_{ref}$ | `P_ref` | Pressure unit of the fit (default $10^5$ Pa) | Pa |

- **Difference from Sips 2.** Here the affinity multiplies the power, $b P^n$. Sips 2 raises the product of the affinity and the pressure to the power, $(b P)^n$. The two forms are the same only when $k_2 = k_6 = 0$. Then this kind is Extended Sips 2 with $A_1 = k_1$, $A_2 = 0$, $C_1 = 1/k_5$, $C_2 = 0$, $B_1 = k_3^{k_5} / P_{ref}$ and $B_2 = R k_4 k_5$.
- **Near zero mole fraction.** Below a mole fraction of $10^{-5}$, the engine continues the power $(P y_i / P_{ref})^{n_i}$ as for the competitive Sips kinds. Read $b_i P$ there as $P / P_{ref}$, and $s_i$ as $n_i$ (see [Competitive Sips kinds near zero mole fraction](#competitive-sips-kinds-near-zero-mole-fraction)). Thus the isotherm is exact for $y_i \ge 10^{-5}$ at all temperatures, for all $n_i(T)$, and it has a finite Henry slope below.
- **IAST.** Under the IAST mixing rule, the term of each component is a pure Sips isotherm with the affinity $b_i^{1/n_i} / P_{ref}$ and the exponent $n_i$.

---

## GAB and BET (water and other vapours)

The Guggenheim–Anderson–de Boer (GAB) isotherm gives the multilayer adsorption of a condensable vapour, usually water. It is a function of the **relative pressure** $x_i = P_i / p_{sat,i}(T)$ with $P_i = y_i P$ (for water, the relative humidity as a fraction). Two kinds use the same equation. They are different only in how $C$ and $K$ change with temperature.

$$
q_i^* = \frac{q_m\thinspace C\thinspace K\thinspace x_i}{(1 - K x_i)\thinspace(1 - K x_i + C K x_i)}
$$

- $C$ gives how much more strongly the first layer binds than the bulk liquid.
- $K$ gives how much the multilayer is different from the bulk liquid. With $K = 1$, the multilayer is liquid.
- **BET** is the special case $K = 1$. Use the kind `gab` with $K_0 = 1$ and $\Delta H_K = 0$. BET has no kind of its own. Thus it uses the same code and the same safe limits (below).

**Kind `gab`** (label `GAB`). The constants have an optional Arrhenius temperature dependence:

$$
q_m = q_{m0} \exp\negthinspace\left(\frac{\Delta H_m}{RT}\right), \qquad
C = C_0 \exp\negthinspace\left(\frac{\Delta H_C}{RT}\right), \qquad
K = K_0 \exp\negthinspace\left(\frac{\Delta H_K}{RT}\right)
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $q_{m0}$ | `q_m0` | Monolayer capacity (its value when $\Delta H_m = 0$) | mol kg⁻¹ |
| $\Delta H_m$ | `dH_m` | Temperature coefficient of $q_m$ | J mol⁻¹ |
| $C_0$ | `C0` | Pre-factor of the GAB constant $C$ | - |
| $\Delta H_C$ | `dH_C` | Temperature coefficient of $C$ | J mol⁻¹ |
| $K_0$ | `K0` | Pre-factor of the GAB constant $K$ | - |
| $\Delta H_K$ | `dH_K` | Temperature coefficient of $K$ | J mol⁻¹ |

With $\Delta H_m = \Delta H_C = \Delta H_K = 0$, the loading changes with temperature only through $p_{sat}(T)$. The isotherms at different temperatures then fall on one curve in relative humidity. This is the form of Stampi-Bombelli et al. (*Adsorption* 26 (2020) 1183, Eq. 6 and Table 2). Their $c_m$, $c_G$ and $K_{ads}$ are $q_{m0}$, $C_0$ and $K_0$. It is also the form of Grossmann et al. (*Ind. Eng. Chem. Res.* 64 (2025), Eq. 12 and Table 5).

**Kind `gab_young`** (label `GAB (Young 2021 energies)`). This kind uses the layer energies of Young et al., *Energy Environ. Sci.* 14 (2021) 5377. Low et al., *J. Chem. Eng. Data* 68 (2023), Eqs. 17–22 and Table 9, and pyDAC use the same form.

$$
C = \exp\negthinspace\left(\frac{E_1 - E_{10}}{RT}\right), \qquad
K = \exp\negthinspace\left(\frac{E_{2\text{–}9} - E_{10}}{RT}\right), \qquad
E_1 = C_E - e^{D T}, \quad E_{2\text{–}9} = F + G\thinspace T, \quad E_{10} = E_{10,A} + E_{10,B}\thinspace T
$$

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $q_m$ | `q_m` | Monolayer capacity | mol kg⁻¹ |
| $C_E$ | `C_E` | First-layer energy constant (the $C$ of the papers) | J mol⁻¹ |
| $D$ | `D` | First-layer energy exponent | K⁻¹ |
| $F$ | `F` | Energy of layers 2–9 at 0 K | J mol⁻¹ |
| $G$ | `G` | Temperature slope of the energy of layers 2–9 | J mol⁻¹ K⁻¹ |
| $E_{10,A}$ | `E10_A` | Heat of condensation of the bulk liquid at 0 K (water: 57220) | J mol⁻¹ |
| $E_{10,B}$ | `E10_B` | Its temperature slope (water: −44.38) | J mol⁻¹ K⁻¹ |

The papers give $C_E$, $F$ and $G$ in kJ. Enter them in J: $C_E = 46.83$ kJ mol⁻¹ is `46830`. The defaults are the Lewatit VP OC 1065 values of Young et al. as Low et al. give them again (SI Table S5).

**Saturation pressure.** $p_{sat,i}(T)$ is the vapour-pressure ancillary equation of the CoolProp fluid file of the component (`SaturationPressure` in `isotherm.h`). The ancillary is a closed-form fit of the full equation of state. One call takes approximately 0.1 µs. The engine holds the ancillaries in the generated table `component_properties.h`.

- For water, the result agrees with the IAPWS-95 saturation pressure to within 0.02 % from 273 K to the critical point.
- Above the critical temperature, the engine holds $p_{sat}$ at the critical pressure.
- Below 0.75 times the triple-point temperature, the engine holds $p_{sat}$ at its value at 0.75 times the triple-point temperature. Between that temperature and the triple point, the engine extrapolates the curve over the (supercooled) liquid.
- Each engine component that has an ancillary can use a GAB kind, not only water. For a component without an ancillary, $p_{sat}$ is NaN.

**Safe limits.** The GAB has a pole at $K x = 1$. A simulation can briefly make $x > 1$ (supersaturation), or $y_i < 0$ in front of a front. Thus the engine uses the exact loading only for $0 \le x \le x_c$, with $x_c = \min(1,\ 0.95/K)$ (`GabLoading`, `kGabMaxKx`). Outside this range it continues the loading so that the loading stays finite, smooth (continuous slope) and increasing:

- For $x < 0$, the loading follows the Henry line $q = q_m C K x$. This is the slope of the GAB at $x = 0$.
- For $x > x_c$, the loading follows the tangent at $x_c$, $q = q(x_c) + q'(x_c)\thinspace(x - x_c)$.

With $K \le 0.95$ (the usual case for water on amine sorbents), the GAB is thus exact up to saturation. With $K$ near 1 (BET), it is exact up to $K x = 0.95$. GAB parameters are usually fitted to data up to $x \approx 0.9$, so loadings above that are extrapolations in all cases.

The isotherm does not model condensation. A deck can model condensation separately: on the [wall](mass-balance.md#condensation-on-the-wall) and on the [solid (liquid hold-up)](mass-balance.md#condensation-on-the-solid-liquid-hold-up). The liquid hold-up holds only the condensate above saturation. The isotherm keeps the adsorption below saturation. Without a condensation model, the run-health check [`SUPERSATURATION`](run-health.md#supersaturation) warns when $x > 1$.

**Mixtures.** The loading of a GAB component depends only on its own relative pressure. The GAB kinds are not competitive.

- Under the default mixing rule, water adsorbs independently of the other components. The other components keep their own isotherms.
- Under the IAST mixing rule, a GAB kind is a pure isotherm like the others. Its spreading pressure has the closed form $\psi = q_m \left[\ln(1 + (C - 1) K x) - \ln(1 - K x)\right]$ (and the related integral of the tangent above $x_c$).
- In the coupled CO₂–H₂O models, water changes the CO₂ loading. These models are separate kinds: see [CO₂ with adsorbed water](#co2-with-adsorbed-water-toth-wadst-and-humid-toth).

**From Python.** `skarstrom.evaluate_isotherm`, `fit_isotherm` and `evaluate_iast` evaluate the GAB kinds for water. To use a different vapour, name it with `component=` (`components=` for IAST). See [Isotherm Fitting](isotherm-fitting.md). In a deck, each component uses its own saturation pressure.

**Heat of adsorption.** The temperature dependence gives an isosteric heat that changes with the loading:

$$
q_{st} = R T^2 \left(\frac{\partial \ln P_i}{\partial T}\right)_{q} = \Delta H_{vap}(T) + R T^2 \left(\frac{\partial \ln x_i}{\partial T}\right)_{q},
\qquad \Delta H_{vap} = R T^2 \frac{d \ln p_{sat}}{dT}
$$

- At low loading, $q \approx q_m C K x$. Thus, for the kind `gab`, $q_{st} \to \Delta H_{vap} + \Delta H_m + \Delta H_C + \Delta H_K$. For water at 25 °C, $\Delta H_{vap} \approx 44.0$ kJ mol⁻¹.
- At high loading, $q_{st}$ goes towards $\Delta H_{vap} + \Delta H_K$. As the multilayer becomes liquid ($K x \to 1$, with $1 - K x \approx q_m / q$), $q_m$ and $C$ have no effect on the isotherm. The contribution of $\Delta H_m$ decreases approximately as $\Delta H_m\, q_m / q$.
- By default, the energy balance uses the constant `heat_of_adsorption[<component>]` of the adsorbent, as for all kinds. Under the default `isosteric` [convention](energy-balance.md#heat-of-adsorption-convention), this constant is $q_{st}$.
- With the heat-of-adsorption mode `isotherm`, the energy balance uses this $q_{st}$ in each cell at the local state ([Energy Balance](energy-balance.md#heat-of-adsorption-from-the-isotherm)). The [convention](energy-balance.md#heat-of-adsorption-convention) also applies to this value. Use the `isosteric` convention with this mode.
- The C++ function `adsim::IsostericHeat(isotherm, component, T, P, y)` (`adsim/equations/isotherm_kinds.h`) evaluates the expression above for any kind at a given state. It calculates the two partial derivatives by central differences. Use it to select the constant for the loadings of the process. For water, a value near the heat of condensation plus a few kJ mol⁻¹ is usual.

## CO2 with adsorbed water (Toth WADST and humid Toth)

On amine sorbents for direct air capture, adsorbed water increases the CO₂ capacity. Two kinds give this effect for the CO₂ component. The CO₂ equilibrium loading depends on the **adsorbed water loading** $q_w$ on the same adsorbent in the same cell. $q_w$ is the actual loading of the component named `Water`. That component has its own isotherm (for example `gab` or `gab_young`) and its own rate model. In the two models, the isotherm of water does not depend on CO₂.

- **The water on the sorbent.** The two source papers use the water on the sorbent, not the equilibrium loading at the gas humidity. The difference is important when the water uptake is slow, as it usually is in direct air capture. The CO₂ capacity then follows the water that is actually adsorbed, and this water is behind the gas humidity.
- **No water.** A deck without a `Water` component, or a cell with no water adsorbed, gives the dry isotherm. The deck checks warn when a deck uses one of these kinds without a `Water` component.
- **Negative $q_w$.** The engine uses 0 for a negative $q_w$ (a transient iterate of the solver).
- **Initial state.** At the start of a run, the engine puts the loadings in equilibrium in two passes, water first. Thus the CO₂ starts in equilibrium with the initial water loading.

**Kind `toth_wadst`** (label `Toth WADST (CO2 with water, Young 2021)`): the weighted-average dual-site Toth of Young et al., *Energy Environ. Sci.* 14 (2021) 5377, Eq. 14. It has a dry and a wet Toth site, with a weight from the water loading:

$$
q_i^* = \left(1 - e^{-A/q_w}\right) q_{dry}(P_i, T) + e^{-A/q_w}\thinspace q_{wet}(P_i, T)
$$

Each site is the temperature-dependent Toth of that paper (Eqs. 1–4):

$$
q_{site} = \frac{q_\infty\thinspace b\thinspace P_i}{\left[1 + (b P_i)^{\tau}\right]^{1/\tau}}, \qquad
q_\infty = q_{\infty,0} \exp\negthinspace\left[\chi\left(1 - \frac{T}{T_0}\right)\right], \qquad
b = b_0 \exp\negthinspace\left(\frac{\Delta H}{R T}\right), \qquad
\tau = \tau_0 + \alpha\left(1 - \frac{T_0}{T}\right)
$$

- The affinity has no reference temperature, as in the paper. Thus $b_0$ is the affinity at infinite temperature. [Toth 2](#toth-2-temperature-dependent) writes the same site as $b_0' \exp[\Delta H/(R T_0)(T_0/T - 1)]$ with $b_0' = b_0 \exp[\Delta H/(R T_0)]$.
- At $q_w = 0$, the loading is exactly the dry site. The weight stays very small up to $q_w \approx A/30$.
- The parameter names are `T_0`, then `q_inf_dry`, `chi_dry`, `b0_dry`, `dH_dry`, `tau0_dry`, `alpha_dry`, then the same six names with `_wet`, then `A`.

| Symbol | Name | Description | Unit | Default (Lewatit VP OC 1065) |
|--------|------|-------------|------|------|
| $T_0$ | `T_0` | Reference temperature of $\chi$ and $\tau$ | K | 298.15 |
| $q_{\infty,0}$ | `q_inf_dry`, `q_inf_wet` | Site capacity at $T_0$ | mol kg⁻¹ | 4.86, 9.035 |
| $\chi$ | `chi_dry`, `chi_wet` | Capacity temperature coefficient | - | 0, 0 |
| $b_0$ | `b0_dry`, `b0_wet` | Affinity pre-exponential | Pa⁻¹ | 2.85×10⁻²¹, 1.230×10⁻¹⁸ |
| $\Delta H$ | `dH_dry`, `dH_wet` | Affinity energy ($-\Delta H_{ads}$, positive) | J mol⁻¹ | 117 798, 203 687 |
| $\tau_0$ | `tau0_dry`, `tau0_wet` | Exponent at $T_0$ | - | 0.209, 0.053 |
| $\alpha$ | `alpha_dry`, `alpha_wet` | Exponent temperature coefficient | - | 0.523, 0.053 |
| $A$ | `A` | Water loading scale of the wet-site weight | mol kg⁻¹ | 1.532 |

**Kind `toth_humid`** (label `Toth humid (CO2 with water, Stampi-Bombelli 2020)`): the humid Toth of Stampi-Bombelli, van der Spek and Mazzotti, *Adsorption* 26 (2020) 1183–1197, [doi:10.1007/s10450-020-00249-w](https://doi.org/10.1007/s10450-020-00249-w) (corrected 2022, [doi:10.1007/s10450-021-00351-7](https://doi.org/10.1007/s10450-021-00351-7)), Eqs. 11–14. This is [Toth 2](#toth-2-temperature-dependent), with the same parameter names, plus two water terms:

$$
q_s = \frac{q_{sat}\exp\negthinspace\left[x\left(1 - \frac{T}{T_0}\right)\right]}{1 - \gamma\thinspace q_w}, \qquad
b = b_0 \exp\negthinspace\left[\frac{\Delta H_0}{R T_0}\left(\frac{T_0}{T} - 1\right)\right]\left(1 + \beta\thinspace q_w\right), \qquad
w = w_0 + \alpha\left(1 - \frac{T_0}{T}\right)
$$

$$
q_i^* = \frac{q_s\thinspace b\thinspace P_i}{\left[1 + (b P_i)^{w}\right]^{1/w}}
$$

- **Dry limit.** At $q_w = 0$, this is exactly Toth 2 for $y_i > 4\times10^{-5}$.
- **Near zero.** The numerator uses $P_i = P\thinspace y_i$. Only the power uses the smoothed $P\thinspace\tilde y_i$ of [Mole fractions near zero](#isotherm-models). Thus the loading is exactly 0 at $y_i = 0$, and it follows the Henry line through 0, as the Langmuir kinds do. Before 0.19, the numerator also used $\tilde y_i$. The loading at $y_i = 0$ was then not zero, and a regenerated bed pulled the outlet CO₂ slightly below zero. A long adsorption step could then report a recovery above 1.
- **Sign.** $\Delta H_0 > 0$ makes the affinity decrease with temperature.
- **Defaults.** The defaults are the corrected APDES-NFC values of the paper: $q_{sat} = 2.38$ mol kg⁻¹, $x = 0$, $T_0 = 296$ K, $b_0 = 70.7$ kPa⁻¹ (0.0707 Pa⁻¹), $\Delta H_0 = 57\,047$ J mol⁻¹, $w_0 = 0.4148$, $\alpha = -1.606$, $\gamma = 0.0016$ kg mol⁻¹ and $\beta = 59.1$ kg mol⁻¹.
- **Other fits.** Young et al. (2021) fit this form again to Lewatit VP OC 1065, with $\gamma = -0.137$ and $\beta = 5.612$ kg mol⁻¹ on their dry Toth.

| Symbol | Name | Description | Unit |
|--------|------|-------------|------|
| $\gamma$ | `gamma` | Capacity enhancement by adsorbed water | kg mol⁻¹ |
| $\beta$ | `beta` | Affinity enhancement by adsorbed water | kg mol⁻¹ |

**Mixtures.** Water changes the CO₂ sites. It does not compete through a shared denominator. The two kinds have no pure-component form. Thus the [IAST mixing rule](#mixture-loadings-the-mixing-rule-and-iast) refuses them with a deck-check error. Use the mixing rule `none` (the default). Give the other components (N₂, …) their own kinds. These kinds read the water loading, but they do not change it.

**From Python and the fitter.**

- `skarstrom.evaluate_isotherm(..., water_loading=q_w)` evaluates the two kinds at a given water loading. The default is 0, the dry isotherm.
- `skarstrom.fit_isotherm(..., water_loading=...)` takes the water loading of each point, and it fits the data as the papers do. Points at $q_w = 0$ fit the dry Toth block. Points at a fixed $q_w > 0$ fit the water terms: $A$ and the wet site for WADST, $\gamma$ and $\beta$ for the humid Toth.
- The fitter holds a block that the data cannot identify. Thus, with humid data only, give the values of the dry fit in `fixed=`. With the two types of data, the fitter fits all parameters together.
- In C++, the water loading is the `q_w` member of `isofit::Point` and the `q_water` argument of `adsim::EvalIsotherm`.

**Worked example: APDES-NFC at a humid air feed.**

The library entry [APDES-NFC](adsorbent-library.md#apdes-nfc-stampi2020) has a `gab` isotherm for water and a `toth_humid` isotherm for CO₂. The feed of its source paper is 400 ppm CO₂, $y_{H_2O} = 0.0115$, 20 °C and 1 bar (approximately 49 % relative humidity). At this feed, the water loading is 2.82 mol/kg. This water increases the CO₂ loading from 0.82 to 2.07 mol/kg:

```python
import skarstrom as sk

sim = sk.Simulation.new(title="APDES-NFC at the feed state")
for name in ("Nitrogen", "CarbonDioxide", "Water"):
    sim.add_component(name)
adsorbent_id = sim.add_library_adsorbent("apdes_nfc_stampi2020")
ads = sim.adsorbents.by_id(adsorbent_id)

def params(node):
    return {name: node.get(name) for name in node.fields}

T, P = 293.15, 1e5
q_w = sk.evaluate_isotherm("gab", params(ads.isotherm["Water"]), pressure=0.0115 * P, temperature=T)[0]
co2 = params(ads.isotherm["CarbonDioxide"])
dry = sk.evaluate_isotherm("toth_humid", co2, pressure=400e-6 * P, temperature=T)[0]
humid = sk.evaluate_isotherm("toth_humid", co2, pressure=400e-6 * P, temperature=T, water_loading=q_w)[0]
print(f"water {q_w:.2f}, CO2 dry {dry:.2f}, CO2 humid {humid:.2f} mol/kg")
# water 2.82, CO2 dry 0.82, CO2 humid 2.07 mol/kg
```

In a bed, the CO₂ isotherm reads the water that is actually adsorbed in each cell. Thus the humid capacity occurs only behind the water front. The illustrative deck `Illustrative_Humid_DAC_Breakthrough` sends this feed through a column of APDES-NFC. The water front leaves the bed first, then the CO₂ front, with the humid loading behind it. See [Humid feeds](tsa-regeneration.md#6-humid-feeds) in the TSA tutorial.


## CO2 with the gas humidity (Toth CATSO)

**Kind `toth_catso`** (label `Toth CATSO (CO2 with water, Grossmann 2025)`): the Collaborative Adsorption Toth with Site Obstruction (CATSO) model of Grossmann, Saenz-Cavazos, Ferru, Williams and Mazzotti, *Ind. Eng. Chem. Res.* 64 (2025) 7165–7175, doi:[10.1021/acs.iecr.4c04581](https://doi.org/10.1021/acs.iecr.4c04581), Eqs. 8–11 and 14–18. Water has two effects on CO₂:

1. It blocks part of the dry sites (a competitive term).
2. It makes new sites in proportion to its coverage of the first monolayer (a collaborative term).

The model gives the small decrease in CO₂ uptake at low humidity, and the constant uptake above approximately 40 % relative humidity. [`toth_wadst`](#co2-with-adsorbed-water-toth-wadst-and-humid-toth) cannot give these effects (Sect. 3.4 of the paper).

$$
q_i^* = \frac{q_s\,b\,P_i}{\left[1 + (b P_i)^{t} + (b_{H_2O}\,x)^{t}\right]^{1/t}}
      + \Theta(x)\,\frac{q_{s,wet}\,b_{wet}\,P_i}{\left[1 + (b_{wet} P_i)^{t_{wet}}\right]^{1/t_{wet}}}
$$

$$
\Theta(x) = \left(1 - w(x)\right) K x + w(x), \qquad w(x) = \frac{1}{1 + e^{-S (x - x_m)}}
$$

Each site is a temperature-dependent Toth with its own reference temperature (Eqs. 9–11 of the paper, the form of [Toth 2](#toth-2-temperature-dependent)):

$$
q_s = q_{s,0} \exp\negthinspace\left[\chi\left(1 - \frac{T}{T_0}\right)\right], \qquad
b = b_0 \exp\negthinspace\left[\frac{\Delta H}{R T_0}\left(\frac{T_0}{T} - 1\right)\right], \qquad
t = t_0 + \alpha\left(1 - \frac{T_0}{T}\right)
$$

- **The humidity.** $x = P\,y_{H_2O} / p_{sat,H_2O}(T)$ is the relative humidity of the gas component named `Water` in the same cell, as a fraction (not %). $p_{sat}$ is the saturation pressure of water at the solid temperature, as for the [GAB kinds](#gab-and-bet-water-and-other-vapours). This kind reads the **gas** humidity, not the adsorbed water loading. This is the model of the paper, and the paper fits its water parameters ($b_{H_2O}$, $K$) in relative humidity. Thus the CO₂ capacity follows the gas humidity immediately, also when the water uptake is slow.
- **The sign of $\Delta H$.** $\Delta H$ is positive for exothermic adsorption, as in [Toth 2](#toth-2-temperature-dependent). The paper gives it as a negative value. Enter $-\Delta H_{paper}$.
- **Units.** $b_0$ is in Pa⁻¹. The paper gives kPa⁻¹: divide by 1000. $b_{H_2O}$ multiplies the relative humidity, so it has no unit.
- **The dry limit.** At $x = 0$, the competitive term is the dry Toth. The wet site keeps the weight $\Theta(0) = w(0) = 1/(1 + e^{S x_m})$, 1.8×10⁻⁴ with the defaults. This is the form of the paper. Thus the dry loading is not exactly the dry Toth. A deck without a `Water` component has $x = 0$ everywhere, and the deck checks warn.
- **Near dry gas.** With $t < 1$, the slope of $(b_{H_2O} x)^t$ is infinite at $x = 0$. Below $x = 10^{-6}$, the engine continues the term linearly to 0. Thus the slope stays finite and the dry limit stays exact. The engine uses 0 for a negative $x$ (a transient iterate of the solver). The engine smooths the CO₂ partial pressure as for Toth 2 (see *Mole fractions near zero* at the top of the page).
- **Heat of adsorption.** With the heat-of-adsorption mode `isotherm`, the engine calculates the isosteric heat at a constant water partial pressure (that of the cell). Thus the relative humidity follows $p_{sat}(T)$ in the temperature derivative.
- **Mixtures.** The loading depends on a different component (water). Thus the IAST mixing rule refuses the kind with a deck-check error. Use the mixing rule `none`. The isotherm of water (for example `gab`) does not depend on CO₂. A liquid deck refuses the kind.

| Symbol | Name | Description | Unit | Default (triamine-grafted alumina) |
|--------|------|-------------|------|------|
| $T_0$ | `T_0_dry`, `T_0_wet` | Reference temperature of each site | K | 308, 298.15 |
| $q_{s,0}$ | `q_s0_dry`, `q_s0_wet` | Site capacity at $T_0$ | mol kg⁻¹ | 1.17, 0.60 |
| $\chi$ | `chi_dry`, `chi_wet` | Capacity temperature coefficient | - | 0.49, 0.2 |
| $b_0$ | `b0_dry`, `b0_wet` | Affinity at $T_0$ | Pa⁻¹ | 2.96, 0.04 |
| $\Delta H$ | `dH_dry`, `dH_wet` | Affinity energy ($-\Delta H_{paper}$, positive) | J mol⁻¹ | 77 800, 0 |
| $t_0$ | `t0_dry`, `t0_wet` | Toth exponent at $T_0$ | - | 0.25, 1.0 |
| $\alpha$ | `alpha_dry`, `alpha_wet` | Exponent temperature coefficient | - | 0.19, 6.2 |
| $b_{H_2O}$ | `b_H2O` | Water affinity in the competitive term | - | 0.064 |
| $K$ | `K` | Slope of the monolayer coverage, $\Theta \approx K x$ below $x_m$ | - | 2.28 |
| $x_m$ | `x_m` | Relative humidity of monolayer saturation | - | 0.43 |
| $S$ | `S` | Sharpness of the transition to $\Theta = 1$ | - | 20 |

The defaults are the values of the paper for its triamine-grafted alumina (dry site: Table 4. Wet site and water terms: Table 6, CATSO column). The paper fits $b_{H_2O}$, $K$ and $x_m$ to its single-component water data, and it selects $S = 20$. It gives no unit for $b_{H_2O}$. With $K x_m = 0.98 \approx 1$ and $S = 20$, the humidity in Eqs. 15–18 of the paper is a fraction. With these values, the kind gives the measured 400 ppm CO₂ uptakes at 25 °C of the SI of the paper (Table S1) within 0.06 mol kg⁻¹, from dry gas to 90 % relative humidity. This includes the decrease at 10 %:

```python
import skarstrom as sk

p_co2 = 400e-6 * 101325.0  # 400 ppm at 1 atm [Pa]
for rh in (0.0, 0.1, 0.5, 0.9):
    q = sk.evaluate_isotherm("toth_catso", {}, pressure=p_co2, temperature=298.15, relative_humidity=rh)[0]
    print(f"RH {rh:.0%}: CO2 {q:.3f} mol/kg")
# RH 0%: 0.486, RH 10%: 0.471, RH 50%: 0.729, RH 90%: 0.702 mol/kg
```

**Fitting.** `skarstrom.fit_isotherm("toth_catso", ..., relative_humidity=...)` fits the data as the paper does. Points at relative humidity 0 fit the dry site. Points above 0 fit the wet site. The fitter holds a site without points at the values you give (the defaults, or `fixed=`). With humid data only, give the values of the dry fit. The fitter always holds the water parameters ($b_{H_2O}$, $K$, $x_m$, $S$) at the values you give. The paper fits them to the single-component water isotherm.

## Water on CALF-20 (Cubic-Langmuir and dual-site Langmuir water factors)

On the MOF CALF-20, water removes CO₂ sites. It does not add sites. Nguyen et al., *Ind. Eng. Chem. Res.* 63 (2024) 3265–3281 (ChemRxiv preprint doi:10.26434/chemrxiv-2023-f3rzv), give two models for this. The engine has the two models.

**Kind `cubic_langmuir`: a type V water isotherm.** The label is `Cubic-Langmuir (type V water, Nguyen 2024)`. The paper calls it Cubic-Langmuir. The PhD thesis of T. T. T. Nguyen (University of Alberta, 2021) calls the same form Quadratic-Langmuir. In the water concentration in the gas, $C = P y_i / (R T)$ [mol m⁻³]:

$$
q_i^* = q_{sb}\,\frac{b_1 C + 2 b_2 C^2 + 3 b_3 C^3}{1 + b_1 C + b_2 C^2 + b_3 C^3} + q_{sd}\,\frac{d\,C}{1 + d\,C}
$$

$$
b_j = b_{0,j} \exp\negthinspace\left(-\frac{\Delta U_1}{R T}\right) \quad (j = 1, 2, 3), \qquad
d = d_0 \exp\negthinspace\left(-\frac{\Delta U_2}{R T}\right)
$$

The three $b_j$ have one energy. $\Delta U_1, \Delta U_2 < 0$ for exothermic adsorption. This is the sign of the paper, not the sign of `q1` of the Langmuir kinds. A negative $b_{0,1}$ gives the anti-Langmuir start below the inflection.

| Symbol | Name | Description | Unit | Default (CALF-20, adsorption branch) |
|--------|------|-------------|------|------|
| $q_{sb}$ | `q_sb` | Capacity of the cooperative (type V) term | mol kg⁻¹ | 1.629 |
| $b_{0,1}$ | `b0_1` | First coefficient (can be negative) | m³ mol⁻¹ | −2.685×10⁻¹⁷ |
| $b_{0,2}$ | `b0_2` | Second coefficient, ≥ 0 | (m³ mol⁻¹)² | 1.158×10⁻¹⁶ |
| $b_{0,3}$ | `b0_3` | Third coefficient, ≥ 0 | (m³ mol⁻¹)³ | 5.374×10⁻¹⁷ |
| $\Delta U_1$ | `dU1` | Energy of the $b_j$ | J mol⁻¹ | −97 990 |
| $q_{sd}$ | `q_sd` | Capacity of the Langmuir term | mol kg⁻¹ | 5.781 |
| $d_0$ | `d0` | Langmuir affinity pre-exponential | m³ mol⁻¹ | 8.773×10⁻¹² |
| $\Delta U_2$ | `dU2` | Energy of $d$ | J mol⁻¹ | −64 720 |

The defaults are the adsorption-branch values of the paper. The loadings are per kg of the structured sorbent (80 wt% CALF-20, 20 wt% binder).

- **Limits.** The loading is defined only where the denominator is positive. The deck checks find the minimum of $1 + b_1 C + b_2 C^2 + b_3 C^3$ over $0 \le C \le C_{sat}(T)$ (`CubicLangmuirDenominatorMin`). They do this at each temperature from the lowest to the highest of the deck (initial gas and wall, inlet streams). A minimum at or below 0 is an error. $C_{sat}$ comes from the saturation pressure of the component. Above saturation, the form continues smoothly. The isotherm does not model condensation (see [GAB, safe limits](#gab-and-bet-water-and-other-vapours)).
- **Positivity.** With $b_{0,1} < 0$, the first term is negative at small $C$. Where the sum is negative, the engine holds the loading at 0. Below $C = 0$ (a transient iterate of the solver), the loading follows its Henry line $(q_{sb} b_1 + q_{sd} d)\,C$.
- **Hysteresis.** The paper also fits the desorption branch of the hysteresis loop as a separate parameter set. A deck can store this branch and select it for each step: see [Isotherm hysteresis](#isotherm-hysteresis-a-desorption-branch-per-step).
- **Mixtures.** The kind is not competitive. Water follows only its own concentration. Under the [IAST mixing rule](#mixture-loadings-the-mixing-rule-and-iast), its spreading pressure has a closed form, $\psi = q_{sb} \ln(1 + b_1 C + b_2 C^2 + b_3 C^3) + q_{sd} \ln(1 + d\,C)$ (in the pure pressure, with $C = P/(RT)$). For a negative Henry slope $q_{sb} b_1 + q_{sd} d$, the engine integrates the floored loading numerically.
- **When to use it.** Use it for a water isotherm with a type V (S-shaped) step, as on CALF-20 and other hydrophobic MOFs. The [GAB kinds](#gab-and-bet-water-and-other-vapours) are for type II and type III isotherms. They cannot follow the low loading below the step.

**Water factors on the dual-site Langmuir kinds.** Each dual-site Langmuir kind (`dual_site_langmuir_p`, `dual_site_langmuir_c` and their extended forms) has four optional parameters. They decrease the loading as the adsorbed water loading $q_w$ [mol kg⁻¹] of the same adsorbent increases (`DslWaterFactors` in `isotherm.h`):

$$
q_i^* = \sum_{k=1}^{2} \frac{q_{s,k}\,B_{k,i}\,c_i}{1 + \sum_{j \in \mathcal{S}(i)} B_{k,j}\,c_j} \cdot \frac{1}{1 + \lambda_k\,q_w^{\lambda_3}}, \qquad
B_{k,i} = b_{k,i}\,e^{q_{k,i}/(R T)}\,e^{-\gamma_2 q_w}
$$

The pure kinds have only their own term in the denominator. $c_i$ is the concentration on the `_c` kinds and the partial pressure on the `_p` kinds. $q_{s,k}$ is `m1` or `m2`.

| Symbol | Name | Description | Unit | Default |
|--------|------|-------------|------|------|
| $\lambda_1$ | `lambda1` | Capacity factor of site 1 | (kg mol⁻¹)^λ₃ | 0 |
| $\lambda_2$ | `lambda2` | Capacity factor of site 2 | (kg mol⁻¹)^λ₃ | 0 |
| $\lambda_3$ | `lambda3` | Exponent of $q_w$ | - | 0 |
| $\gamma_2$ | `gamma2` | Affinity factor | kg mol⁻¹ | 0 |

- **Defaults.** All four are 0. This gives the dry isotherm exactly. $\lambda_3$ alone changes nothing. With $\lambda_3 = 0$, $q_w^0 = 1$, and the capacity factor is then a constant. A deck writes the four fields only when one of them is set. Thus decks without them save and load unchanged.
- **The water loading.** $q_w$ is the actual (rate-equation) loading of the component named `Water` on the same adsorbent, as for [`toth_humid`](#co2-with-adsorbed-water-toth-wadst-and-humid-toth). Its own isotherm (for example `cubic_langmuir`) gives it. The engine uses 0 for a negative $q_w$. Without a `Water` component, the deck checks warn and the isotherm is dry.
- **Competition.** The other components of an extended kind (N₂) keep their factors at 0. They continue to compete with CO₂ in the shared denominators. The affinity factor of CO₂ also acts in those denominators.
- **The values of the paper.** For CO₂ on CALF-20, the paper uses the capacity factors $\lambda_1 = 0.0066$, $\lambda_2 = 2.483$ and $\lambda_3 = 3.55$ ($q_w$ in mol kg⁻¹), and no affinity factor. Its dry isotherm is the dual-site Langmuir of the SI (Table S2). The factors were fitted to competitive data at 22 °C in pure CO₂ only. The paper says that their dependence on temperature and on the CO₂ partial pressure is not validated.
- **Mixtures.** With a factor set, the loading depends on the loading of a different component. Thus the IAST mixing rule refuses the isotherm with a deck-check error. Use the mixing rule `none`. With the factors at 0, the kind can mix under IAST as usual.

**From Python and the fitter.**

- `skarstrom.evaluate_isotherm(..., water_loading=q_w)` evaluates a dual-site Langmuir kind with its factors at a given water loading.
- `skarstrom.fit_isotherm(..., water_loading=...)` holds the factors at 0 for dry data. With points at $q_w > 0$, it fits $\lambda_1$, $\lambda_2$ and $\lambda_3$, and it holds $\gamma_2$ at 0.
- For `cubic_langmuir`, the fitter searches the $b_j$ and $d$ at the reference temperature.

```python
import skarstrom as sk

R, T = 8.31446261815324, 295.15
p_sat = 2642.0  # water at 22 C, approximately [Pa]
water = sk.evaluate_isotherm("cubic_langmuir", {}, pressure=[0.1 * p_sat, 0.5 * p_sat, 0.9 * p_sat], temperature=T)
co2 = {"m1": 2.387, "b1": 5.519e-7, "q1": 35060, "m2": 3.271, "b2": 5.187e-8, "q2": 28950,
       "lambda1": 0.0066, "lambda2": 2.483, "lambda3": 3.55}
dry = sk.evaluate_isotherm("dual_site_langmuir_c", co2, pressure=0.95e5, temperature=T)[0]
humid = sk.evaluate_isotherm("dual_site_langmuir_c", co2, pressure=0.95e5, temperature=T, water_loading=2.08)[0]
print(f"water {water.round(2)} mol/kg; CO2 dry {dry:.2f}, at q_w = 2.08: {humid:.2f} mol/kg")
```

---

## Isotherm hysteresis: a desorption branch per step

Some isotherms have a hysteresis loop. The desorption branch is not on the adsorption branch, and a paper fits each branch as a separate parameter set (for example, water on CALF-20, [above](#water-on-calf-20-cubic-langmuir-and-dual-site-langmuir-water-factors)). The engine stores the adsorption branch as the isotherm of the component. Next to it, the engine stores the parameters that are different on the desorption branch. Each step selects the branch for all its cells.

- **The branch of a step.** `step[<id>].isotherm_branch` is `adsorption` (the default) or `desorption`. In Python: `sim.steps["Purge"].isotherm_branch = "desorption"`.
- **The desorption parameters.** `ads.set_desorption("Water", {"q_sb": 0.731, ...})` lists the parameters of the isotherm of the component that have a different value on the desorption branch. The adsorption branch and the desorption branch share the other parameters (here, the energies). Each listed value is the registry parameter `adsorbent[<id>].desorption[<component>].<name>`. It has the unit of the isotherm parameter of the same name. A new mapping replaces the old mapping. An empty mapping removes the branch. When the isotherm kind of the component changes, the engine removes the names that the new kind does not have.
- **What a desorption step changes.** On a desorption step, all isotherm evaluations of the component use the desorption values. These are the equilibrium loading, the isotherm slope of the rate model, and the heat of adsorption in the `isotherm` mode. A component without desorption parameters, and all adsorption steps, use the stored isotherm. The engine copies a competitive kind as a whole. Thus the components that share it keep their shared denominator.
- **Limits.**
    - The switch is for each step, not for each cell.
    - The engine does not follow the sign of $dq/dt$.
    - The engine does not model scanning curves inside the loop. A cell that changes from uptake to release in a step stays on the branch of the step.
    - At a step change, the equilibrium loading changes immediately to the other branch. The rate model then moves the loading towards it.
    - The IAST mixing rule has no branch switch. Thus the deck checks refuse desorption parameters under IAST.
- **Decks.** A deck writes the branch of a step and the desorption parameters only when they are set. Decks without them save and load unchanged.

The library entry [CALF-20 (structured, with water)](adsorbent-library.md) has the desorption branch of its water isotherm (Nguyen et al., preprint Table 2):

```python
import skarstrom as sk

sim = sk.Simulation.new(title="CALF-20 water hysteresis")
sim.add_component("Water")
ads = sim.add_adsorbent("CALF-20")
ads.set_isotherm("cubic_langmuir", {"Water": {}})
ads.set_desorption("Water", {"q_sb": 0.731, "b0_1": -5.405e-17, "b0_2": 1.825e-16,
                             "b0_3": 7.311e-16, "q_sd": 8.940, "d0": 7.879e-12})
print(sim["adsorbent[1].desorption[Water].q_sd"])  # 8.94
```

## Partial pressure or fugacity: the isotherm pressure basis

!!! note "New in 0.21"
    The parameter `adsorbent[<id>].isotherm_pressure_basis[<component>]` (`partial_pressure`, `fugacity`).

Each component of each adsorbent has an **isotherm pressure basis**. This is the variable that its isotherm reads in place of the partial pressure:

| Value | The isotherm reads | The concentration kinds read |
|---|---|---|
| `partial_pressure` (default) | $p_i = y_i P$ | $p_i/(RT)$ |
| `fugacity` | $f_i = \phi_i\thinspace y_i P$ | $f_i/(RT)$ |

$\phi_i$ is the fugacity coefficient of the component in the gas mixture of the cell. It comes from the [cubic equation of state](equation-of-state.md#real-gas-cubic-equation-of-state) of the deck (`fluid.equation_of_state`) at the gas temperature, pressure and composition of the cell. The concentration kinds read $f_i/(RT)$, not $y_i C$. Thus a fit to the concentrations $p/(RT)$ keeps its meaning. All kinds read the basis variable in the same way. Thus the parameters and the formulas of this page do not change. Only the argument changes. A competitive kind reads each component on the basis of that component.

- **The ideal gas and a liquid.** $\phi_i = 1$. Thus the two bases give the same results, bit for bit. The basis is important only with a cubic.
- **When to use it.** An isotherm fitted to high-pressure data in the fugacity (usual for CO₂, CH₄ and H₂ above approximately 10 bar) is on the fugacity basis. On the partial-pressure basis, the same parameters give a loading that is too high where $\phi_i < 1$. A library fit to partial pressures stays on the default. The [isotherm fitter](isotherm-fitting.md#fitting-on-the-fugacity-basis) can fit on the two bases.
- **IAST.** The [IAST mixing rule](#mixture-loadings-the-mixing-rule-and-iast) works in the basis variable of each component. $P y_i = x_i P_i^\circ$ becomes $f_i = x_i f_i^\circ$. Here $f_i^\circ$ is the fugacity at which the pure isotherm gets the spreading pressure $\psi$. In the fugacity, this is the exact form of IAST for a real gas (an ideal adsorbed phase in equilibrium with the gas mixture).
- **The heat of adsorption.** The stored heat of adsorption is on the basis of the isotherm. So is the isosteric heat of the [heat-of-adsorption mode](energy-balance.md#heat-of-adsorption-from-the-isotherm) `isotherm`. On the fugacity basis, $q_{st,f} = R T^2(\partial \ln f_i/\partial T)_q$. For each mole adsorbed, the energy balance releases $q_{st,f} + \bar h_i^R$ on the fugacity basis, and $\bar Z_i\thinspace q_{st,p}$ on the partial-pressure basis ([Energy Balance, real gas](energy-balance.md#real-gas-cubic-equation-of-state)).
- **What stays on the partial pressure.** Condensation (the wall film and the liquid hold-up) and the reaction activities stay on the partial-pressure basis. With a cubic, they are approximations.
- **Vapours.** The GAB kinds read the relative pressure of their basis variable: $f_i/p_{sat}$ on the fugacity basis. `toth_catso` reads the relative humidity of water from the basis of water. $p_{sat}$ stays the saturation pressure, not the saturation fugacity. Thus use the fugacity basis for these kinds only with a fit made in the same way.
- **The rate models.** The capacity factor of the series-resistance coefficient and the macropore ratio evaluate the isotherm on its basis, against the gas concentration $y_i C$.

```python
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
sim.fluid.equation_of_state = "peng_robinson"
ads = sim.adsorbents["13X"]
ads.isotherm_pressure_basis["CarbonDioxide"] = "fugacity"
print(ads.isotherm_pressure_basis["CarbonDioxide"])   # 1: fugacity
print(sim.get_text(f"adsorbent[{ads.id}].isotherm_pressure_basis[Nitrogen]"))   # 0: partial_pressure
```

A deck saves the basis only for the components on the fugacity basis. Thus a deck on the default basis saves as before. An older engine cannot load a deck that has a component on the fugacity basis.

## Mixture loadings: the mixing rule and IAST

Each adsorbent has a **mixing rule**. The rule sets how the isotherms of its components combine into mixture loadings. It is one switch for each adsorbent: the registry parameter `adsorbent[<id>].mixing_rule`, or `ads.mixing_rule` and `ads.set_mixing_rule(kind)` in Python.

- **`none`** (the default). Each deck written before the switch existed loads with this rule. The engine evaluates the isotherm of each component independently, at its partial pressure. Components compete only if they share an extended (competitive) kind, through the denominator of that kind.
- **`iast`**: **Ideal Adsorbed Solution Theory** (Myers and Prausnitz, *AIChE J.* 11 (1965) 121). The engine predicts the mixture loadings from the **pure-component** isotherms of the components only. Each component keeps its own kind and parameters, so the kinds can be different (for example, Toth for one component and dual-site Langmuir for a different component). No mixture data are necessary.

Under IAST, the adsorbed phase is an ideal solution in which all components have the same reduced spreading pressure $\psi$. With $q_i^\circ$ the pure isotherm of component $i$ at the local temperature:

$$
\psi_i(P) = \int_0^{P} \frac{q_i^\circ(p)}{p}\thinspace dp, \qquad
P \thinspace y_i = x_i \thinspace P_i^\circ, \qquad
\psi_i(P_i^\circ) = \psi \ \text{for every } i, \qquad
\sum_i x_i = 1
$$

$$
\frac{1}{q_T} = \sum_i \frac{x_i}{q_i^\circ(P_i^\circ)}, \qquad q_i^* = x_i \thinspace q_T
$$

| Symbol | Description | Unit |
|--------|-------------|------|
| $\psi$ | Reduced spreading pressure of the mixture | mol kg⁻¹ |
| $P_i^\circ$ | Pressure at which pure $i$ gets $\psi$ | Pa |
| $x_i$ | Mole fraction of $i$ in the adsorbed phase | - |
| $q_T$ | Total mixture loading | mol kg⁻¹ |

**How the engine solves it.** In each cell and at each residual evaluation, the engine finds $\psi$ by a bracketed Newton iteration on $\ln \sum_i x_i$. The iteration starts from the previous value of the cell.

- **Closed forms of $\psi$.** The spreading-pressure integral has a closed form for Henry, the Langmuir and dual-site Langmuir kinds (the two bases), Freundlich, Sips, dual-site Sips, Sips 2, Arrhenius Sips, Extended Langmuir–Freundlich, Anti-Langmuir, the GAB kinds, Cubic-Langmuir and Multi-Site Langmuir ($\psi = q_{max}[(1 - a)(1 - v) - a \ln v]$).
- **Toth.** Toth and Toth 2 have no elementary integral. With $w = (b p)^v$ and $u = w/(1+w)$, the integral is an incomplete beta function, $\psi = (q_s/v) \int_0^u x^{1/v - 1}/(1 - x)\,dx$. The engine sums it as a series: in $u$ for $w \le 1$, and in $1/(1+w)$ with the digamma function above. The sum is accurate to a few units in the last place.
- **Redlich–Peterson.** The engine uses a 48-point Gauss–Legendre rule in $\ln p$ over $[\ln P - \ln 10^{10},\ \ln P]$. Below that window, the engine uses a linear isotherm, which adds $q(10^{-10} P)$. In one solve, each Redlich–Peterson component keeps the last point that it evaluated. $\psi$ at a pressure near that point is the value at that point plus a short Gauss–Legendre integral. The integral has 4 to 16 nodes for each chunk. The chunk length comes from the distance $\pi/v$ of the singularities of the integrand in $\ln p$. The result agrees with the full rule to round-off.
- **Toth–Aranovich–Donohue.** The engine writes $\psi = \psi_{Toth} + \int_0^P q_{Toth}\thinspace(g - 1)/p\,dp$, where $g = (1 - b_3 p)^{-n}$. The first term has the form above. The second term uses a 48-point Gauss–Legendre rule in $\ln v$ with $v = -\ln(1 - b_3 p)$, which removes the pole. Near the last evaluated point, the engine adds a short integral, as for Redlich–Peterson.
- **The inverse.** The inverse $\psi_i \mapsto P_i^\circ$ is analytic for Henry, the single-site Langmuir kinds, Freundlich, the Sips family (Sips, Sips 2, Arrhenius Sips, Extended Langmuir–Freundlich) and Anti-Langmuir. For the other kinds, the engine uses a Newton iteration.
- **Failure.** If the iteration on $\psi$ does not converge, the loadings of the cell are NaN.
- **Kinds without an IAST form.** A kind without an IAST form is an error. The engine never uses it as inert. The deck checks refuse the CO₂-with-water kinds (`toth_wadst`, `toth_humid`, `toth_catso`) and a dual-site Langmuir with its [water factors](#water-on-calf-20-cubic-langmuir-and-dual-site-langmuir-water-factors) set.

**Exact limits.** A single adsorbing component gives its pure isotherm at its partial pressure. Langmuir isotherms with **equal saturation capacities** give the extended Langmuir model. With different capacities, extended Langmuir is not thermodynamically consistent, but IAST is.

**Absent components.** The integrator can make a zero or negative gas mole fraction in front of a front. A component with such a mole fraction gets the infinite-dilution limit of IAST, $q_i^* = y_i P q_T / P_i^\circ(\psi)$. This is linear in $y_i$. Thus the loading is smooth through $y_i = 0$, as for the extended kinds. Inert components never adsorb.

**Trace levels.** The IAST solve has two special cases near zero mole fraction.

1. A positive mole fraction at or below $10^{-150}$ takes the infinite-dilution limit above. (The decreasing tail of a front gets subnormal values, where the spreading pressure underflows.)
2. A Sips-family term with an exponent $n < 1$ has an infinite Henry slope. The Sips family is Sips, Sips 2, Arrhenius Sips, Extended Langmuir–Freundlich, and the extended Sips kinds in their pure limit. The infinite-dilution loading $y_i P q_T / P_i^\circ(\psi)$ of an absent component then goes to infinity as $\psi \to 0$. This occurs at the edge of a bed that starts in an inert gas. Below $p_0 = 10^{-4} P$ ($P$ the total pressure), the engine replaces such a term with $q = A t / (1 + B t)^k$, $t = p / p_0$, $0 < k \le 1$. The three constants give the Sips value and slope at $p_0$, and the Sips spreading pressure $\psi(p_0) = (q_s / n) \ln(1 + z_0)$. The loading is monotone with a finite Henry slope. Above $p_0$, $\psi$ is the Sips closed form. Thus the IAST loadings are exact for each component with $y_i \ge 10^{-4}$. Dual Site Sips continues each site with an exponent $n < 1$ in the same way. Its $\psi$ stays the sum of the two site integrals.

A Freundlich term ($q = (a p)^n$, also `freundlich_c`, whose IAST form is the same power law) with $n < 1$ has the same divergence. The form above cannot keep its spreading pressure: for a pure power law, $\psi(p_0)/q(p_0) = 1/n$ is the upper limit of that family. Thus, below $p_0$, the engine replaces the Freundlich term with a Langmuir term plus a Henry term,

$$q = q_0 \left[\frac{A t}{1 + B t} + C t\right], \qquad \psi = q_0 \left[\frac{A}{B}\ln(1 + B t) + C t\right], \qquad t = p/p_0,\ q_0 = (a p_0)^n,$$

with $A = (1-n)(1+B)^2/B$ and $C = 1 - (1-n)(1+B)/B$ (the value and the slope at $p_0$). $B$ is the root of $x\,[x \ln x - (x - 1)]/(x-1)^2 = 1/n$, $x = 1 + B$ (the spreading pressure $\psi(p_0) = q_0/n$).

- $A$ and $C$ are positive for all $0 < n < 1$. Thus the loading is monotone, and the IAST loadings are exact for each component with $y_i \ge 10^{-4}$.
- The Henry slope is $q_0 [1 + (1-n)(1+B)] / p_0$: approximately 8 $q_0/p_0$ at $n = 0.5$, 48 at $n = 0.3$ and 315 at $n = 0.2$. It increases as $e^{1/n}$.
- Thus **IAST refuses a Freundlich exponent below 0.2** ($v > 5$ for `freundlich`, $n < 0.2$ for `freundlich_c`) with a deck-check error (`kIastMinFreundlichExponent` in `iast.h`). Use a Sips isotherm (its low-loading limit is Freundlich), or the mixing rule `none`.

Only the IAST solve (and thus `skarstrom.evaluate_iast`) uses these continuations. `skarstrom.evaluate_isotherm` and the fitter give the published isotherm.

**Which kinds to use.** Give each component its pure-component kind. Under IAST, the engine uses an extended kind in its pure-component limit, so it does not apply the competition term of that kind. The solver log warns about such a combination at the start of a run.

**Limits.**

- IAST assumes an ideal adsorbed phase. Strongly non-ideal mixtures need activity coefficients (Real Adsorbed Solution Theory, RAST). The engine does not have RAST.
- The isotherm of each component must give its pure loading correctly down to low pressure, because the spreading-pressure integral starts at zero.
- IAST costs more for each residual evaluation than an extended kind: a few Newton iterations for each cell, and each iteration inverts the spreading pressure of each component. On the example decks with dual-site Langmuir isotherms, a residual evaluation takes approximately three times as long. The number of integrator steps almost does not change. With Toth isotherms, a residual evaluation takes approximately 3.5 times as long as with dual-site Langmuir (Perez 2019 A, one cycle: 0.70 ms against 0.15 ms for each residual evaluation).

To check mixture loadings without a simulation, call `skarstrom.evaluate_iast(kinds, params, pressure, temperature, mole_fraction)` with one pure kind and one parameter set for each component. For components on the [fugacity basis](#partial-pressure-or-fugacity-the-isotherm-pressure-basis), give $\phi_i y_i$ as the mole fractions. The solve then works in the fugacities.

---

## Isotherms of a liquid fluid

In a liquid, the loading depends on the concentration of the solute, not on a partial pressure. The pressure of a liquid bed is a hydraulic pressure, and an isotherm in $P y_i$ would change the loading with that pressure. Thus a liquid deck accepts only the kinds that read a concentration (`IsothermKindAllowedForLiquid` in `isotherm_kinds.h`):

| Kind | On a liquid |
|---|---|
| `single_site_langmuir_c`, `dual_site_langmuir_c`, `extended_single_site_langmuir_c`, `extended_dual_site_langmuir_c` | Unchanged: $C_i = x_i C$, with $C$ from the liquid equation of state, in place of $P y_i/(R T)$ |
| `freundlich_c` | $C_i = x_i C$ (see [Freundlich in concentration](#freundlich-in-concentration)) |
| `henry`, `sips`, `sips_2`, `toth`, `toth_2`, `redlich_peterson` | $C_i = x_i C$ in place of $P_i = P y_i$ in the formulas above (`IsothermReadsConcentrationOnLiquid`) |
| `inert` | Unchanged |

$x_i$ is the mole fraction of the component in the liquid (the $y_i$ of the deck). For the third group, each parameter that multiplies $P_i$ takes the unit of the concentration basis:

| Kind | Parameter | Gas unit | Liquid unit |
|---|---|---|---|
| `henry` | $k$ | mol kg⁻¹ Pa⁻¹ | m³ kg⁻¹ (mol kg⁻¹ per mol m⁻³) |
| `sips`, `toth`, `redlich_peterson` | $b$ | Pa⁻¹ | m³ mol⁻¹ |
| `redlich_peterson` | $a$ | mol kg⁻¹ Pa⁻¹ | m³ kg⁻¹ |
| `sips_2` | $B_1$ | Pa⁻¹ | m³ mol⁻¹ |
| `toth_2` | $b_0$ | Pa⁻¹ | m³ mol⁻¹ |

The temperature terms ($Q$, $B_2$, $\Delta H_0$ and the others) do not change. A gas deck is not affected.

A liquid deck refuses all other kinds, and the error names the kind. These kinds are the partial-pressure Langmuir kinds, Freundlich in $P_i$, Anti-Langmuir, the Sips variants in $P_i$ (dual-site, extended, Arrhenius, Extended Langmuir–Freundlich), the GAB kinds, `toth_wadst`, `toth_humid`, `toth_catso` and Cubic-Langmuir. A liquid deck also refuses:

- a heat of adsorption from the isotherm,
- the `isosteric_rt` heat convention (the two use ideal-gas relations),
- the dual-site Langmuir water factors.

**IAST on a liquid.** The [IAST mixing rule](#mixture-loadings-the-mixing-rule-and-iast) works on the concentration basis. The total "pressure" of the solve is $C$. Thus the "partial pressure" of each component is $c_i = x_i C$, and the spreading pressure is $\psi = \int_0^{c_i^\circ} q_i^\circ(c)/c\,dc$. The kinds in $P y_i$ read $c$ as above. The concentration kinds use their parameters without a change.

**Fitting liquid data.** The isotherm fitter takes points in $(P, y, T)$. For concentration data on a liquid, use $y = 1$ and:

- $P = c R T$ for the concentration kinds (`*_c`, `freundlich_c`),
- $P = c$ for the kinds that read $c$ on a liquid (`henry`, `sips`, `sips_2`, `toth`, `toth_2`, `redlich_peterson`).

The fitted parameters are then those of the liquid deck. In C++, `isofit::ConcentrationBasisPoints` makes these points. The fitter has no default set-up for `redlich_peterson`. For that kind, give all parameters with bounds (see [Isotherm Fitting](isotherm-fitting.md#models)).

---

When you have selected an isotherm, select a [kinetic rate model](kinetic-models.md) for it. The rate model sets how fast the loading moves towards $q_i^*$.
