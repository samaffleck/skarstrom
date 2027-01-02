# Isotherm Fitting

<!-- doc-setup
import numpy as np
import skarstrom
sim = skarstrom.examples.Perez2019_A.load()
sim.edit.set_isotherm_kind("13X", "CarbonDioxide", "sips")
sim.save("my_deck.json")
p = np.array([0.1, 0.25, 0.5, 1.0, 2.0, 4.0]) * 1e5
q = np.array([1.06, 1.94, 2.76, 3.47, 4.01, 4.36])
T_all = np.repeat([298.15, 323.15], 6)
p_all = np.tile([0.1, 0.25, 0.5, 1.0, 2.0, 4.0], 2) * 1e5
q_all = np.array([1.06, 1.94, 2.76, 3.47, 4.01, 4.36, 0.5, 1.1, 1.8, 2.5, 3.1, 3.6])
q_water = np.array([1.0, 2.1, 3.3, 4.2, 5.5])
-->

This page tells how to fit [isotherm models](isotherms.md) to measured equilibrium points, and how to fit sorbent degradation parameters to ageing data. Read [Isotherm Models](isotherms.md) first for the kinds and their parameter names. To fit deck parameters to breakthrough or cycle data, use calibration instead ([Parameterisation](parameterisation.md)).

The fitter uses the isotherm code of the engine. Thus the fitted parameters have exactly the meaning that they have in a simulation. The fitter needs no column, cycle or deck. It is the quick way from a table of uptake data to model parameters.

| Item | Python | C++ |
|---|---|---|
| Fit | `skarstrom.fit_isotherm` | `adsim::isofit::Fit` (`adsim/solver/isotherm_fit.h`, `core/src/solver/isotherm_fit.cpp`) |
| Default parameter set-up | (inside `fit_isotherm`) | `adsim::isofit::DefaultSpecs` |
| Evaluate a kind | `skarstrom.evaluate_isotherm` | `adsim::EvalIsotherm` (`adsim/equations/isotherm_kinds.h`), `adsim::isofit::Evaluate` |
| Kinds with a default set-up | `skarstrom.isotherm_kinds()` | `adsim::isofit::FittableKinds` |
| Parameter names of a kind | `skarstrom.isotherm_parameters(kind)` | `adsim::isofit::Model::Names` |

The executed notebook `examples/notebooks/isotherm_fit.ipynb` shows single-temperature and multi-temperature fits.

## Data

Each point is a pressure $p$ [Pa], a loading $q$ [mol/kg] and a temperature $T$ [K]. A point can also have a mole fraction $y$. The partial pressure of the component is then $p\thinspace y$. For pure-component data, use $y = 1$ (the default). All values are in SI base units. Convert the data first:

- 1 bar = 10⁵ Pa.
- 1 mmol/g = 1 mol/kg.
- 22.414 cm³(STP)/g = 1 mmol/g at 0 °C and 1 atm.

The fitter ignores a point that does not have a finite $p \ge 0$, a finite $q$ and $T > 0$.

```python
import numpy as np
import skarstrom

p = np.array([0.1, 0.25, 0.5, 1.0, 2.0, 4.0]) * 1e5          # Pa
q = np.array([1.06, 1.94, 2.76, 3.47, 4.01, 4.36])            # mol/kg
fit = skarstrom.fit_isotherm("single_site_langmuir_p", p, q, temperature=298.15)
fit["params"], fit["std_errors"], fit["r2"], fit["rmse"]
```

To fit the temperature dependence of a model, give data at several temperatures (one temperature for each point):

```python
fit = skarstrom.fit_isotherm("dual_site_langmuir_p", p_all, q_all, temperature=T_all)
```

The fitter counts two temperatures as different when they differ by more than 0.5 K.

## Models

`skarstrom.isotherm_kinds()` lists the 23 kinds that have a default fit set-up:

- Henry (`henry`).
- Single-site and dual-site Langmuir, partial-pressure and concentration forms (`single_site_langmuir_p`, `dual_site_langmuir_p`, `single_site_langmuir_c`, `dual_site_langmuir_c`).
- Extended single-site and dual-site Langmuir, partial-pressure forms (`extended_single_site_langmuir_p`, `extended_dual_site_langmuir_p`).
- Freundlich (`freundlich`), Sips (`sips`), dual-site Sips (`dual_site_sips`) and Toth (`toth`).
- The temperature-dependent Sips 2, extended Sips 2 and Toth 2 (`sips_2`, `extended_sips_2`, `toth_2`).
- The GAB water isotherms `gab` and `gab_young`.
- The CO₂-with-water kinds `toth_wadst`, `toth_humid` and `toth_catso`.
- The type V water isotherm `cubic_langmuir`.
- Freundlich in concentration, `freundlich_c`.
- Multi-site Langmuir, `multi_site_langmuir_p` (*New in 0.31.*). The fitter searches $a$ from 1 to 20.
- Toth–Aranovich–Donohue, `toth_ad` (*New in 0.31.*). The data must go near saturation. Without such data, the fitter cannot find `b3_0`, `Q3` and `n`. The fitter searches $f_0$ from 0.05 to 1 and $n$ from 0.5 to 100. `q_m`, `b2_0` and `f0` are strongly correlated: with a few per cent of noise in the data, very different sets fit equally well. Examine the standard errors, and hold `q_m` with `fixed` if its value is not plausible.

The other kinds (`inert`, `anti_langmuir`, `redlich_peterson`, `arrhenius_sips`, `extended_langmuir_freundlich`, `extended_single_site_langmuir_c`, `extended_dual_site_langmuir_c`, `extended_multi_site_langmuir_p`) have no default set-up. `skarstrom.fit_isotherm` refuses them with a `ValueError`. In C++, `isofit::Fit` can fit them if you give a full `ParamSpec` list with bounds. An extended kind fits its pure-component limit (one component).

For concentration data from a liquid, see [Isotherms of a liquid fluid](isotherms.md#isotherms-of-a-liquid-fluid). `skarstrom.isotherm_parameters(kind)` gives the parameter names of a kind, for every kind. These are the names in deck files and in parameter paths (`adsorbent[<id>].isotherm[<component>].<name>`). The [Isotherms](isotherms.md) page has the definitions.

`skarstrom.evaluate_isotherm(kind, params, pressure, temperature, mole_fraction=1.0)` evaluates any kind with given parameters, to plot or check a fit. A parameter that you do not give keeps the engine default. A fit to pure-component data is exactly what the [IAST mixing rule](isotherms.md#mixture-loadings-the-mixing-rule-and-iast) needs. `skarstrom.evaluate_iast(kinds, params, pressure, temperature, mole_fraction)` gives the mixture loadings that the pure isotherms predict.

**GAB (water and other vapours).** The GAB kinds use the relative pressure $x = p\thinspace y / p_{sat}(T)$. Thus they must know the vapour of the data.

- `component=` names the vapour in `evaluate_isotherm` and `fit_isotherm` (a CoolProp name such as `"Ethanol"`). The default is water. `components=[...]` names the vapour of each component in `evaluate_iast`.
- Give the data as (partial) pressures in Pa, as for all kinds.
- For `gab`, the default set-up fits $q_{m0}$, $C_0$ and $K_0$. It fits the energies $\Delta H_C$ and $\Delta H_K$ only with data at several temperatures. It holds $\Delta H_m$ at 0 unless you free it.
- For `gab_young`, one temperature sets only $C$ and $K$. Thus the set-up fits $q_m$, $C_E$ and $F$. It holds $D$ and $G$ at the Young et al. (2021) values, and it frees $G$ with several temperatures. It holds $E_{10}$ at the line for liquid water ($57220 - 44.38\,T$ J/mol).

**CO₂ with adsorbed water.** `toth_wadst` and `toth_humid` take the adsorbed water loading of each point, `water_loading=` [mol/kg], in `evaluate_isotherm` and `fit_isotherm`.

- Points at 0 fit the dry Toth block.
- Points above 0 fit the water terms: $A$ and the wet site (`toth_wadst`), or $\gamma$ and $\beta$ (`toth_humid`).
- The fitter holds a block that the data cannot identify at its default. With humid data only, give the values of the dry fit in `fixed=`.
- See [CO2 with adsorbed water](isotherms.md#co2-with-adsorbed-water-toth-wadst-and-humid-toth).

The dual-site Langmuir kinds hold their water factors (`lambda1`, `lambda2`, `lambda3`, `gamma2`) at 0 for dry data. With points above 0, they fit $\lambda_1$, $\lambda_2$ and $\lambda_3$, and they hold $\gamma_2$ at 0 unless you free it. See [Water on CALF-20](isotherms.md#water-on-calf-20-cubic-langmuir-and-dual-site-langmuir-water-factors).

**CO₂ with the gas humidity.** `toth_catso` takes the relative humidity of each point, `relative_humidity=` (a fraction), in `evaluate_isotherm` and `fit_isotherm`. Points at 0 fit the dry site. Points above 0 fit the wet site. The fitter holds the water parameters (`b_H2O`, `K`, `x_m`, `S`). See [CO2 with the gas humidity](isotherms.md#co2-with-the-gas-humidity-toth-catso).

```python
x = np.array([0.1, 0.2, 0.4, 0.6, 0.8])                 # relative humidity
fit = skarstrom.fit_isotherm("gab", x * 3169.9, q_water, temperature=298.15)            # water at 25 degC
q_ethanol = skarstrom.evaluate_isotherm("gab", fit["params"], x * 7870.0, 298.15, component="Ethanol")
```

## Starting values and bounds

The fitter calculates a starting value and search bounds for each parameter from the data. You can replace them:

```python
fit = skarstrom.fit_isotherm(
    "sips", p, q, temperature=303.15,
    fixed={"v": 1.0},                    # hold parameters at given values
    initial={"q_sat": 5.0},              # starting guesses
    bounds={"b": (1e-7, 1e-3)},          # search bounds
)
```

A name in `fixed`, `initial` or `bounds` that the kind does not have causes a `ValueError`. The default set-up follows these rules (`DefaultSpecs` in `isotherm_fit.cpp`):

- **Bounds.** The bounds go over several decades around what the data can resolve. These are search ranges, not material properties. The fitter searches positive scale parameters (capacities and affinities) on a log scale. It searches exponents and energies on a linear scale.
- **Arrhenius pairs.** Some terms have the form $b\thinspace e^{Q/RT}$: Henry $k$ / $Q$, Langmuir $b_k$ / $q_k$, Multi-Site Langmuir $K_0$ / $\Delta H$, Sips 2 $B_1$ / $B_2$, GAB $q_{m0}$ / $\Delta H_m$, $C_0$ / $\Delta H_C$ and $K_0$ / $\Delta H_K$, and the `toth_wadst` $b_0$ / $\Delta H$ of each site. For these terms, the fitter searches the pre-exponential as its value at the reference temperature, $b\thinspace e^{Q/(R T_{ref})}$. Its bounds apply to that value. `cubic_langmuir` pairs $b_{0,j}$ with $\Delta U_1$ and $d_0$ with $\Delta U_2$ in the same way, with the sign of the paper, $e^{-\Delta U/(R T_{ref})}$. $T_{ref}$ is the mean data temperature, rounded to 0.01 K (the result gives it as `t_ref`). The pairing separates the affinity from the heat, and the search is much better conditioned.
- **Single temperature.** With data at one temperature, the fitter cannot find the temperature-dependence parameters. Thus it holds them fixed. It holds the energies ($Q$, $q_k$, $B_2$, $\Delta H_0$, $\Delta H$, $\Delta H_C$, $\Delta H_K$) and the coefficients ($A_2$, $C_2$, $x$, $\chi$, $\alpha$) at 0. The affinity at the data temperature is then equal to the fitted pre-exponential. It holds $G$ of `gab_young` at its default. If you know the heat from a different source, give it in `fixed`.
- **Reference temperatures.** The fitter holds the reference temperatures at the mean data temperature: `T_ref` (Sips 2), `T_0` (Toth 2, `toth_ad`, `toth_humid`, `toth_wadst`) and `T_0_dry`, `T_0_wet` (`toth_catso`).

## The fit

The fitter minimises the sum of the squared loading residuals

$$
\mathrm{SSE} = \sum_{i=1}^{n} \left(q^{*}(p_i, T_i) - q_i\right)^2
$$

over the free parameters, in two stages:

1. A global search over the bounded box: dlib's MaxLIPO with a trust region. `max_global_evals` sets its budget. The default (0) is 100 + 80 for each free parameter.
2. A bounded Levenberg–Marquardt least-squares search (finite-difference Jacobian, at most 4000 evaluations), started from the best few different points of stage 1.

The same C++ isotherm functions as the simulator evaluate the model $q^{*}$.

The result dictionary has these keys:

- `kind`: the fitted kind.
- `params` and `std_errors`: each parameter with its ± 1σ standard error. This is the usual linearised estimate $\mathrm{Cov} = s^2 (J^\top J)^{-1}$, where $s^2 = \mathrm{SSE}/(n-p)$ and $J$ is the Jacobian of the model with respect to the free parameters at the optimum. Use it only as an indication. It assumes independent errors of equal variance, and a model that is almost linear near the optimum. The value is `nan` for a held parameter, and when the parameters are too strongly correlated to separate.
- `fixed`: the names of the held parameters.
- `r2` $= 1 - \mathrm{SSE}/\sum_i (q_i - \bar q)^2$, `rmse` $= \sqrt{\mathrm{SSE}/n}$ in mol/kg, `sse`, the number of points `n` and the degrees of freedom `dof` $= n - p$.
- `q_fit` (the model at each input point), `t_ref` and `evaluations` (the SSE evaluations used).
- `warning`: for example, a parameter that ends on a bound. If this occurs, make the bound wider and fit again.

If the fit fails, `fit_isotherm` raises a `ValueError` with the reason.

## Using the result in a deck

Write the fitted values into an adsorbent of a deck through its parameter paths. The isotherm of the component must already be of the fitted kind (`sim.edit.set_isotherm_kind(adsorbent, component, kind)` changes it).

```python
sim = skarstrom.Simulation("my_deck.json")                       # its CO2 isotherm is a Sips
fit = skarstrom.fit_isotherm("sips", p, q, temperature=303.15)
for name, value in fit["params"].items():
    sim[f"adsorbent[1].isotherm[CarbonDioxide].{name}"] = value
sim.save("my_deck_fitted.json")
```

The fitter fits only the isotherm. The **heat of adsorption** of the [energy balance](energy-balance.md) is a separate property of the adsorbent (`adsorbent[<id>].heat_of_adsorption[<component>]`). Set it from the fitted energy or from a calorimetric value, or use the heat-of-adsorption mode `isotherm` ([Energy Balance](energy-balance.md#heat-of-adsorption-from-the-isotherm)).

## Fitting on the fugacity basis

!!! note "New in 0.21"
    The `basis` and `equation_of_state` arguments of `skarstrom.fit_isotherm`, and `skarstrom.pure_fugacity_coefficient`.

At high pressure (CO₂, CH₄ or H₂ above approximately 10 bar), an isotherm is often fitted to the fugacity $f = \phi P$ of the pure gas, not to its pressure. `basis="fugacity"` fits on that basis:

- The partial pressure $y P$ of each point becomes $\phi\thinspace y P$.
- $\phi$ is the fugacity coefficient of the pure `component` at the temperature and partial pressure of the point. It comes from the cubic `equation_of_state`: `"peng_robinson"` (the default) or `"soave_redlich_kwong"`.
- For pure-component data ($y = 1$), $\phi$ is at the $T$ and $P$ of the point.
- `component` is necessary. It gives the critical constants and the acentric factor.
- `skarstrom.pure_fugacity_coefficient(component, temperature, pressure, equation_of_state)` gives the $\phi$ that the fitter uses.

```python
T_hp = np.repeat([283.15, 303.15, 323.15], 6)
p_hp = np.tile([1.0, 5.0, 10.0, 15.0, 20.0, 30.0], 3) * 1e5
phi = np.array([skarstrom.pure_fugacity_coefficient("CarbonDioxide", t, pp) for t, pp in zip(T_hp, p_hp)])
b = 2e-10 * np.exp(25000.0 / (8.314462618 * T_hp))
q_hp = 5.0 * b * phi * p_hp / (1 + b * phi * p_hp)                  # a Langmuir in the fugacity
fit = skarstrom.fit_isotherm("single_site_langmuir_p", p_hp, q_hp, temperature=T_hp,
                             component="CarbonDioxide", basis="fugacity")
print({k: f"{v:.4g}" for k, v in fit["params"].items()})          # m1 5, b1 2e-10, q1 2.5e4
```

The parameters are then those of an isotherm on the fugacity basis. In a deck, set the [isotherm pressure basis](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis) of the component to `fugacity` (`adsorbent[<id>].isotherm_pressure_basis[<component>]`), and select a cubic equation of state. The fitter uses the pure gas. In a simulation, $\phi_i$ is that of the gas mixture of the cell. In C++, set `FitOptions::basis = isofit::PressureBasis::Fugacity` (and `FitOptions::equation_of_state`), or convert the points with `isofit::FugacityBasisPoints`.

## Fitting degradation parameters

!!! note "New in 0.20"
    `skarstrom.calibration.fit_degradation`, `evaluate_degradation` and `DegradationSeries`; in C++, `adsim::degfit::Fit` (`adsim/solver/degradation_fit.h`).

A [sorbent degradation](degradation.md) mechanism decreases the activity $a$ (the remaining capacity fraction, 1 when fresh) as $\mathrm{d}a/\mathrm{d}t = -r(T, p, q)\,a^{n_a}$. Ageing experiments (TGA cycling, oven ageing) measure $a(t)$ of a sample at a constant temperature and gas composition, often at several temperatures and oxygen partial pressures. `fit_degradation` fits the parameters of the mechanism to such data without a bed run. Each point is the engine's `ActivityAtConstantState` for one mechanism: the closed form $a = a_0 \exp(-K t)$ for $n_a = 1$ (and the related form for other $n_a$), with $K = r(T, p, q)$.

Each **series** (`DegradationSeries`) has these fields:

| Field | Description | Default |
|---|---|---|
| `temperature` | Temperature of the series | (required) |
| `time` | Time of each point | (required) |
| `activity` | Measured activity of each point, a fraction (not a percentage) | (required) |
| `partial_pressure` | `{component: p}` for each component | none |
| `pressure` | Total pressure | $10^5$ Pa, or the sum of the partial pressures if that is larger |
| `loading` | `{component: q}` [mol/kg], for a rate that reads loadings | none |
| `weight` | One non-negative weight for each point | 1 |
| `initial_activity` | Activity at $t = 0$ | 1 |
| `name` | Label | `""` |

Bare numbers are in SI units. The function converts pint quantities.

The example makes synthetic data for an oxidative power law, $r = A \exp(-E/(RT))\,p_{\mathrm{O_2}}^{1}$ with $A$ in 1/(s bar), at four temperatures and two oxygen levels. Then it fits $A$, $E$ and the oxygen order:

```python
from skarstrom import calibration as cal
from skarstrom import ureg as u

hours = np.arange(0, 73, 6)
data = []
for t_c in (50, 70, 90, 110):
    for y_o2 in (0.12, 0.21):
        data.append(cal.DegradationSeries(name=f"{t_c} C, {y_o2:.0%} O2",
                                          temperature=u.Quantity(t_c, "degC"),
                                          partial_pressure={"Oxygen": y_o2 * 1e5},
                                          time=hours * u.hour, activity=None))
truth = cal.evaluate_degradation(data, "power_law", orders={"Oxygen": 1},
                                 values={"pre_exp_factor": 6414.86, "activation_energy": 61500})
rng = np.random.default_rng(1)
for series, a in zip(data, truth):
    series.activity = np.clip(a + rng.normal(0, 0.005, a.size), 0, 1)

fit = cal.fit_degradation(data, "power_law", orders={"Oxygen": 1},
                          free=["pre_exp_factor", "activation_energy", "order[Oxygen]"])
print(fit.table())
fit.parameters["rate.activation_energy"], fit.std_errors["rate.activation_energy"]
```

- **Parameters.** The names are the leaves of the mechanism: `pre_exp_factor`, `activation_energy`, `order[C]`, `activity_order`, and for `kind="lhhw"` the `denominator[k]...` leaves. The default `free` is `pre_exp_factor` and `activation_energy`. The function holds the parameters that are not in `free` at `orders=`, `activity_order=` and `values=`. Otherwise it holds them at the engine defaults: $A = 1$, $E = 0$, $n_a = 1$. `kind="expression"` takes the formula in `expression=`. Its only free parameter can be `activity_order`.
- **Conditioning.** $A$ and $E$ are almost fully correlated over a narrow temperature range. Thus the fit searches $\ln k_{\mathrm{ref}}$, with $k_{\mathrm{ref}} = A \exp(-E/(R T_{\mathrm{ref}}))$ at the mean series temperature `t_ref`. It reports the $A$ and $E$ of the deck, and `ln_k_ref` with its standard error. The `bounds=` of a pre-exponential factor apply to $k_{\mathrm{ref}}$, not to $A$. The default bounds are 0 to 300 kJ/mol for $E$, 0 to 3 for an order and 0 to 4 for $n_a$.
- **Identifiability.** A free activation energy needs series at two or more temperatures. A free order of component C needs series at two or more partial pressures of C. Otherwise the fit refuses.
- **Solver and result.** The fit uses the same two stages as the isotherm fitter (global MaxLIPO, then bounded Levenberg–Marquardt) on $\sum_k w_k (a_{\mathrm{model}} - a_k)^2$. The result has:
    - `ok`, `error`, `warning`, `converged` and `stop_reason`,
    - `parameters` (all leaves), `std_errors`, `covariance` and `correlation` (over `free`, in the units of the deck),
    - `rmse` and `r2` of the unweighted residuals,
    - for each series, the model `fit` and the `residual`.

    `fit.predict(data)` evaluates the fitted mechanism at other conditions.
- **Into a deck.** `fit.apply(sim, adsorbent)` adds the fitted mechanism to an adsorbent, with its kind, target, basis and all values. Its name is `"Fitted"`, or the value of `name=`. `mechanism=` changes an existing mechanism in place. The gases of the orders must be in the fluid of the deck. A component target must have an isotherm on the adsorbent.
- **Data checks.** The function refuses these data:
    - an activity below 0, or above 1 by more than `activity_tolerance=` (default 0.05, which allows a small scatter of the first points),
    - an empty series,
    - fields of different lengths,
    - a negative time.

```python
sim.add_component("Oxygen")           # the order's gas must be in the fluid
m = fit.apply(sim, "13X")
print(sim.edit.degradation_mechanisms("13X"))
print(sim.get("adsorbent[13X].degradation[Fitted].rate.activation_energy"))
```
