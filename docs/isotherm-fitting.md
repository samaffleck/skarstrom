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

Skarstrom fits [isotherm models](isotherms.md) to measured equilibrium points with the engine's own isotherm code, so the fitted parameters mean exactly what they will mean in a simulation. It needs no column, cycle or deck: it is the quick way from a table of uptake data to model parameters. From Python the fitter is `skarstrom.fit_isotherm`; in C++ it is `adsim::isofit::Fit` (`adsim/solver/isotherm_fit.h`). The executed notebook `examples/notebooks/isotherm_fit.ipynb` walks through single- and multi-temperature fits.

## Data

Each point is a pressure $p$ [Pa], a loading $q$ [mol/kg] and a temperature $T$ [K], optionally with a mole fraction $y$ (the component's partial pressure is then $p\thinspace y$; pure-component data use $y = 1$). Everything is in SI base units: convert first (1 bar = 10⁵ Pa, 1 mmol/g = 1 mol/kg; 22.414 cm³(STP)/g = 1 mmol/g at 0 °C and 1 atm).

```python
import numpy as np
import skarstrom

p = np.array([0.1, 0.25, 0.5, 1.0, 2.0, 4.0]) * 1e5          # Pa
q = np.array([1.06, 1.94, 2.76, 3.47, 4.01, 4.36])            # mol/kg
fit = skarstrom.fit_isotherm("single_site_langmuir_p", p, q, temperature=298.15)
fit["params"], fit["std_errors"], fit["r2"], fit["rmse"]
```

To fit the temperature dependence of a model, pass data at several temperatures (one temperature per point):

```python
fit = skarstrom.fit_isotherm("dual_site_langmuir_p", p_all, q_all, temperature=T_all)
```

## Models

`skarstrom.isotherm_kinds()` lists the kinds the fitter offers: Henry; single- and dual-site Langmuir (pressure and concentration forms); extended single- and dual-site Langmuir; Freundlich; Sips; dual-site Sips; Toth; the temperature-dependent Sips 2, extended Sips 2 and Toth 2; the GAB water isotherms `gab` and `gab_young`; the CO₂-with-water kinds `toth_wadst` and `toth_humid`; the type V water isotherm `cubic_langmuir` (*New in 0.12.*); and Freundlich in concentration, `freundlich_c` (*New in 0.19.*). For concentration data from a liquid, see [Isotherms of a liquid fluid](isotherms.md#isotherms-of-a-liquid-fluid). `skarstrom.isotherm_parameters(kind)` gives a kind's parameter names, which are the names used in deck files and in parameter paths (`adsorbent[<id>].isotherm[<component>].<name>`). The [Isotherms](isotherms.md) page has the definitions.

`skarstrom.evaluate_isotherm(kind, params, pressure, temperature, mole_fraction=1.0)` evaluates any kind with given parameters (unspecified parameters keep the engine default), for plotting or checking a fit. Pure-component fits are exactly what the [IAST mixing rule](isotherms.md#mixture-loadings-the-mixing-rule-and-iast) needs; `skarstrom.evaluate_iast(kinds, params, pressure, temperature, mole_fraction)` gives the mixture loadings they predict.

**GAB (water and other vapours).** The GAB kinds are written in the relative pressure $x = p\thinspace y / p_{sat}(T)$, so they need to know which vapour the data are for: `component=` names it (a CoolProp name such as `"Ethanol"`; default water) in `evaluate_isotherm` and `fit_isotherm`, and `components=[...]` does the same per component in `evaluate_iast`. Pass the data as (partial) pressures in Pa, as for every kind. The default set-up for `gab` fits $q_{m0}$, $C_0$ and $K_0$, and their energies $\Delta H_C$, $\Delta H_K$ only with data at several temperatures ($\Delta H_m$ stays at 0 unless you free it). For `gab_young`, one temperature fixes only $C$ and $K$, so the set-up fits $q_m$, $C_E$ and $F$, holds $D$ and $G$ at the Young et al. (2021) values ($G$ is freed with several temperatures), and holds $E_{10}$ at the line for liquid water.

**CO₂ with adsorbed water.** `toth_wadst` and `toth_humid` take the adsorbed water loading of each point, `water_loading=` [mol/kg], in `evaluate_isotherm` and `fit_isotherm`. Points at 0 fit the dry Toth block. Points above 0 fit the water terms: $A$ and the wet site, or $\gamma$ and $\beta$. A block the data cannot identify is held at its default. With humid data only, pass the dry fit's values in `fixed=`. See [CO2 with adsorbed water](isotherms.md#co2-with-adsorbed-water-toth-wadst-and-humid-toth). The dual-site Langmuir kinds hold their water factors (`lambda1`, `lambda2`, `lambda3`, `gamma2`) at 0 for dry data; with points above 0 they fit $\lambda_1$, $\lambda_2$ and $\lambda_3$ (*New in 0.12.*). See [Water on CALF-20](isotherms.md#water-on-calf-20-cubic-langmuir-and-dual-site-langmuir-water-factors).

**CO₂ with the gas humidity.** `toth_catso` takes the relative humidity of each point, `relative_humidity=` (a fraction), in `evaluate_isotherm` and `fit_isotherm` (*New in 0.19.*). Points at 0 fit the dry site, points above 0 the wet site; the water parameters (`b_H2O`, `K`, `x_m`, `S`) are held. See [CO2 with the gas humidity](isotherms.md#co2-with-the-gas-humidity-toth-catso).

```python
x = np.array([0.1, 0.2, 0.4, 0.6, 0.8])                 # relative humidity
fit = skarstrom.fit_isotherm("gab", x * 3169.9, q_water, temperature=298.15)            # water at 25 degC
q_ethanol = skarstrom.evaluate_isotherm("gab", fit["params"], x * 7870.0, 298.15, component="Ethanol")
```

## Starting values and bounds

The fitter derives a starting value and search bounds for every parameter from the data. You can override them:

```python
fit = skarstrom.fit_isotherm(
    "sips", p, q, temperature=303.15,
    fixed={"v": 1.0},                    # hold parameters at given values
    initial={"q_sat": 5.0},              # starting guesses
    bounds={"b": (1e-7, 1e-3)},          # search bounds
)
```

- **Bounds** span several decades around what the data can resolve. Positive scale parameters, such as capacities and affinities, are searched on a log scale; exponents and energies on a linear scale.
- **Arrhenius pairs.** For terms of the form $b\thinspace e^{Q/RT}$ (Henry $k$ / $Q$, Langmuir $b_k$ / $q_k$, Sips 2 $B_1$ / $B_2$), the pre-exponential is searched as its value at the reference temperature, $b\thinspace e^{Q/(R T_{ref})}$, and its bounds apply to that value. $T_{ref}$ is the mean data temperature (returned as `t_ref`). This separates the affinity from the heat and makes the search much better conditioned.
- **Single temperature.** With data at one temperature the temperature-dependence parameters ($Q$, $q_k$, $B_2$, $A_2$, $C_2$, $x$, $\Delta H_0$, $\alpha$) cannot be determined, so they are fixed at 0, which makes the affinity at the data temperature equal to the fitted pre-exponential. If you know the heat from elsewhere, pass it in `fixed`.
- The reference temperatures `T_ref` (Sips 2) and `T_0` (Toth 2) are fixed at the mean data temperature.

## The fit

The fitter minimises the sum of squared loading residuals

$$
\mathrm{SSE} = \sum_{i=1}^{n} \left(q^{*}(p_i, T_i) - q_i\right)^2
$$

over the free parameters. It first runs a global search over the bounded box (dlib's MaxLIPO with a trust region; `max_global_evals` sets its budget, by default 100 + 80 per free parameter), then refines the best few candidates with a bounded Levenberg–Marquardt least-squares search. The model $q^{*}$ is evaluated by the same C++ isotherm functions the simulator uses.

The result dictionary holds:

- `params` and `std_errors` — each parameter with its ± 1σ standard error. This is the usual linearised estimate $\mathrm{Cov} = s^2 (J^\top J)^{-1}$, where $s^2 = \mathrm{SSE}/(n-p)$ and $J$ is the Jacobian of the model with respect to the free parameters at the optimum. Treat it as indicative: it assumes independent errors of equal variance and a model that is close to linear near the optimum. It is `nan` when the parameters are too strongly correlated to separate.
- `r2` $= 1 - \mathrm{SSE}/\sum_i (q_i - \bar q)^2$, `rmse` $= \sqrt{\mathrm{SSE}/n}$ in mol/kg, `sse`, the number of points `n` and the degrees of freedom `dof` $= n - p$.
- `q_fit`, the model at each input point, and `t_ref`.
- `warning`, for example a parameter ending on a bound. If that happens, widen the bound and fit again.

## Using the result in a deck

Write the fitted values into an adsorbent of a deck through its parameter paths (the component's isotherm must already be of the fitted kind):

```python
sim = skarstrom.Simulation("my_deck.json")                       # its CO2 isotherm is a Sips
fit = skarstrom.fit_isotherm("sips", p, q, temperature=303.15)
for name, value in fit["params"].items():
    sim[f"adsorbent[1].isotherm[CarbonDioxide].{name}"] = value
sim.save("my_deck_fitted.json")
```

Only the isotherm is fitted. The **heat of adsorption** used by the [energy balance](energy-balance.md) is a separate adsorbent property (`adsorbent[<id>].heat_of_adsorption[<component>]`); set it from the fitted energy or from a calorimetric value.

## Fitting on the fugacity basis

!!! note "New in 0.21"
    The `basis` and `equation_of_state` arguments of `skarstrom.fit_isotherm`, and `skarstrom.pure_fugacity_coefficient`.

At high pressure (CO₂, CH₄ or H₂ above about 10 bar) an isotherm is often fitted to the fugacity $f = \phi P$ of the pure gas, not to its pressure. `basis="fugacity"` fits on that basis: each point's partial pressure $y P$ becomes $\phi\thinspace y P$, with $\phi$ the fugacity coefficient of the pure `component` at the point's temperature and partial pressure, from the cubic `equation_of_state` (`"peng_robinson"`, the default, or `"soave_redlich_kwong"`). For pure-component data ($y = 1$) that is $\phi$ at the point's $T$ and $P$. `component` is required: it gives the critical constants and the acentric factor.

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

The parameters are then those of an isotherm on the fugacity basis: in a deck, set the component's [isotherm pressure basis](isotherms.md#partial-pressure-or-fugacity-the-isotherm-pressure-basis) to `fugacity` (`adsorbent[<id>].isotherm_pressure_basis[<component>]`) and select a cubic equation of state. The fitter uses the pure gas; in a simulation $\phi_i$ is that of the gas mixture of the cell. In C++, set `FitOptions::basis = isofit::PressureBasis::Fugacity` (and `FitOptions::equation_of_state`), or convert the points with `isofit::FugacityBasisPoints`.

## Fitting degradation parameters

!!! note "New in 0.20"
    `skarstrom.calibration.fit_degradation`, `evaluate_degradation` and `DegradationSeries`; in C++, `adsim::degfit::Fit` (`adsim/solver/degradation_fit.h`).

A [sorbent degradation](degradation.md) mechanism lowers the activity $a$ (the remaining capacity fraction, 1 when fresh) as $\mathrm{d}a/\mathrm{d}t = -r(T, p, q)\,a^{n_a}$. Ageing experiments (TGA cycling, oven ageing) measure $a(t)$ of a sample held at a constant temperature and gas composition, often for several temperatures and oxygen partial pressures. `fit_degradation` fits the mechanism's parameters to such data without a bed run: each point is the engine's `ActivityAtConstantState` for one mechanism, the closed form $a = a_0 \exp(-K t)$ for $n_a = 1$ (and its analogue for other $n_a$), with $K = r(T, p, q)$.

Each **series** gives a `temperature`, the `partial_pressure` of each component (and the total `pressure`, default 1 bar), the `time` of each point and the measured `activity` (a fraction, not a percentage). Bare numbers are SI; pint quantities are converted. A rate that reads loadings takes `loading={"C": q}` [mol/kg]. `weight=` gives a weight per point, and `initial_activity=` the activity at $t = 0$.

The example makes synthetic data for an oxidative power law, $r = A \exp(-E/(RT))\,p_{\mathrm{O_2}}^{1}$ with $A$ in 1/(s bar), at four temperatures and two oxygen levels, and fits $A$, $E$ and the oxygen order:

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

- **Parameters.** The names are the mechanism's leaves: `pre_exp_factor`, `activation_energy`, `order[C]`, `activity_order`, and for `kind="lhhw"` the `denominator[k]...` leaves. The parameters not in `free` are held at `orders=`, `activity_order=` and `values=` (else at the engine defaults: $A = 1$, $E = 0$, $n_a = 1$). `kind="expression"` takes the formula in `expression=`; its free parameter can only be `activity_order`.
- **Conditioning.** $A$ and $E$ are almost fully correlated over a narrow temperature range. The fit therefore searches $\ln k_{\mathrm{ref}}$, with $k_{\mathrm{ref}} = A \exp(-E/(R T_{\mathrm{ref}}))$ at the mean series temperature `t_ref`, and reports the deck's $A$ and $E$ plus `ln_k_ref` with its standard error. The `bounds=` of a pre-exponential factor bound $k_{\mathrm{ref}}$, not $A$. The defaults are 0 to 300 kJ/mol for $E$, 0 to 3 for an order and 0 to 4 for $n_a$.
- **Identifiability.** A free activation energy needs series at two or more temperatures, and a free order of component C series at two or more partial pressures of C; the fit refuses otherwise.
- **Solver and result.** The same two stages as the isotherm fitter (global MaxLIPO, then bounded Levenberg–Marquardt) on $\sum_k w_k (a_{\mathrm{model}} - a_k)^2$. The result has `ok`, `error`, `warning`, `converged` and `stop_reason`; `parameters` (every leaf), `std_errors`, `covariance` and `correlation` (over `free`, in the deck's units); `rmse` and `r2` of the unweighted residuals; and per series the model `fit` and `residual`. `fit.predict(data)` evaluates the fitted mechanism at other conditions.
- **Into a deck.** `fit.apply(sim, adsorbent)` adds the fitted mechanism to an adsorbent (named `"Fitted"`, or `name=`), with its kind, target, basis and every value; `mechanism=` changes an existing mechanism in place instead. The gases of the orders must be in the deck's fluid, and a component target must have an isotherm on the adsorbent.
- **Data checks.** An activity outside $[0, 1]$ is refused (above 1 by more than `activity_tolerance=`, default 0.05, which allows a little scatter of the first points), as are an empty series, mismatched lengths and a negative time.

```python
sim.add_component("Oxygen")           # the order's gas must be in the fluid
m = fit.apply(sim, "13X")
print(sim.edit.degradation_mechanisms("13X"))
print(sim.get("adsorbent[13X].degradation[Fitted].rate.activation_energy"))
```
