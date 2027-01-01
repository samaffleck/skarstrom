# Humidity

!!! note "New in 0.31"
    `skarstrom.humidity` and `adsim/objects/humidity.h`.

This page describes the functions that convert the water content of a gas between a mole fraction and the units of gas drying. A deck stores mole fractions only. Use these functions to calculate a mole fraction for a deck, or to convert a result.

The functions are for water only. The solver does not call them. The [drying KPIs](performance-metrics.md#drying-kpis) and the stream variables `water_ppmv`, `dew_point` and `dew_point_atm` use them on the results of a run. The [condensation models](mass-balance.md#condensation-on-the-wall) use the liquid curve at all temperatures, also below 0 °C. When the gas goes below 0 °C in the logged cycles of a run with such a model for water, the run log gives a note.

```python
import skarstrom
from skarstrom import humidity, ureg as u

# Compressed air at 7 bar and 35 °C, 60 % relative humidity
y = humidity.mole_fraction_from_relative_humidity(0.6, u.Quantity(35, "degC"), 7 * u.bar)
humidity.ppmv(y)                                  # about 4825
humidity.dew_or_frost_point(y, 7 * u.bar)         # pressure dew point [K]
humidity.dew_or_frost_point(y, 1 * u.atm)         # the same gas at 1 atm: a frost point [K]

# A product specification: a frost point of -40 °C at 1 atm
humidity.mole_fraction_from_frost_point(u.Quantity(-40, "degC"), 1 * u.atm)   # about 1.27e-4
```

## Functions

| Quantity | From the mole fraction $y$ | To the mole fraction |
|---|---|---|
| Relative humidity [-] at the $T$ and $P$ of the gas | `relative_humidity(y, temperature, pressure, curve="liquid")` | `mole_fraction_from_relative_humidity(relative_humidity, temperature, pressure, curve="liquid")` |
| Dew point [K] at $P$, over liquid water | `dew_point(y, pressure)` | `mole_fraction_from_dew_point(temperature, pressure)` |
| Frost point [K] at $P$, over ice | `frost_point(y, pressure)` | `mole_fraction_from_frost_point(temperature, pressure)` |
| Dew or frost point [K] at $P$, with the curve as an argument | `dew_or_frost_point(y, pressure, curve="auto")` | `mole_fraction_from_dew_or_frost_point(temperature, pressure, curve="auto")` |
| ppmv of the wet gas | `ppmv(y)` | `mole_fraction_from_ppmv(ppmv)` |
| g of water per kg of dry gas | `grams_per_kg_dry_gas(y, dry_gas_molar_mass)` | `mole_fraction_from_grams_per_kg_dry_gas(grams_per_kg, dry_gas_molar_mass)` |

`saturation_pressure(temperature, curve="auto")` and `saturation_temperature(pressure, curve="auto")` give the curves.

- **Arguments:** a number in SI units (K, Pa, kg/mol), a NumPy array, or a scalar pint quantity. Arrays broadcast.
- **Mole fraction:** mol of water per mol of wet gas.
- **Relative humidity:** a fraction, not a percentage.
- **Pressure:** the total pressure at which the dew or frost point is given. A dew point has no meaning without it. Use the line pressure for a pressure dew point, or 1 atm for an atmospheric dew point.
- **Dry gas molar mass:** the mean molar mass [kg/mol] of the gas without its water. For dry air it is 0.0289647 kg/mol.
- **C++:** the same functions in the namespace `adsim::humidity`, with names such as `MoleFractionFromDewPoint`. The curve is `SaturationCurve::AUTOMATIC`, `LIQUID` or `ICE`.

`skarstrom.dew_point(component, partial_pressure)` is a different function. It is for each component that has a saturation curve, and it takes a partial pressure. For water it uses the liquid curve, as `humidity.dew_point` does.

## Saturation curves

| `curve` | Curve | Range [K] |
|---|---|---|
| `"liquid"` | The vapour-pressure equation that the engine uses for water (`adsim::SaturationPressure`). Below the triple point it is an extrapolation to supercooled water. | 204.87 to 647.096 |
| `"ice"` | The IAPWS sublimation equation | 50 to 273.16 |
| `"auto"` | `"liquid"` at and above the triple point (273.16 K), `"ice"` below it | 50 to 647.096 |

The sublimation equation is (Wagner, Riethmann, Feistel and Harvey, *J. Phys. Chem. Ref. Data* 40 (2011) 043103, [doi:10.1063/1.3657937](https://doi.org/10.1063/1.3657937); IAPWS R14-08(2011)):

$$
\ln\frac{p_{ice}}{p_t} = \frac{1}{\theta}\sum_{i=1}^{3} a_i\,\theta^{b_i}, \qquad \theta = \frac{T}{T_t}
$$

with $T_t$ = 273.16 K and $p_t$ = 611.657 Pa.

| $i$ | $a_i$ | $b_i$ |
|---|---|---|
| 1 | −21.2144006 | 0.00333333333 |
| 2 | 27.3203819 | 1.20666667 |
| 3 | −6.10598130 | 1.70333333 |

- **At the triple point** the two curves differ by 0.007 %. The `"auto"` dew or frost point is continuous there.
- **Below 0 °C, state the curve.** The saturation pressure over ice is lower than over supercooled water. Thus the frost point of a gas is above its dew point. At 1 atm, a frost point of −40 °C is a dew point of −43.8 °C, and a dew point of −40 °C is a frost point of −36.4 °C.
- **Accuracy of supercooled water.** The liquid curve is above the correlation of Murphy and Koop (*Q. J. R. Meteorol. Soc.* 131 (2005) 1539, [doi:10.1256/qj.04.94](https://doi.org/10.1256/qj.04.94)) by 0.05 % at −10 °C, 1 % at −40 °C and 6 % at −60 °C. For a very dry gas, use the frost point.
- **Relative humidity below 0 °C** is relative to liquid water by default. This is the meteorological convention. Give `curve="ice"` for the relative humidity over ice.

## Equations

The gas is an ideal gas, and the saturation pressure is the pressure of pure water. There is no enhancement factor for water in a compressed gas.

- Relative humidity: $\phi = y P / p_{sat}(T)$.
- Dew or frost point: $p_{sat}(T_{dp}) = y P$.
- g/kg of dry gas: $w = 1000\, \dfrac{y\,M_w}{(1-y)\,M_{dry}}$, with $M_w$ = 0.018015268 kg/mol.

## Inputs without an answer

The functions return NaN. They do not raise an error and they do not limit the value. These inputs give NaN:

- a mole fraction outside 0 to 1, or a pressure that is not positive and finite;
- a relative humidity outside 0 to 1 as an input. `relative_humidity(...)` gives a value above 1 for a supersaturated gas;
- a relative humidity, dew point or frost point that needs more water than the total pressure allows (for a dew point: above the boiling point at that pressure);
- a temperature outside the range of the curve, for example above the critical temperature;
- a frost point of a gas with a partial pressure of water above 611.657 Pa;
- a dew point over liquid water of a gas with a partial pressure of water below 0.672 Pa (6.6 ppmv at 1 atm). Use the frost point;
- a dew or frost point of a dry gas ($y = 0$);
- g/kg of dry gas for pure water ($y = 1$).

An unknown `curve` causes a ValueError in Python.
