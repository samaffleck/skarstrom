"""Humidity conversions for water in a gas (``adsim/objects/humidity.h``).

::

    from skarstrom import humidity, ureg as u

    y = humidity.mole_fraction_from_relative_humidity(0.6, 35 * u.degC, 7 * u.bar)
    humidity.dew_or_frost_point(y, 1 * u.atm)          # [K]
    humidity.mole_fraction_from_frost_point(u.Quantity(-40, "degC"), 1 * u.atm)

An argument is a number in SI units (K, Pa), a NumPy array, or a scalar pint
quantity. Arrays broadcast. The result is a float, or an array if an argument is
an array. ``y`` is the mole fraction of water in the wet gas, and a relative
humidity is a fraction (not %). The gas is ideal, with no enhancement factor.

``curve`` selects the saturation curve: ``"liquid"`` (supercooled water below
the triple point, 273.16 K), ``"ice"`` (the IAPWS sublimation equation,
doi:10.1063/1.3657937) or ``"auto"`` (liquid at and above the triple point, ice
below it). An input that has no answer gives NaN, for example a relative
humidity above 1 or a dew point above the boiling point at the pressure. An
unknown ``curve`` raises ValueError.
"""

from __future__ import annotations

from typing import Any, Union

import numpy as np

from . import _core, units

__all__ = [
    "saturation_pressure",
    "saturation_temperature",
    "relative_humidity",
    "mole_fraction_from_relative_humidity",
    "dew_or_frost_point",
    "dew_point",
    "frost_point",
    "mole_fraction_from_dew_or_frost_point",
    "mole_fraction_from_dew_point",
    "mole_fraction_from_frost_point",
    "ppmv",
    "mole_fraction_from_ppmv",
    "grams_per_kg_dry_gas",
    "mole_fraction_from_grams_per_kg_dry_gas",
]

Value = Union[float, np.ndarray]


def _si(value: Any, unit: str, what: str) -> Any:
    return units._quantity_to(value, unit, what) if units.is_quantity(value) else value


def _T(value: Any) -> Any:
    return _si(value, "K", "temperature")


def _P(value: Any) -> Any:
    return _si(value, "Pa", "pressure")


def saturation_pressure(temperature: Any, curve: str = "auto") -> Value:
    """Saturation pressure [Pa] of water. The liquid curve is from 204.87 K to
    647.096 K, the ice curve from 50 K to 273.16 K; NaN outside them."""
    return _core.humidity_saturation_pressure(_T(temperature), curve)


def saturation_temperature(pressure: Any, curve: str = "auto") -> Value:
    """Temperature [K] at which the saturation pressure of water is ``pressure``
    (a partial pressure of water): the inverse of :func:`saturation_pressure`."""
    return _core.humidity_saturation_temperature(_P(pressure), curve)


def relative_humidity(y: Any, temperature: Any, pressure: Any, curve: str = "liquid") -> Value:
    """Relative humidity [-] of a gas at its temperature and pressure, relative to
    liquid water by default (also below 0 °C). Above 1 for a supersaturated gas."""
    return _core.humidity_relative_humidity(y, _T(temperature), _P(pressure), curve)


def mole_fraction_from_relative_humidity(
    relative_humidity: Any, temperature: Any, pressure: Any, curve: str = "liquid"
) -> Value:
    """Mole fraction of water from a relative humidity [-] at the temperature and
    pressure of the gas."""
    return _core.humidity_mole_fraction_from_relative_humidity(
        relative_humidity, _T(temperature), _P(pressure), curve)


def dew_or_frost_point(y: Any, pressure: Any, curve: str = "auto") -> Value:
    """Dew point [K] at ``pressure``, or the frost point if it is below the triple
    point (``curve="auto"``)."""
    return _core.humidity_dew_or_frost_point(y, _P(pressure), curve)


def dew_point(y: Any, pressure: Any) -> Value:
    """Dew point [K] at ``pressure`` over liquid water, supercooled below 0 °C."""
    return dew_or_frost_point(y, pressure, "liquid")


def frost_point(y: Any, pressure: Any) -> Value:
    """Frost point [K] at ``pressure``, over ice. NaN if the partial pressure of
    water is above the triple point pressure (611.657 Pa)."""
    return dew_or_frost_point(y, pressure, "ice")


def mole_fraction_from_dew_or_frost_point(temperature: Any, pressure: Any, curve: str = "auto") -> Value:
    """Mole fraction of water from a dew or frost point at ``pressure``."""
    return _core.humidity_mole_fraction_from_dew_or_frost_point(_T(temperature), _P(pressure), curve)


def mole_fraction_from_dew_point(temperature: Any, pressure: Any) -> Value:
    """Mole fraction of water from a dew point over liquid water at ``pressure``."""
    return mole_fraction_from_dew_or_frost_point(temperature, pressure, "liquid")


def mole_fraction_from_frost_point(temperature: Any, pressure: Any) -> Value:
    """Mole fraction of water from a frost point at ``pressure``."""
    return mole_fraction_from_dew_or_frost_point(temperature, pressure, "ice")


def ppmv(y: Any) -> Value:
    """Parts per million by volume of the wet gas, 1e6 y."""
    return _core.humidity_ppmv(y)


def mole_fraction_from_ppmv(ppmv: Any) -> Value:
    """Mole fraction of water from parts per million by volume of the wet gas."""
    return _core.humidity_mole_fraction_from_ppmv(ppmv)


def grams_per_kg_dry_gas(y: Any, dry_gas_molar_mass: Any) -> Value:
    """g of water per kg of dry gas. ``dry_gas_molar_mass`` [kg/mol] is the mean
    molar mass of the gas without its water (dry air: 0.0289647)."""
    return _core.humidity_grams_per_kg_dry_gas(y, _si(dry_gas_molar_mass, "kg/mol", "dry_gas_molar_mass"))


def mole_fraction_from_grams_per_kg_dry_gas(grams_per_kg: Any, dry_gas_molar_mass: Any) -> Value:
    """Mole fraction of water from g of water per kg of dry gas."""
    return _core.humidity_mole_fraction_from_grams_per_kg_dry_gas(
        grams_per_kg, _si(dry_gas_molar_mass, "kg/mol", "dry_gas_molar_mass"))
