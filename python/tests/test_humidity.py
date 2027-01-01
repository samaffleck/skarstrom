"""skarstrom.humidity: conversions of the water content of a gas."""
import math

import numpy as np
import pytest

import skarstrom as sk
from skarstrom import humidity as h
from skarstrom import ureg as u

ATM = 101325.0
AIR = 0.0289647


def test_curves():
    assert h.saturation_pressure(230.0) == pytest.approx(8.94735, abs=5e-6)  # IAPWS R14-08(2011)
    assert h.saturation_pressure(298.15) == pytest.approx(3169.9, rel=1e-3)
    assert h.saturation_pressure(233.15, "liquid") > h.saturation_pressure(233.15, "ice")
    assert h.saturation_temperature(h.saturation_pressure(250.0)) == pytest.approx(250.0)
    with pytest.raises(ValueError, match="unknown saturation curve 'steam'"):
        h.saturation_pressure(298.15, "steam")


def test_dew_and_frost_point():
    y = h.mole_fraction_from_frost_point(u.Quantity(-40, "degC"), 1 * u.atm)
    assert h.ppmv(y) == pytest.approx(126.7, abs=0.1)
    assert h.frost_point(y, ATM) == pytest.approx(233.15)
    assert h.dew_or_frost_point(y, ATM) == h.frost_point(y, ATM)
    assert h.dew_point(y, ATM) == pytest.approx(229.36, abs=0.05)
    # the same curve as skarstrom.dew_point, which takes a partial pressure
    assert h.dew_point(y, ATM) == pytest.approx(sk.dew_point("Water", y * ATM), abs=1e-6)
    assert h.mole_fraction_from_dew_point(h.dew_point(y, ATM), ATM) == pytest.approx(y)


def test_round_trips():
    y = h.mole_fraction_from_relative_humidity(0.6, u.Quantity(35, "degC"), 7 * u.bar)
    assert h.relative_humidity(y, 308.15, 7e5) == pytest.approx(0.6)
    assert h.mole_fraction_from_dew_or_frost_point(h.dew_or_frost_point(y, 7e5), 7e5) == pytest.approx(y)
    assert h.mole_fraction_from_ppmv(h.ppmv(y)) == pytest.approx(y)
    w = h.grams_per_kg_dry_gas(y, AIR)
    assert w == pytest.approx(h.grams_per_kg_dry_gas(y, 28.9647 * u.g / u.mol))
    assert h.mole_fraction_from_grams_per_kg_dry_gas(w, AIR) == pytest.approx(y)


def test_arrays_and_scalars():
    assert isinstance(h.dew_point(0.01, ATM), float)
    y = np.array([1e-5, 1e-3, 2e-2])
    T = h.dew_or_frost_point(y, ATM)
    assert T.shape == (3,) and np.all(np.diff(T) > 0)
    assert T[2] == h.dew_or_frost_point(0.02, ATM)
    assert h.ppmv([1e-6, 2e-6]) == pytest.approx([1.0, 2.0])


def test_impossible_inputs_are_nan():
    assert math.isnan(h.mole_fraction_from_relative_humidity(1.2, 298.15, ATM))
    assert math.isnan(h.mole_fraction_from_dew_point(380.0, ATM))  # boils below 380 K
    assert math.isnan(h.saturation_pressure(650.0))  # above critical
    assert math.isnan(h.frost_point(0.02, ATM))  # wetter than the triple point
    assert math.isnan(h.dew_or_frost_point(0.0, ATM))  # dry gas


def test_wrong_dimension():
    with pytest.raises(ValueError):
        h.dew_point(0.01, 300 * u.K)
