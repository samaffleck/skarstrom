"""The Toth-Aranovich-Donohue kind (Santos et al. 2026) from Python."""

import numpy as np
import pytest
import skarstrom

WATER = {"q_m": 13.5, "T_0": 273.15, "b2_0": 3.262e-2, "Q2": 46170.0, "f0": 0.286,
         "alpha": 0.0073, "b3_0": 7.1e-5, "Q3": 41370.0, "n": 23.6}


def test_kind_and_pure_loading():
    assert "toth_ad" in skarstrom.isotherm_kinds()
    assert skarstrom.isotherm_parameters("toth_ad") == list(WATER)
    q = skarstrom.evaluate_isotherm("toth_ad", WATER, [4.0, 100.0, 1000.0, 2000.0], 301.65)
    np.testing.assert_allclose(q, [0.0977, 0.8404, 3.2598, 5.7042], rtol=1.1e-4, atol=5.1e-5)


def test_fit_with_the_reference_temperature_of_the_paper():
    T = np.repeat([293.15, 301.65, 313.15], 10)
    p = np.concatenate([np.geomspace(1e-3, 0.9, 10) * ps for ps in (2339.0, 3885.0, 7385.0)])
    q = skarstrom.evaluate_isotherm("toth_ad", WATER, p, T)
    fit = skarstrom.fit_isotherm("toth_ad", p, q, T, fixed={"T_0": 273.15})
    assert fit["params"]["T_0"] == 273.15
    for name in ("q_m", "b2_0", "Q2", "f0", "b3_0", "Q3", "n"):
        assert fit["params"][name] == pytest.approx(WATER[name], rel=0.02), name


def test_iast_with_hydrogen():
    h2 = {"m1": 0.057, "b1": 5.9e-10, "q1": 17260.0}
    q = skarstrom.evaluate_iast(["toth_ad", "single_site_langmuir_p"], [WATER, h2], pressure=7.8e5,
                                temperature=301.65, mole_fraction=[4e-3, 0.996])
    pure = skarstrom.evaluate_isotherm("toth_ad", WATER, 7.8e5 * 4e-3, 301.65)
    assert np.ravel(q)[0] == pytest.approx(np.ravel(pure)[0], rel=0.05)
