"""toth_catso: the CATSO CO2-with-water isotherm (Grossmann et al. 2025) from Python."""

import numpy as np
import skarstrom


def test_kind_parameters_and_relative_humidity():
    assert "toth_catso" in skarstrom.isotherm_kinds()
    names = skarstrom.isotherm_parameters("toth_catso")
    assert names[:2] == ["T_0_dry", "q_s0_dry"] and names[-4:] == ["b_H2O", "K", "x_m", "S"]
    # Hand values of Eqs. 14-18 with the paper's defaults (40.5 Pa CO2, 25 C).
    q = skarstrom.evaluate_isotherm("toth_catso", {}, [40.5] * 3, 298.15, relative_humidity=[0.0, 0.1, 0.5])
    np.testing.assert_allclose(q, [0.485530165716744, 0.471321528822458, 0.72898942067752], rtol=1e-10)
    # Without the argument the gas is dry.
    np.testing.assert_allclose(skarstrom.evaluate_isotherm("toth_catso", {}, 40.5, 298.15), q[:1], rtol=1e-15)


def test_fit_recovers_the_wet_site():
    p = np.array([5.0, 20.0, 40.0, 100.0, 400.0, 1000.0] * 3)
    rh = np.repeat([0.2, 0.5, 0.8], 6)
    truth = {"q_s0_wet": 0.7, "b0_wet": 0.03}
    data = skarstrom.evaluate_isotherm("toth_catso", truth, p, 298.15, relative_humidity=rh)
    held = {n: v for n, v in zip(skarstrom.isotherm_parameters("toth_catso"),
                                 [308.0, 1.17, 0.49, 2.96, 77800.0, 0.25, 0.19, 298.15, 0.6, 0.2, 0.04, 0.0, 1.0, 6.2])
            if n not in truth}
    fit = skarstrom.fit_isotherm("toth_catso", p, data, 298.15, relative_humidity=rh, fixed=held)
    for name, v in truth.items():
        assert abs(fit["params"][name] / v - 1.0) < 1e-4, (name, fit["params"][name])
