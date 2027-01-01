"""The multi-site Langmuir kinds (Nitta et al. 1984) from Python."""

import numpy as np
import skarstrom

CO2 = {"q_max": 4.71, "K0": 5.15e-9, "dH": 23387.0, "a": 1.84}


def test_kind_and_pure_loading():
    assert "multi_site_langmuir_p" in skarstrom.isotherm_kinds()
    assert "extended_multi_site_langmuir_p" not in skarstrom.isotherm_kinds()  # no fit set-up
    for kind in ("multi_site_langmuir_p", "extended_multi_site_langmuir_p"):
        assert skarstrom.isotherm_parameters(kind) == ["q_max", "K0", "dH", "a"]
        q = skarstrom.evaluate_isotherm(kind, CO2, [0.15e5, 1e5], 298.0)
        np.testing.assert_allclose(q, [1.8391, 3.3026], atol=6e-5)


def test_fit_recovers_the_parameters():
    p = np.tile(np.geomspace(1e3, 1e6, 10), 3)
    T = np.repeat([283.0, 298.0, 323.0], 10)
    q = skarstrom.evaluate_isotherm("multi_site_langmuir_p", CO2, p, T)
    fit = skarstrom.fit_isotherm("multi_site_langmuir_p", p, q, T)
    for name, v in CO2.items():
        assert abs(fit["params"][name] / v - 1.0) < 1e-3, (name, fit["params"][name])


def test_builder_sets_the_competitive_kind():
    sim = skarstrom.Simulation.new(title="msl")
    sim.add_component("CarbonDioxide")
    sim.add_component("Methane")
    ads = sim.add_adsorbent("CMS")
    ads.set_isotherm("extended_multi_site_langmuir_p",
                     {"CO2": CO2, "CH4": {"q_max": 4.03, "K0": 1.31e-9, "dH": 20065.0, "a": 2.77}})
    assert sim["adsorbent[CMS].isotherm[Methane].a"] == 2.77
