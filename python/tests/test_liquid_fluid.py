# Skarstrom - pressure and temperature swing adsorption simulator
# Copyright (c) 2024-2026 Sam Affleck and contributors
#
# Licensed under the terms in the LICENSE file at the repository root.
"""The fluid phase leaf (fluid.phase) and the liquid constants through the Python model and the registry."""

import pytest

import skarstrom as sk


def _liquid_sim():
    sim = sk.Simulation.new(title="liquid")
    sim.add_component("Water")
    sim.add_component("Methanol")
    return sim


def test_phase_defaults_to_gas_and_round_trips_as_liquid():
    sim = _liquid_sim()
    assert sim.fluid.phase == "gas"
    sim.fluid.phase = "liquid"
    sim.fluid.liquid_compressibility = 4.6e-10
    sim.fluid.liquid_expansivity = 2.6e-4
    sim.fluid.solute_molar_volume["Methanol"] = 4.25e-5
    assert sim.get("fluid.phase") == 1
    copy = sk.Simulation.from_json(sim.to_json())
    assert copy.fluid.phase == "liquid"
    assert copy.fluid.liquid_compressibility == pytest.approx(4.6e-10)
    assert copy.fluid.liquid_expansivity == pytest.approx(2.6e-4)
    assert copy.fluid.solute_molar_volume["Methanol"] == pytest.approx(4.25e-5)
    assert copy.fluid.liquid_molar_volume == 0.0  # auto


def test_phase_is_a_registry_choice():
    sim = _liquid_sim()
    (p,) = [p for p in sim.parameters(search="fluid.phase") if p.path == "fluid.phase"]
    assert list(p.choices) == ["gas", "liquid"]
    sim["fluid.phase"] = "liquid"
    assert sim.fluid.phase == "liquid"
    with pytest.raises(Exception):
        sim["fluid.phase"] = "plasma"


def test_freundlich_c_evaluates_and_fits():
    import numpy as np

    R = 8.31446261815324
    T = 298.15
    K, n = 1.2e-2, 0.55
    p = np.array([1e3, 5e3, 2e4, 1e5])
    q = sk.evaluate_isotherm("freundlich_c", {"K_f": K, "n": n}, pressure=p, temperature=T)
    np.testing.assert_allclose(q, K * (p / (R * T)) ** n, rtol=1e-12)
    fit = sk.fit_isotherm("freundlich_c", p, K * (p / (R * T)) ** n, temperature=T)
    assert fit["params"]["K_f"] == pytest.approx(K, rel=1e-5)
    assert fit["params"]["n"] == pytest.approx(n, rel=1e-5)
