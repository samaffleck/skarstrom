"""Core-shell pellets (layer.core_radius_ratio, core_density, core_heat_capacity) through the Python API."""

import numpy as np
import pytest

import skarstrom as sk

CORE = {"core_radius_ratio": 0.6, "core_density": 3900.0, "core_heat_capacity": 880.0}


def load(**values):
    sim = sk.examples.Perez2019_A.load()
    sim.update({"css.method": 0, "layer[1].cells": 10, **{f"layer[1].{k}": v for k, v in values.items()}})
    return sim


def test_fields_and_paths(tmp_path):
    sim = load()
    layer = sim.layers[0]
    assert layer.core_radius_ratio == 0.0
    assert "core_" not in sim.to_json()

    layer.core_radius_ratio = 0.6
    layer.core_density = 3.9 * sk.ureg.g / sk.ureg.cm**3
    layer.core_heat_capacity = 880
    assert sim["layer[1].core_density"] == pytest.approx(3900)
    parameter = next(p for p in sim.parameters() if p.path == "layer[1].core_radius_ratio")
    assert parameter.bounds == (0.0, 0.95)

    sim.save(str(tmp_path / "core.json"))
    again = sk.Simulation(str(tmp_path / "core.json"))
    assert again.layers[0].core_radius_ratio == 0.6
    assert again.to_json() == sim.to_json()


def test_to_script_keeps_the_core():
    sim = load(**CORE)
    scope = {}
    exec(sk.to_script(sim), scope)  # noqa: S102
    built = next(v for v in scope.values() if isinstance(v, sk.Simulation))
    for name, value in CORE.items():
        assert built[f"layer[1].{name}"] == value


def test_run_with_a_core():
    plain, core = load(), load(**CORE)
    for sim in (plain, core):
        result = sim.run(cycles=2)
        assert result.ok, result.message
    a, b = (s.kpis(cycle=-1) for s in (plain, core))
    assert len(a) == len(b) > 0
    # Less adsorbent in the same bed: another temperature and concentration profile.
    ta, tb = (s.profile("temperature", cycle=-1, step=0).values[-1] for s in (plain, core))
    assert np.max(np.abs(np.asarray(ta) - np.asarray(tb))) > 1.0


@pytest.mark.parametrize("change, message", [
    ({"core_density": 0.0}, "core_density"),
    ({"core_heat_capacity": 0.0}, "core_heat_capacity"),
    ({"core_radius_ratio": 1.0}, "less than 1"),
    ({"particle_shape": 1}, "spherical"),
])
def test_errors(change, message):
    sim = load(**{**CORE, **change})
    result = sim.run(cycles=1)
    assert not result.ok
    assert message in result.message
