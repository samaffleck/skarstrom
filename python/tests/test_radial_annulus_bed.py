"""The radial annulus bed shape: its fields, the round trips, the radius of the results and a run."""

import json
import math

import numpy as np
import pytest

import skarstrom as sk

from test_build import assert_same_deck


def _annulus(**values):
    sim = sk.examples.Perez2019_A.load()
    for layer in sim.layers:
        layer.cells = 10
    sim.bed.set_shape("radial_annulus", **{"inner_radius": "25 cm", "height": 0.01, **values})
    sim.wall.set_boundary("zero_flux")
    return sim


@pytest.mark.parametrize("direction", ["inward", "outward"])
def test_the_shape_round_trips(direction):
    assert sk.build_kinds()["bed_shape"][-1] == "radial_annulus"
    sim = _annulus(flow_direction=direction)
    assert sim.bed.inner_radius == pytest.approx(0.25) and sim.bed.height == 0.01
    assert sim.bed.flow_direction == direction
    assert "diameter" not in sim.bed.fields
    doc = json.loads(sim.to_json())
    assert doc["bed"]["shape"]["kind"] == "radial_annulus"
    assert doc["bed"]["shape"]["flow_direction"] == direction
    assert_same_deck(sim, sk.Simulation.from_json(sim.to_json()))
    script = sk.to_script(sim)
    assert "set_shape('radial_annulus', inner_radius=" in script
    ns = {}
    exec(compile(script, "<annulus>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])


@pytest.mark.parametrize("direction", ["inward", "outward"])
def test_a_run_gives_the_radius(direction):
    sim = _annulus(flow_direction=direction)
    result = sim.run(cycles=2)
    assert result.ok, result.message
    length = sum(layer.length for layer in sim.layers)
    derived = {e["key"]: e["value"] for e in sim.deck_view()["bed"]["derived"]}
    assert derived["outer_radius"] == pytest.approx(0.25 + length)
    assert derived["bed_volume"] == pytest.approx(math.pi * ((0.25 + length) ** 2 - 0.25**2) * 0.01)
    profile = sim.profile("pressure")
    z = profile.z
    expected = 0.25 + length - z if direction == "inward" else 0.25 + z
    np.testing.assert_allclose(profile.radius, expected, rtol=1e-12)
    np.testing.assert_allclose(sim.radii, expected, rtol=1e-12)
    faces = sim.profile("velocity")
    np.testing.assert_allclose(faces.radius, sim.face_radii)
    assert faces.radius[0] == pytest.approx(0.25 + length if direction == "inward" else 0.25)


def test_an_axial_bed_has_no_radius():
    sim = sk.examples.Perez2019_A.load()
    for layer in sim.layers:
        layer.cells = 10
    assert sim.run(cycles=1).ok
    assert sim.radii is None and sim.face_radii is None
    assert sim.profile("pressure").radius is None


def test_the_tube_correlations_are_refused():
    sim = _annulus()
    sim.layers[0].set_internal_heat_transfer("leva")
    result = sim.run(cycles=1)
    assert not result.ok and "outermost layer of the radial annulus bed" in result.message
