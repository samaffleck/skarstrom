"""The tapered bed shape: its fields, the round trips, the deck view and a run."""

import json
import math

import pytest

import skarstrom as sk

from test_build import assert_same_deck


def _tapered(bottom="4 cm", top=0.025):
    sim = sk.examples.Perez2019_A.load()
    for layer in sim.layers:
        layer.cells = 10
    sim.bed.set_shape("tapered", bottom_diameter=bottom, top_diameter=top)
    return sim


def test_the_shape_round_trips():
    assert sk.build_kinds()["bed_shape"][-1] == "tapered"
    sim = _tapered()
    assert sim.bed.bottom_diameter == pytest.approx(0.04) and sim.bed.top_diameter == 0.025
    assert "diameter" not in sim.bed.fields
    assert sim.describe()["bed"]["shape"] == "tapered"
    doc = json.loads(sim.to_json())
    assert doc["bed"]["shape"]["kind"] == "tapered"
    assert_same_deck(sim, sk.Simulation.from_json(sim.to_json()))
    script = sk.to_script(sim)
    assert 'set_shape(\'tapered\', bottom_diameter=' in script
    ns = {}
    exec(compile(script, "<tapered>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])


def test_the_default_is_a_cone_of_equal_diameters():
    sim = sk.examples.Perez2019_A.load()
    bed = sim.bed.set_shape("tapered")
    assert bed.bottom_diameter == bed.top_diameter == 0.1


def test_a_run_uses_the_volume_of_the_cone():
    sim = _tapered()
    result = sim.run(cycles=2)
    assert result.ok, result.message
    b, t, length = 0.04, 0.025, sum(layer.length for layer in sim.layers)
    cylinder = _tapered()
    cylinder.bed.set_shape("cylinder", diameter=math.sqrt((b * b + b * t + t * t) / 3))
    volume = math.pi * length * (b * b + b * t + t * t) / 12
    for s in (sim, cylinder):
        derived = {e["key"]: e["value"] for e in s.deck_view()["bed"]["derived"]}
        assert derived["bed_volume"] == pytest.approx(volume, rel=1e-12)
        assert derived["adsorbent_mass"] > 0


def test_a_diameter_must_be_positive():
    result = _tapered(top=0.0).run(cycles=1)
    assert not result.ok and "top diameter of the tapered bed" in result.message
