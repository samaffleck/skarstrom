import math

import pytest

import skarstrom as sk


def test_profile_samples_follow_the_engine_ramp():
    sim = sk.examples.Ferre2026_NaYF.load()
    before = sim.deck_view()
    s = sim.profile_samples(3, "pressure", n=11, start_pressure=5e5)
    assert s["kind"] == "exponential" and s["unit"] == "Pa" and s["start_from_bed"]
    assert len(s["time"]) == len(s["value"]) == 11
    assert s["time"][0] == 0.0 and math.isclose(s["time"][-1], s["step_time"])
    assert s["value"][0] == pytest.approx(5e5)
    # Monotone towards the end value of the blowdown.
    diffs = [b - a for a, b in zip(s["value"], s["value"][1:])]
    assert all(d <= 0 for d in diffs) or all(d >= 0 for d in diffs)
    assert sim.deck_view() == before  # the deck is unchanged (to_json bumps the info version)


def test_profile_samples_refuse_a_missing_target():
    sim = sk.examples.Ferre2026_NaYF.load()
    with pytest.raises(ValueError):
        sim.profile_samples(9999, "pressure")
    with pytest.raises(ValueError):
        sim.profile_samples(3, "speed")
