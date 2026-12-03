"""The SUPERSATURATION run-health code reaches Python unchanged.

The bundled humid DAC breakthrough runs at about 0.49 relative saturation
(1.15 % water at 293.15 K and 1 atm); raising its feed to 3 % water (1.3 times
p_sat at 293.15 K) takes it past saturation at the wall, which the model does not handle.
"""
import math

import skarstrom as sk


def _humid_dac(y_water):
    sim = sk.examples.Illustrative_Humid_DAC_Breakthrough.load()
    sim["layer[1].cells"] = 10
    sim["step[1].time"] = 300.0
    sim["endpoint[1].y[Water]"] = y_water
    sim["endpoint[1].y[Nitrogen]"] = 1.0 - y_water - 0.0004
    return sim


def test_humid_feed_below_saturation_is_silent():
    sim = _humid_dac(0.0115)
    result = sim.run()
    assert result.healthy and result.warnings == []
    cycle = sim.run_health().cycles[-1]
    assert 0.3 < cycle.supersaturation_gas < 1.0
    assert 0.3 < cycle.supersaturation_wall < 1.0


def test_supersaturated_feed_gives_the_code():
    sim = _humid_dac(0.03)
    assert sim["settings.warn_supersaturation"] is True
    result = sim.run()
    assert result.status in ("completed", "reached_css")  # a warning, not a failure
    assert not result.healthy
    (w,) = [w for w in result.warnings if w.code == "SUPERSATURATION"]
    assert w.component == "Water" and w.threshold == 1.0
    # The heat of water sorption warms the gas at the front, so the cooler wall
    # passes saturation first (the cold-wall measure).
    assert 1.0 < w.value < 1.4
    assert w.as_dict()["code"] == "SUPERSATURATION"
    assert "supersaturated" in w.message

    off = _humid_dac(0.03)
    off["settings.warn_supersaturation"] = False
    result = off.run()
    assert all(w.code != "SUPERSATURATION" for w in result.warnings)
    assert math.isnan(off.run_health().cycles[-1].supersaturation_gas)


def test_condensing_component_is_judged_at_the_step_end():
    # With the hold-up on for water, the condensation model removes the excess:
    # the peak measures no longer fire for water (issue #386), and the gas at
    # the end of each step is judged against 1.05 instead.
    dry = _humid_dac(0.0115)  # condensation off: no step-end measure
    dry.run()
    assert math.isnan(dry.run_health().cycles[-1].supersaturation_step_end)

    sim = sk.examples.Illustrative_Humid_DAC_TVSA_Holdup.load()
    sim["cycle.number_of_cycles"] = 1
    sim["css.method"] = 0
    result = sim.run()
    assert all(w.code != "SUPERSATURATION" for w in result.warnings)
    cycle = sim.run_health().cycles[-1]
    assert cycle.supersaturation_step_end < 1.05
