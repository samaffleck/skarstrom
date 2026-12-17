"""A pump stream's pressure setpoint (New in 0.23).

The engine tests (core/test/unit/test_pump_setpoint.cpp) check the model;
these cover the Python surface on the Perez 2019 column, coarse, one cycle,
with the evacuation driven by a constant-power vacuum pump.
"""

import pytest

import skarstrom as sk
from skarstrom import ureg as u

COARSE = {"layer[1].cells": 10, "css.method": 0, "step[Evacuation].time": 300}
SETPOINT = 4e3  # below the blowdown's end (~7.7 kPa)


def _pumped(**setpoint):
    sim = sk.examples.Perez2019_A.load()
    sim.update(COARSE)
    sim.steps["Evacuation"].bottom.set_streams("outlet", [sk.PumpStream(
        "Vacuum pump", power=100, pump=sk.Pump("vacuum_pump", efficiency_model="vacuum_pump",
                                               discharge_pressure=1e5), **setpoint)])
    return sim, sim.steps["Evacuation"].bottom[0]


def _evacuation_end(sim):
    return next(r for r in sim.step_end_pressures() if r.step_name == "Evacuation").bottom


def test_the_setpoint_is_off_by_default():
    sim, pump = _pumped()
    assert sim.get(f"endpoint[{pump.id}].use_setpoint") is False
    assert f"endpoint[{pump.id}].pressure" not in sim._index().by_path
    assert "setpoint=" not in sk.to_script(sim)
    with pytest.raises(ValueError, match="setpoint"):
        _pumped(proportional_band=200)


def test_a_constant_setpoint_is_held_and_round_trips():
    sim, pump = _pumped(setpoint=SETPOINT * u.Pa, proportional_band=200)
    assert pump.use_setpoint is True
    assert sim.get("step[Evacuation].bottom[Vacuum pump].pressure") == pytest.approx(SETPOINT)
    assert pump.proportional_band == pytest.approx(200)
    script = sk.to_script(sim)
    assert "setpoint=4000.0, proportional_band=200.0" in script
    ns = {}
    exec(compile(script, "<setpoint>", "exec"), ns)
    copy = ns["sim"]
    eid = copy.steps["Evacuation"].bottom[0].id
    assert copy.get(f"endpoint[{eid}].use_setpoint") is True
    assert copy.get(f"endpoint[{eid}].pressure") == pytest.approx(SETPOINT)

    assert sim.run(cycles=1).ok
    assert SETPOINT <= _evacuation_end(sim) <= SETPOINT + 200


def test_a_setpoint_ramp_round_trips():
    sim, pump = _pumped(setpoint=sk.exponential(5e3, time=60))
    assert sim.describe()["steps"][2]["bottom"]["streams"][0]["profile"] == "exponential"
    assert sim.get(f"endpoint[{pump.id}].pressure_exponential_end") == pytest.approx(5e3)
    assert sim.get(f"endpoint[{pump.id}].pressure_exponential_time") == pytest.approx(60)
    script = sk.to_script(sim)
    assert "setpoint=sk.exponential(5000.0, time=60.0)" in script
    ns = {}
    exec(compile(script, "<setpoint ramp>", "exec"), ns)
    eid = ns["sim"].steps["Evacuation"].bottom[0].id
    assert ns["sim"].get(f"endpoint[{eid}].pressure_exponential_end") == pytest.approx(5e3)
    # Saved and loaded with the deck.
    copy = sk.Simulation.from_json(sim.to_json())
    assert copy.get(f"endpoint[{pump.id}].use_setpoint") is True
    assert copy.get(f"endpoint[{pump.id}].pressure_exponential_time") == pytest.approx(60)
