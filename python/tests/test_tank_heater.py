"""The heater of a buffer-tank inlet: the set temperature, the duty and the round trips."""

import json

import numpy as np
import pytest

import skarstrom as sk

from test_build import assert_same_deck

T_SET = 380.0


def _tank_deck():
    """A light-product purge from a tank that the feed step fills."""
    sim = sk.examples.Yanez2020_H2_PSA_8bar.load()
    for layer in sim.layers:
        layer.cells = 10
    tanks = [i for p in sim.parameters(search="buffer_tank.percentage")
             for i in [int(p.path.split("[")[1].split("]")[0])]]
    return sim, tanks


def test_the_heater_round_trips_and_is_off_by_default():
    sim, tanks = _tank_deck()
    inlet = sim._endpoint(tanks[0])
    assert inlet.buffer_tank.heater is False
    assert "heater=True" not in sk.to_script(sim)
    source, percentage = inlet.buffer_tank.source, inlet.buffer_tank.percentage
    inlet = inlet.set_buffer_tank(source, percentage=percentage, heater=True)
    assert inlet.buffer_tank.heater is True
    assert json.loads(sim.to_json())["format_version"] == 6
    assert_same_deck(sim, sk.Simulation.from_json(sim.to_json()))
    script = sk.to_script(sim)
    assert "heater=True" in script
    ns = {}
    exec(compile(script, "<heater>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    inlet.set_buffer_tank(None)
    assert inlet.set_buffer_tank(source).buffer_tank.heater is False


def test_the_duty_is_in_the_stream_series_and_the_thermal_energy():
    assert "heater_duty" in sk.stream_variables()
    sim, tanks = _tank_deck()
    eid = tanks[0]
    inlet = sim._endpoint(eid)
    inlet.temperature = T_SET
    inlet.buffer_tank.heater = True
    result = sim.run(cycles=2)
    assert result.ok, result.message
    where = next(s for s in sim.streams() if s["endpoint_id"] == eid)
    series = {v: sim.stream_series(where["step"], where["name"], v) for v in ("temperature", "heater_duty", "molar_flow_rate")}
    flowing = np.abs(series["molar_flow_rate"].values) > 1e-9
    assert series["temperature"].values[flowing] == pytest.approx(T_SET)
    assert series["heater_duty"].unit == "W"
    w, t = series["heater_duty"].values, series["heater_duty"].time
    heat = float(np.sum(0.5 * (w[1:] + w[:-1]) * np.diff(t)))
    assert heat > 0
    # The deck has no other heat supply: the KPI is this duty over the product mass.
    k = next(k for k in sim.kpis() if k.valid and k.component == "Hydrogen")
    product = k.production_rate * sim.series("pressure", location="top").time[-1] * 2.01588e-3
    assert k.thermal_energy == pytest.approx(heat / product, rel=2e-2)
    assert max(k.step_thermal_energy) == pytest.approx(k.thermal_energy)
