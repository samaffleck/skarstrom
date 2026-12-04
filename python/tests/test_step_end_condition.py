"""Steps that end on a bed-end pressure (Step.end_on_pressure).

The engine tests (core/test/validation/test_step_end_pressure_trigger.cpp)
check the model against closed forms; these cover the Python surface on the
Perez 2019 column, coarse, one cycle.
"""

import json

import pytest

import skarstrom as sk
from skarstrom import ureg as u

COARSE = {"layer[1].cells": 10, "css.method": 0, "step[Evacuation].time": 300}
TARGET = 5.0e3  # between the evacuation's start (~7.7 kPa) and its end at a fixed 300 s (~3.2 kPa)


def _sim():
    sim = sk.examples.Perez2019_A.load()
    sim.update(COARSE)
    return sim


def _evacuation(sim):
    return next(r for r in sim.step_end_pressures() if r.step_name == "Evacuation")


def test_end_condition_leaves_default_to_off():
    sim = _sim()
    base = "step[Evacuation].end_condition"
    assert sim.get(f"{base}.enabled") is False
    assert sim.get(f"{base}.pressure") == pytest.approx(1e5)
    sim.steps["Evacuation"].end_on_pressure(5 * u.kPa, max_time=400)
    assert sim.get(f"{base}.enabled") is True
    assert sim.get(f"{base}.pressure") == pytest.approx(5e3)
    assert sim.get("step[Evacuation].time") == pytest.approx(400)
    assert "end_on_pressure(" in sk.to_script(sim)


def test_a_deck_carries_the_condition_only_when_set(tmp_path):
    sim = _sim()
    plain = tmp_path / "plain.json"
    sim.save(str(plain))
    assert "End_Condition" not in plain.read_text()
    sim.steps["Evacuation"].end_on_pressure(TARGET, location="bottom", direction="falling")
    path = tmp_path / "with.json"
    sim.save(str(path))
    assert "End_Condition" in path.read_text()
    back = sk.Simulation(str(path))
    assert back.get("step[Evacuation].end_condition.enabled") is True
    assert back.get("step[Evacuation].end_condition.pressure") == pytest.approx(TARGET)


def test_the_step_ends_at_its_end_pressure():
    fixed = _sim()
    assert fixed.run(cycles=1).ok
    sim = _sim()
    sim.steps["Evacuation"].end_on_pressure(TARGET, location="bottom")
    result = sim.run(cycles=1)
    assert result.ok, result.message
    evac = _evacuation(sim)
    assert evac.triggered
    assert evac.bottom == pytest.approx(TARGET, rel=1e-5)
    assert 0 < evac.duration < _evacuation(fixed).duration
    others = [r for r in sim.step_end_pressures() if r.step_name != "Evacuation"]
    assert not any(r.triggered for r in others)
    ends = sim.step_end_pressures()
    assert ends[-1].time == pytest.approx(sum(r.duration for r in ends), rel=1e-9)
    assert set(evac.as_dict()) >= {"duration", "triggered"}


def test_an_unreached_end_pressure_runs_to_the_maximum_time():
    sim = _sim()
    sim.steps["Evacuation"].end_on_pressure(1e3, location="bottom", max_time=60)
    assert sim.run(cycles=1).ok
    evac = _evacuation(sim)
    assert not evac.triggered
    assert evac.duration == pytest.approx(60)


def test_cli_sets_the_condition(tmp_path):
    deck = tmp_path / "deck.json"
    _sim().save(str(deck))
    from skarstrom import cli

    out = tmp_path / "out.json"
    import contextlib
    import io

    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        code = cli.main(["run", str(deck), "--cycles", "1", "--json", "-q",
                         "--set", "step[Evacuation].end_condition.enabled=true",
                         "--set", f"step[Evacuation].end_condition.pressure={TARGET}"])
    assert code == 0
    payload = json.loads(buf.getvalue())
    evac = next(r for r in payload["step_end_pressures"] if r["step_name"] == "Evacuation")
    assert evac["triggered"] is True
    out.write_text(buf.getvalue())


def test_the_end_cell_point_round_trips_and_watches_the_end_cell(tmp_path):
    sim = _sim()
    base = "step[Evacuation].end_condition"
    assert sim.get(f"{base}.point") == "face"
    sim.steps["Evacuation"].end_on_pressure(TARGET, location="bottom", point="end_cell")
    assert sim.get(f"{base}.point") == "end_cell"
    assert "point=" in sk.to_script(sim) and "end_cell" in sk.to_script(sim)
    path = tmp_path / "cell.json"
    sim.save(str(path))
    assert '"Point"' in path.read_text()
    assert sk.Simulation(str(path)).get(f"{base}.point") == "end_cell"

    result = sim.run(cycles=1)
    assert result.ok, result.message
    evac = _evacuation(sim)
    assert evac.triggered
    step = next(i for i, s in enumerate(sim.steps) if s.name == "Evacuation")
    prof = sim.profile("pressure", cycle=-1, step=step)
    assert prof.values[-1][0] == pytest.approx(TARGET, rel=1e-5)  # the packed bottom cell


def test_a_face_condition_saves_without_the_point(tmp_path):
    sim = _sim()
    sim.steps["Evacuation"].end_on_pressure(TARGET)
    path = tmp_path / "face.json"
    sim.save(str(path))
    assert '"Point"' not in path.read_text()
    assert "point=" not in sk.to_script(sim)


def test_an_unreached_end_pressure_gives_a_run_health_warning():
    sim = _sim()
    sim.steps["Evacuation"].end_on_pressure(1e3, location="bottom", max_time=60)
    result = sim.run(cycles=1)
    assert result.ok and not result.healthy
    w = next(w for w in result.warnings if w.code == "END_PRESSURE_NOT_REACHED")
    assert w.step_name == "Evacuation" and w.cycle == 0
    assert w.threshold == pytest.approx(1e3) and w.value > 1e3


def test_fraction_mode_refuses_an_end_condition():
    sim = _sim()
    sim.set("cycle.step_time_mode", "fraction")
    sim.steps["Evacuation"].end_on_pressure(TARGET)
    result = sim.run(cycles=1)
    assert not result.ok
    assert "fraction" in result.message.lower() or "FRACTION" in result.message
