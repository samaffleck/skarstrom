"""Tests for skarstrom.optimisation and warm-started studies.

The loop itself is checked in the engine's test suite
(core/test/integration/test_warm_start_cache.cpp); these tests cover the
Python surface on the TSA example with a coarse grid, run to CSS.
"""

import math

import pytest

import skarstrom
from skarstrom import optimisation as opt
from skarstrom import sensitivity as sa

try:
    import pandas  # noqa: F401
    HAVE_PANDAS = True
except ImportError:  # tables need pandas, an optional dependency
    HAVE_PANDAS = False

DECK = "Illustrative_TSA_13X"
COARSE = {"layer[1].cells": 6}


@pytest.fixture(scope="module")
def sim():
    return skarstrom.examples.get(DECK).load()


def test_optimise_warm_starts_and_reports_the_cold_optimum(sim):
    t = sim.get("step[1].time")
    seen = []
    r = opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)},
                     objectives=[opt.maximise("CarbonDioxide", "recovery")],
                     constraints=[opt.at_least("CarbonDioxide", "purity", 0.5, penalty=10)],
                     evaluations=3, init_samples=2, settings=COARSE, progress=seen.append)
    assert len(r.evaluations) == 3 and len(seen) == 4  # and the cold re-run
    assert not r.evaluations[0]["warm"]
    assert all(e["warm"] and e["css_reached"] for e in r.evaluations[1:])
    assert r.cold is not None and not r.cold["warm"] and r.cold["index"] == -1
    assert r.cost == r.cold["cost"]
    assert r.cost == pytest.approx(r.search_cost, abs=100 * sim.get("css.state_tolerance"))
    assert 0.8 * t <= r.x["step[1].time"] <= 1.2 * t
    assert 0 < r.kpis["CarbonDioxide"]["recovery"] <= 1
    if HAVE_PANDAS:
        table = r.table()
        assert list(table["index"]) == [0, 1, 2, -1]
        assert {"step[1].time", "cost", "warm", "cycles_run", "CarbonDioxide.recovery"} <= set(table.columns)
    copy = sim.copy()
    r.apply(copy)
    assert copy.get("step[1].time") == pytest.approx(r.x["step[1].time"])
    assert sim.get("step[1].time") == t  # optimise leaves the deck alone

    cold = opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)},
                        objectives=[opt.maximise("CarbonDioxide", "recovery")],
                        evaluations=2, init_samples=2, settings=COARSE, warm_start=False, rerun_cold=False)
    assert not any(e["warm"] for e in cold.evaluations) and cold.cold is None
    assert cold.cost == cold.search_cost


def test_optimise_checks_its_set_up(sim):
    obj = [opt.maximise("CarbonDioxide", "recovery")]
    with pytest.raises(ValueError):
        opt.optimise(sim, {}, obj)
    with pytest.raises(ValueError):
        opt.optimise(sim, {"step[1].time": (1, 2)}, [])
    with pytest.raises(ValueError, match="unknown KPI"):
        opt.optimise(sim, {"step[1].time": (1, 2)}, [opt.maximise("CarbonDioxide", "happiness")])
    with pytest.raises(ValueError, match="no such parameter"):
        opt.optimise(sim, {"step[999].time": (1, 2)}, obj)
    with pytest.raises(ValueError, match="lower < upper"):
        opt.optimise(sim, {"step[1].time": (2, 1)}, obj)
    with pytest.raises(ValueError, match="not tracked"):
        opt.optimise(sim, {"step[1].time": (1, 2)}, [opt.maximise("Nitrogen", "purity")])


def test_state_cache_and_run_warm(sim):
    t = sim.get("step[1].time")
    cache = skarstrom.StateCache([0.8 * t], [1.2 * t])
    assert len(cache) == 0 and cache.dimension == 1 and cache.nearest([t]) is None
    a = sim.copy()
    a.set("layer[1].cells", 6)
    run, info = opt.run_warm(a, cache, [t])
    assert run.css_reached and not info["warm"] and info["cached"] and len(cache) == 1
    state, distance = cache.nearest([1.1 * t])
    assert isinstance(state, skarstrom.CycleState) and distance == pytest.approx(0.25)
    b = sim.copy()
    b.set("layer[1].cells", 6)
    b.set("step[1].time", 1.1 * t)
    run2, info2 = opt.run_warm(b, cache, [1.1 * t])
    assert info2["warm"] and info2["note"] == "" and run2.cycles_run < run.cycles_run
    assert info2["start_cycles"] == run.cycles_run and len(cache) == 2
    assert cache.normalise([t]) == pytest.approx([0.5])


def test_study_warm_starts_its_runs(sim):
    inputs = [sa.relative("step[1].time", 0.1)]
    outputs = ["CarbonDioxide.purity", "CarbonDioxide.recovery"]
    warm = sa.Study(sim, inputs, outputs=outputs, settings=COARSE)
    cold = sa.Study(sim, inputs, outputs=outputs, settings=COARSE, warm_start=False)
    assert warm.warm_start and warm.describe()["warm_start"] and not cold.warm_start
    assert "warm_start" not in warm.setup()  # a run option, not saved with the deck
    ws = warm.screen(trajectories=1)
    cs = cold.screen(trajectories=1)
    assert [s["warm"] for s in ws.samples] == [False, True]
    assert not any(s["warm"] for s in cs.samples)
    assert ws.samples[1]["cycles_run"] < cs.samples[1]["cycles_run"]
    tol = 100 * sim.get("css.state_tolerance")
    for a, b in zip(ws.samples, cs.samples):
        for x, y in zip(a["outputs"], b["outputs"]):
            assert math.isfinite(x) and abs(x - y) <= tol
    if HAVE_PANDAS:
        assert {"warm", "cycles_run", "note"} <= set(ws.samples_table().columns)


TINY = dict(evaluations=2, init_samples=2, warm_start=False, rerun_cold=False, cycles=3, settings=COARSE)


def test_deck_user_variable_is_a_decision_variable(sim):
    t = sim.get("step[1].time")
    deck = sim.copy()
    deck.add_variable("t_ads", t, category="time")
    deck.set("step[1].time", "t_ads")
    obj = [opt.maximise("CarbonDioxide", "recovery")]
    by_variable = opt.optimise(deck, {"variable[t_ads]": (0.8 * t, 1.2 * t)}, obj, **TINY)
    direct = opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)}, obj, **TINY)
    for a, b in zip(by_variable.evaluations, direct.evaluations):
        assert a["x"] == b["x"] and a["cost"] == b["cost"]  # the step time followed the variable


def test_call_level_variable_and_assign(sim):
    t = sim.get("step[1].time")
    obj = [opt.maximise("CarbonDioxide", "recovery")]
    r = opt.optimise(sim, {"stretch": (0.8, 1.2)}, obj, assign={"step[1].time": f"{t!r} * stretch"}, **TINY)
    assert set(r.x) == {"stretch"} and 0.8 <= r.x["stretch"] <= 1.2
    for e in r.evaluations:
        assert e["accepted"] and e["assigned"][0] == pytest.approx(e["x"][0] * t)
    assert r.assigned["step[1].time"] == pytest.approx(r.x["stretch"] * t)
    if HAVE_PANDAS:
        assert {"stretch", "step[1].time", "cost"} <= set(r.table().columns)
    copy = sim.copy()
    r.apply(copy)
    assert copy.get("step[1].time") == pytest.approx(r.x["stretch"] * t)
    assert "stretch" not in sim.to_json()  # the deck is unchanged
    with pytest.raises(ValueError, match="no assignment uses it"):
        opt.optimise(sim, {"strech": (0.8, 1.2)}, obj, assign={"step[1].time": f"{t!r} * stretch"}, **TINY)
    with pytest.raises(ValueError, match="both a decision variable and an assignment"):
        opt.optimise(sim, {"stretch": (0.8, 1.2), "step[1].time": (1, 2)}, obj,
                     assign={"step[1].time": f"{t!r} * stretch"}, **TINY)


def test_log_scale_variable(sim):
    t = sim.get("step[1].time")
    obj = [opt.maximise("CarbonDioxide", "recovery")]
    r = opt.optimise(sim, {"step[1].time": (0.5 * t, 2 * t, "log")}, obj, **TINY)
    assert all(0.5 * t * (1 - 1e-12) <= e["x"][0] <= 2 * t * (1 + 1e-12) for e in r.evaluations)
    same = opt.optimise(sim, {"step[1].time": opt.bounds(0.5 * t, 2 * t, scale="log")}, obj, **TINY)
    assert [e["x"] for e in same.evaluations] == [e["x"] for e in r.evaluations]
    with pytest.raises(ValueError, match="must be > 0"):
        opt.optimise(sim, {"step[1].time": (0, t, "log")}, obj, **TINY)
    with pytest.raises(ValueError, match="scale"):
        opt.bounds(1, 2, scale="cubic")


def test_cli_optimise(tmp_path):
    from skarstrom import cli
    import json as _json

    sim = skarstrom.examples.get(DECK).load()
    t = sim.get("step[1].time")
    save = tmp_path / "result.json"
    out = tmp_path / "optimum.json"
    code = cli.main([
        "optimise", DECK, "--var", "stretch:0.8:1.2", "--assign", f"step[1].time={t!r} * stretch",
        "--maximise", "CarbonDioxide.recovery", "--at-least", "CarbonDioxide.purity=0.5:10",
        "--evaluations", "2", "--init-samples", "2", "--no-warm-start", "--cycles", "3",
        "--setting", "layer[1].cells=6", "--save", str(save), "--out", str(out), "-q"])
    assert code == 0
    payload = _json.loads(save.read_text())
    assert len(payload["evaluations"]) == 2 and payload["cold"]["index"] == -1
    assert payload["assigned"]["step[1].time"] == pytest.approx(payload["x"]["stretch"] * t)
    assert skarstrom.Simulation.from_file(str(out)).get("step[1].time") == pytest.approx(
        payload["assigned"]["step[1].time"])


def test_seed_points_are_evaluated_first(sim):
    t = sim.get("step[1].time")
    obj = [opt.maximise("CarbonDioxide", "recovery")]
    r = opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)}, obj, seeds=[{"step[1].time": 0.9 * t}, [1.1 * t]],
                     **dict(TINY, evaluations=3))
    assert [e["x"][0] for e in r.evaluations[:2]] == pytest.approx([0.9 * t, 1.1 * t])
    assert len(r.evaluations) == 3 and r.search_cost == min(e["cost"] for e in r.evaluations)
    with pytest.raises(ValueError, match="outside its bounds"):
        opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)}, obj, seeds=[[2 * t]], **TINY)
    with pytest.raises(ValueError, match="no value for"):
        opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)}, obj, seeds=[{}], **TINY)


def test_pareto_front_of_opposite_objectives(sim):
    # Maximise and minimise the same KPI: no point dominates another, so every
    # accepted evaluation is on the front, ordered by the first objective.
    t = sim.get("step[1].time")
    objs = [opt.maximise("CarbonDioxide", "recovery"), opt.minimise("CarbonDioxide", "recovery")]
    seen = []
    r = opt.pareto(sim, {"step[1].time": (0.7 * t, 1.3 * t)}, objs, seeds=[{"step[1].time": t}],
                   **dict(TINY, evaluations=4), progress=seen.append)
    assert len(r.evaluations) == 4 and len(seen) == 4
    assert r.evaluations[0]["x"] == pytest.approx([t])
    assert sorted(r.front_indices) == [e["index"] for e in r.evaluations if e["accepted"]]
    rec = [p["objectives"]["max CarbonDioxide.recovery"] for p in r.front]
    assert rec == sorted(rec, reverse=True)
    assert r.labels == ["max CarbonDioxide.recovery", "min CarbonDioxide.recovery"]
    if HAVE_PANDAS:
        assert r.table()["on_front"].sum() == len(r.front) == len(r.front_table())
    copy = sim.copy()
    r.apply(copy, 0)
    assert copy.get("step[1].time") == pytest.approx(r.front[0]["x"]["step[1].time"])
    with pytest.raises(ValueError, match="two or more objectives"):
        opt.pareto(sim, {"step[1].time": (0.7 * t, 1.3 * t)}, objs[:1], **TINY)

    # A constraint nothing meets: an empty front.
    none = opt.pareto(sim, {"step[1].time": (0.7 * t, 1.3 * t)}, objs,
                      constraints=[opt.at_least("CarbonDioxide", "recovery", 2.0)], **TINY)
    assert none.front == [] and all(e["violation"] > 0 for e in none.evaluations)


def test_cli_optimise_front(tmp_path):
    from skarstrom import cli
    import json as _json

    t = skarstrom.examples.get(DECK).load().get("step[1].time")
    save = tmp_path / "front.json"
    code = cli.main([
        "optimise", DECK, "--front", "--var", f"step[1].time:{0.7 * t!r}:{1.3 * t!r}",
        "--maximise", "CarbonDioxide.recovery", "--minimise", "CarbonDioxide.recovery",
        "--seed-point", f"step[1].time={t!r}", "--evaluations", "3", "--init-samples", "2",
        "--no-warm-start", "--cycles", "3", "--setting", "layer[1].cells=6", "--save", str(save),
        "--out", str(tmp_path / "point.json"), "-q"])
    assert code == 0
    payload = _json.loads(save.read_text())
    assert payload["evaluations"][0]["x"]["step[1].time"] == pytest.approx(t)
    assert len(payload["front"]) >= 1
    assert (tmp_path / "point_1.json").exists()


def test_workers_batch_the_start_alike_on_any_number_of_threads(sim):
    t = sim.get("step[1].time")
    obj = [opt.maximise("CarbonDioxide", "recovery")]
    kw = dict(evaluations=4, init_samples=3, settings=COARSE, rerun_cold=False)
    one = opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)}, obj, workers=1, **kw)
    three = opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)}, obj, workers=3, **kw)
    assert [e["x"] for e in one.evaluations] == [e["x"] for e in three.evaluations]
    assert [e["cost"] for e in one.evaluations] == [e["cost"] for e in three.evaluations]
    # dlib's start (the middle of the box and two random points) is one batch
    # on an empty cache: all three runs start cold.
    assert [e["warm"] for e in one.evaluations] == [False, False, False, True]
    with pytest.raises(ValueError):
        opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)}, obj, workers=0, **kw)


def test_study_threads_give_the_same_samples(sim):
    inputs = [sa.relative("step[1].time", 0.1)]
    outputs = ["CarbonDioxide.purity", "CarbonDioxide.recovery"]
    one = sa.Study(sim, inputs, outputs=outputs, settings=COARSE, threads=1).screen(trajectories=2)
    two = sa.Study(sim, inputs, outputs=outputs, settings=COARSE, threads=2).screen(trajectories=2)
    assert [s["outputs"] for s in one.samples] == [s["outputs"] for s in two.samples]
    assert not any(s["warm"] for s in one.samples)  # one batch on an empty cache
    assert one.result == two.result
    with pytest.raises(ValueError):
        sa.Study(sim, inputs, outputs=outputs, threads=2, workers=2)
    with pytest.raises(ValueError):
        sa.Study(sim, inputs, outputs=outputs, threads=0)
