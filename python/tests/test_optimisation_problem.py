"""Operating limits, the optimisation problem JSON and the CLI's --limit / --problem.

The driver itself (chunks, warm starts, the result against the blocking
loop) is checked in the engine's test suite
(core/test/integration/test_optimisation_driver.cpp); these tests cover the
Python surface on the TSA example with a coarse grid and few cycles.
"""

import json
import math

import pytest

import skarstrom
from skarstrom import cli
from skarstrom import optimisation as opt

DECK = "Illustrative_TSA_13X"
COARSE = {"layer[1].cells": 6}


@pytest.fixture(scope="module")
def sim():
    return skarstrom.examples.get(DECK).load()


def _problem(sim, **options):
    t = sim.get("step[1].time")
    return {
        "variables": [{"path": "step[1].time", "lower": 0.8 * t, "upper": 1.2 * t}],
        "objectives": [{"component": "CarbonDioxide", "metric": "recovery", "direction": "max"}],
        "constraints": [{"component": "CarbonDioxide", "metric": "purity", "sense": ">=", "target": 0.5,
                         "penalty": 10}],
        "limits": [{"kind": "pressure_drop", "target": 1e9, "penalty": 1},
                   {"kind": "healthy_css", "penalty": 3}],
        "options": dict({"evaluations": 2, "init_samples": 2, "warm_start": False, "rerun_cold": False,
                         "cycles": 2, "settings": COARSE}, **options),
    }


def test_limits_add_their_penalties_and_every_evaluation_reports_its_measures(sim):
    t = sim.get("step[1].time")
    common = dict(objectives=[opt.maximise("CarbonDioxide", "recovery")], evaluations=2, init_samples=2,
                  warm_start=False, rerun_cold=False, cycles=2, settings=COARSE)
    plain = opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)}, **common)
    held = opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)},
                        limits=[opt.limit("min_pressure", 1e9, penalty=2), opt.limit("healthy_css", penalty=3)],
                        **common)
    for a, b in zip(plain.evaluations, held.evaluations):
        assert a["x"] == b["x"]  # the first points do not depend on the costs
        lim = b["limits"]
        assert set(lim) == {"fluidisation", "min_pressure", "pressure_drop", "healthy", "css", "dew_point",
                            "water_ppmv"}
        assert math.isnan(lim["dew_point"]) and math.isnan(lim["water_ppmv"])  # no water in this deck
        assert math.isfinite(lim["min_pressure"]) and math.isfinite(lim["pressure_drop"])
        assert lim["css"] is False  # two cycles: no CSS
        assert isinstance(b["run_health"], list)
        expected = a["cost"] + 2 * (1e9 - lim["min_pressure"]) / 1e9 + 3
        assert b["cost"] == pytest.approx(expected, rel=1e-12)
        assert not b["feasible"]
        assert a["feasible"] == a["accepted"]  # no constraint, no limit
        assert a["limits"]["min_pressure"] == lim["min_pressure"]


def test_limit_helpers():
    from skarstrom import ureg as u

    assert opt.limit("min_pressure", 10 * u.kPa).target == pytest.approx(1e4)
    assert opt.limit("healthy_css").kind == "healthy_css"
    with pytest.raises(ValueError, match="unknown operating limit"):
        opt.limit("vacuum", 1.0)
    assert set(opt.LIMITS) == {"fluidisation", "min_pressure", "pressure_drop", "healthy_css", "dew_point", "water_ppmv"}


def test_operating_limits_report_the_pressure_drop_per_metre(sim):
    s = sim.copy()
    s.update(COARSE)
    s.run(cycles=2)
    report = s.operating_limits()
    assert all(math.isfinite(step.max_pressure_drop_per_metre) for step in report.steps)
    p = s.profile("pressure", cycle=-1, step=0)
    length = float(p.z[-1] - p.z[0])
    dp = max(abs(float(row[-1]) - float(row[0])) / length for row in p.values)
    assert report.steps[0].max_pressure_drop_per_metre == pytest.approx(dp, rel=1e-12)


def test_optimise_problem_matches_optimise(sim):
    problem = _problem(sim)
    rows = []
    result = opt.optimise_problem(sim, problem, rows.append)
    assert result["status"] == "completed" and result["method"] == "maxlipo"
    assert len(result["evaluations"]) == 2 and [r["index"] for r in rows] == [0, 1]
    row = result["evaluations"][0]
    assert {"x", "kpis", "limits", "run_health", "cost", "feasible", "life_kpis"} <= set(row)
    assert 0 < row["kpis"]["CarbonDioxide"]["purity"] <= 1

    # The same problem through opt.optimise: the same evaluations.
    t = sim.get("step[1].time")
    same = opt.optimise(sim, {"step[1].time": (0.8 * t, 1.2 * t)},
                        objectives=[opt.maximise("CarbonDioxide", "recovery")],
                        constraints=[opt.at_least("CarbonDioxide", "purity", 0.5, penalty=10)],
                        limits=[opt.limit("pressure_drop", 1e9), opt.limit("healthy_css", penalty=3)],
                        evaluations=2, init_samples=2, warm_start=False, rerun_cold=False, cycles=2,
                        settings=COARSE)
    for a, b in zip(same.evaluations, result["evaluations"]):
        assert a["x"][0] == b["x"]["step[1].time"]
        assert a["cost"] == b["cost"]
    assert result["best_index"] == same.best_index

    # A text problem works too; an invalid one names the field.
    assert opt.optimise_problem(sim, json.dumps(problem))["evaluations"][1]["cost"] == result["evaluations"][1]["cost"]
    bad = dict(problem, limits=[{"kind": "vacuum", "target": 1}])
    with pytest.raises(ValueError, match="unknown operating limit"):
        opt.optimise_problem(sim, bad)


def test_problem_manifest():
    m = opt.problem_manifest()
    assert set(m["sections"]) == {"variables", "objectives", "constraints", "limits", "options"}
    assert [lim["key"] for lim in m["limits"]] == ["fluidisation", "min_pressure", "pressure_drop", "healthy_css",
                                                 "dew_point", "water_ppmv"]
    keys = {x["key"] for x in m["metrics"]}
    assert {"purity", "recovery", "cost_per_kg_life", "end_pressure_bottom", "conversion"} <= keys
    lifetime = [x["key"] for x in m["metrics"] if x["kind"] == "lifetime"]
    assert lifetime == list(opt.LIFETIME_KPIS)
    better = {x["key"]: x["better"] for x in m["metrics"]}
    assert better["productivity_life"] == "higher" and better["sorbent_used_kg"] == "lower"
    options = {f["key"]: f for f in m["sections"]["options"]["fields"]}
    assert options["evaluations"]["default"] == 35 and options["warm_start"]["default"] is True


def test_cli_limit_and_problem(sim, tmp_path, capsys):
    deck = tmp_path / "deck.json"
    sim.save(str(deck))
    problem = tmp_path / "problem.json"
    problem.write_text(json.dumps(_problem(sim)))
    assert cli.main(["optimise", str(deck), "--problem", str(problem), "-q"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["status"] == "completed" and len(out["evaluations"]) == 2

    t = sim.get("step[1].time")
    code = cli.main(["optimise", str(deck), "--var", f"step[1].time:{0.8 * t}:{1.2 * t}",
                     "--maximise", "CarbonDioxide.recovery", "--limit", "min_pressure=1e9:2",
                     "--limit", "healthy_css:3", "--evaluations", "2", "--init-samples", "2",
                     "--no-warm-start", "--no-rerun-cold", "--cycles", "2", "--setting", "layer[1].cells=6",
                     "--json", "-q"])
    assert code == 0
    out = json.loads(capsys.readouterr().out)
    ev = out["evaluations"][0]
    assert ev["feasible"] is False and ev["limits"]["css"] is False
    with pytest.raises(SystemExit, match="--limit"):
        cli.main(["optimise", str(deck), "--var", "step[1].time:1:2", "--maximise", "CarbonDioxide.recovery",
                  "--limit", "vacuum=1"])
