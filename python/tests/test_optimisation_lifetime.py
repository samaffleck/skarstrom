"""Lifetime objectives in skarstrom.optimisation (the engine tests,
core/test/unit/test_lifetime_optimisation.cpp, check the evaluation itself).
The deck is Perez2019_A on 8 cells with a slow synthetic ageing mechanism and
a one-year plant life; every CSS solve stops after one cycle to stay quick."""

import json
import math
import subprocess
import sys

import pytest

import skarstrom
from skarstrom import optimisation as opt
from skarstrom.model import LifetimeResult

CO2 = "CarbonDioxide"


def _deck():
    sim = skarstrom.examples.Perez2019_A.load()
    sim.adsorbents["13X"].add_degradation("Ageing", target=CO2, kind="power_law",
                                          pre_exp_factor=2e-8, orders={CO2: 1})
    sim["layer[1].cells"] = 8
    sim["cost.plant_life_years"] = 1
    sim["cost.adsorbent_replacement_years"] = 0.6
    sim["lifetime.max_epoch_years"] = 1
    return sim


def _optimise(sim, variables, **kw):
    kw.setdefault("objectives", [opt.minimise(CO2, "cost_per_kg_life")])
    kw.setdefault("lifetime", {"replacement": "interval", "max_activity_change": 0.2})
    return opt.optimise(sim, variables, evaluations=2, init_samples=2, cycles=1, **kw)


def test_lifetime_kpis_are_known():
    assert set(opt.LIFETIME_KPIS) <= set(opt.KPIS)
    assert "cost_per_kg_life" in opt.LIFETIME_KPIS and "ncrc_life" in opt.LIFETIME_KPIS
    opt.minimise(CO2, "ncrc_life_undiscounted")  # a plain objective term


def test_lifetime_objective_keeps_the_optimums_run():
    sim = _deck()
    seen = []
    r = _optimise(sim, {"cost.adsorbent_replacement_years": (0.3, 1.0)},
                  constraints=[opt.at_least(CO2, "purity", 0.0)], progress=seen.append)
    assert len(r.evaluations) == 2 and len(seen) == 2  # no cold re-run
    assert all(e["lifetime"] is not None for e in seen)
    assert r.cold is None and r.cost == r.search_cost
    best = r.evaluations[r.best_index]
    others = [e for e in r.evaluations if e["index"] != r.best_index]
    assert best["lifetime"] is not None and all(e["lifetime"] is None for e in others)
    assert all(not e["warm"] for e in r.evaluations)

    life = r.lifetime
    assert isinstance(life, LifetimeResult) and life.ok, life.message
    assert life.settings["rule"] == "interval"
    assert life.settings["max_activity_change"] == pytest.approx(0.2)
    assert life.settings["interval_years"] == pytest.approx(r.x["cost.adsorbent_replacement_years"])
    # The lifetime KPI is the run's; the per-cycle KPI is the first epoch's.
    assert r.kpis[CO2]["cost_per_kg_life"] == life.kpis[f"{CO2}.cost_per_kg_life"]
    first = next(k for k in life.epochs[0]["kpis"] if k.component == CO2)
    assert r.kpis[CO2]["purity"] == first.purity
    assert math.isfinite(r.cost) and r.cost < 1e10
    assert sim["cost.adsorbent_replacement_years"] == 0.6  # optimise leaves the deck alone
    pytest.importorskip("pandas")
    assert "cost_per_kg_cumulative" in life.yearly.columns
    assert "CarbonDioxide.cost_per_kg_life" in r.table().columns


def test_every_lifetime_kpi_is_a_term():
    """The production, energy and sorbent totals are terms too, by key or as life:<key>."""
    for key in ("productivity_life", "energy_per_kg_life", "thermal_per_kg_life", "product_kg", "sorbent_used_kg"):
        assert key in opt.LIFETIME_KPIS
    with pytest.raises(ValueError, match="unknown KPI"):
        _optimise(_deck(), {"cost.adsorbent_replacement_years": (0.3, 1.0)},
                  objectives=[opt.maximise(CO2, "life:replacements")])
    sim = _deck()
    r = _optimise(sim, {"cost.adsorbent_replacement_years": (0.3, 1.0)},
                  objectives=[opt.maximise(CO2, "life:product_kg")],
                  constraints=[opt.at_most(CO2, "sorbent_used_kg", 1e6)])
    life = r.lifetime
    assert life is not None and life.ok, life.message
    product, sorbent = life.kpis[f"{CO2}.product_kg"], life.kpis["sorbent_used_kg"]
    assert product > 0 and sorbent > 0
    assert r.kpis[CO2]["product_kg"] == product and r.kpis[CO2]["sorbent_used_kg"] == sorbent
    assert r.search_cost == pytest.approx(-product)


def test_undefined_lifetime_kpi_costs_the_penalty():
    sim = _deck()
    sim["emissions.transport_storage"] = 2.0  # 2 kg CO2e per kg captured: no net removal
    r = _optimise(sim, {"cost.adsorbent_replacement_years": (0.3, 1.0)},
                  objectives=[opt.minimise(CO2, "ncrc_life")])
    assert all(e["cost"] == 1e10 and e["status"] == "completed" for e in r.evaluations)
    assert r.lifetime is not None and r.lifetime.kpis["net_removed_kg_life"] < 0
    assert math.isnan(r.lifetime.kpis["ncrc_life"])


def test_rule_and_variable_must_match():
    sim = _deck()
    with pytest.raises(ValueError, match="'threshold' replacement rule"):
        _optimise(sim, {"lifetime.capacity_threshold": (0.5, 0.9)})
    with pytest.raises(ValueError, match="'interval' replacement rule"):
        _optimise(sim, {"cost.adsorbent_replacement_years": (0.3, 1.0)}, lifetime={"replacement": "threshold"})
    with pytest.raises(ValueError, match="only affects a lifetime run"):
        _optimise(sim, {"lifetime.capacity_threshold": (0.5, 0.9)}, objectives=[opt.maximise(CO2, "purity")])
    with pytest.raises(ValueError, match="unknown lifetime option"):
        _optimise(sim, {"cost.adsorbent_replacement_years": (0.3, 1.0)}, lifetime={"rule": "interval"})
    with pytest.raises(ValueError, match="step-end pressure"):
        _optimise(sim, {"cost.adsorbent_replacement_years": (0.3, 1.0)},
                  constraints=[opt.at_least("step[1]", "end_pressure_bottom", 1e4)])


def test_threshold_variable_under_the_threshold_rule():
    r = _optimise(_deck(), {"lifetime.capacity_threshold": (0.85, 0.95)},
                  lifetime={"replacement": "threshold", "max_activity_change": 0.2})
    assert r.lifetime.settings["rule"] == "threshold"
    assert r.lifetime.settings["capacity_threshold"] == pytest.approx(r.x["lifetime.capacity_threshold"])


def test_front_points_keep_their_runs():
    front = opt.pareto(_deck(), {"cost.adsorbent_replacement_years": (0.3, 1.0)},
                       objectives=[opt.minimise(CO2, "cost_per_kg_life"), opt.maximise(CO2, "recovery")],
                       evaluations=2, init_samples=2, cycles=1, rerun_cold=True,
                       lifetime={"replacement": "interval", "max_activity_change": 0.2})
    assert front.front and not front.cold
    for p in front.front:
        assert isinstance(p["lifetime"], LifetimeResult)
        assert p["objectives"][f"min {CO2}.cost_per_kg_life"] == p["lifetime"].kpis["cost_per_kg_life"]


def test_cli_minimises_a_lifetime_kpi(tmp_path):
    deck = tmp_path / "deck.json"
    _deck().save(str(deck))
    out = subprocess.run(
        [sys.executable, "-m", "skarstrom", "optimise", str(deck), "--var", "cost.adsorbent_replacement_years:0.3:1",
         "--minimise", f"{CO2}.cost_per_kg_life", "--replacement", "interval", "--cycles", "1",
         "--setting", "lifetime.max_activity_change=0.2", "--evaluations", "2", "--init-samples", "2",
         "--json", "-q"], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    payload = json.loads(out.stdout)
    assert payload["cold"] is None
    assert payload["lifetime_kpis"]["cost_per_kg_life"] == payload["kpis"][CO2]["cost_per_kg_life"]
