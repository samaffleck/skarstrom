"""Lifetime runs on the Python side: Simulation.run_lifetime(), LifetimeResult and
`skarstrom lifetime` (the engine tests, core/test/unit/test_lifetime.cpp, check the
driver itself). The runs stop every CSS solve after one cycle to stay quick."""

import json
import math
import subprocess
import sys

import pytest

import skarstrom


def _deck(mechanism=True):
    sim = skarstrom.examples.Perez2019_A.load()
    if mechanism:
        sim.adsorbents["13X"].add_degradation("Ageing", target="CarbonDioxide", kind="power_law",
                                              pre_exp_factor=2e-7, orders={"CarbonDioxide": 1})
    sim["cost.plant_life_years"] = 1
    sim["cost.adsorbent_replacement_years"] = 0.6
    sim["lifetime.max_activity_change"] = 0.2
    sim["lifetime.max_epoch_years"] = 1
    sim["cycle.number_of_cycles"] = 1
    return sim


def test_registry_paths():
    sim = skarstrom.examples.Perez2019_A.load()
    paths = {p.path for p in sim.parameters(search="lifetime")}
    assert {"lifetime.replacement_rule", "lifetime.capacity_threshold", "lifetime.max_activity_change",
            "lifetime.max_epoch_years", "lifetime.integrator"} <= paths
    assert sim["lifetime.capacity_threshold"] == pytest.approx(0.7)
    sim["lifetime.replacement_rule"] = 1
    sim["lifetime.capacity_threshold"] = 0.6
    again = skarstrom.Simulation(sim.to_json())
    assert again["lifetime.replacement_rule"] == 1
    assert again["lifetime.capacity_threshold"] == pytest.approx(0.6)
    saved = json.loads(sim.to_json())["lifetime"]
    assert saved["replacement_rule"] == "threshold" and float(saved["capacity_threshold"]) == pytest.approx(0.6)


def test_interval_run():
    sim = _deck()
    seen = []
    life = sim.run_lifetime(progress=lambda p: seen.append(p) or True)
    assert life.ok, life.message
    assert life.targets == ["13X/CarbonDioxide"]
    assert life.settings["rule"] == "interval"
    assert len(life.replacements) == 1
    assert life.replacements[0]["t"] == pytest.approx(0.6, abs=1e-3)
    assert life.stats["lives_simulated"] == 1 and life.stats["lives_copied"] == 1
    assert life.epochs[0]["t"][0] == 0.0
    assert life.epochs[-1]["t"][1] == pytest.approx(1.0)
    assert any(e["copied"] for e in life.epochs)
    a0 = life.epochs[0]["activity"]["13X/CarbonDioxide"]
    assert len(a0) == len(life.cells["13X/CarbonDioxide"]) and max(a0) == pytest.approx(1.0)
    assert min(life.epochs[0]["activity_end"]["13X/CarbonDioxide"]) < 1.0
    for k in ("productivity_life", "energy_per_kg_life", "sorbent_used_kg", "replacements",
              "mean_capacity_at_replacement", "CarbonDioxide.product_kg"):
        assert k in life.kpis
    assert life.kpis["replacements"] == 1
    assert life.kpis["mean_capacity_at_replacement"] < 1
    assert seen and seen[-1]["fraction"] <= 1.0
    # JSON: NaN as null, the documented shape.
    d = json.loads(life.to_json())["lifetime"]
    assert set(d) >= {"settings", "epochs", "yearly", "kpis", "replacements", "cells"}
    assert d["epochs"][0]["kpis"]["CarbonDioxide"]["valid"] in (True, False)
    assert set(d["epochs"][0]["loss_per_cycle"]["13X/CarbonDioxide"]) >= {"mean", "by_step", "by_mechanism"}


def test_tables():
    pytest.importorskip("pandas")
    life = _deck().run_lifetime("none")
    assert life.ok and not life.replacements
    act = life.activity()
    assert act.shape == (len(life.epochs) + 1, len(life.cells["13X/CarbonDioxide"]))
    assert act.index[0] == 0.0 and act.iloc[0].max() == pytest.approx(1.0)
    assert (act.iloc[-1] <= act.iloc[0]).all()
    y = life.yearly
    assert list(y.index) == [1]
    assert {"product_kg", "CarbonDioxide.product_kg", "replacements", "activity:13X/CarbonDioxide"} <= set(y.columns)
    assert y["activity:13X/CarbonDioxide"].iloc[0] < 1.0
    assert len(life.epoch_table) == len(life.epochs)


def test_options_and_errors():
    with pytest.raises(ValueError):
        _deck().run_lifetime("sometimes")
    with pytest.raises(ValueError):
        _deck().run_lifetime(integrator="rk45")
    sim = _deck()
    sim["cost.plant_life_years"] = 0
    life = sim.run_lifetime()
    assert life.status == "failed" and not life.ok
    # Cancel from the progress callback.
    life = _deck().run_lifetime(progress=lambda p: False)
    assert life.status == "cancelled"


def test_no_mechanisms_is_one_solve():
    life = _deck(mechanism=False).run_lifetime()
    assert life.ok
    assert life.stats["css_solves"] == 1
    assert life.targets == [] and life.replacements == []
    assert math.isnan(life.kpis["mean_capacity_at_replacement"])


def test_cli(tmp_path):
    deck = skarstrom.examples.Perez2019_A.copy_to(str(tmp_path / "deck.json"))
    out_file = tmp_path / "life.json"
    out = subprocess.run([sys.executable, "-m", "skarstrom", "lifetime", deck, "--set", "cycle.number_of_cycles=1",
                          "--set", "cost.plant_life_years=2", "--out", str(out_file), "--json", "-q"],
                         capture_output=True, text=True, check=True)
    summary = json.loads(out.stdout)
    assert summary["status"] == "completed"
    assert summary["settings"]["plant_life_years"] == 2
    assert summary["yearly"]["years"] == [1, 2]
    full = json.loads(out_file.read_text())["lifetime"]
    assert len(full["epochs"]) == 4
    text = subprocess.run([sys.executable, "-m", "skarstrom", "lifetime", deck, "--set", "cycle.number_of_cycles=1",
                           "--replacement", "none", "-q"], capture_output=True, text=True, check=True).stdout
    assert "completed" in text and "rule none" in text
