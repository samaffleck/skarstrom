"""Lifetime cost on the Python side: the yearly cost columns and the levelised cost KPIs of
Simulation.run_lifetime() and `skarstrom lifetime` (the engine tests,
core/test/unit/test_lifetime_cost.cpp, check the formulas)."""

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
    sim["cost.plant_life_years"] = 2
    sim["cost.adsorbent_replacement_years"] = 0.6
    sim["lifetime.max_activity_change"] = 0.2
    sim["lifetime.max_epoch_years"] = 1
    sim["cycle.number_of_cycles"] = 1
    return sim


def test_cost_kpis_and_yearly_columns():
    life = _deck().run_lifetime()
    assert life.ok, life.message
    c = life.components[0]
    for k in ("cost_per_kg_life", "cost_per_kg_life_undiscounted", f"{c}.cost_per_kg_life",
              f"{c}.cost_per_kg_life_undiscounted"):
        assert k in life.kpis
    y = life.as_dict()["lifetime"]["yearly"]
    assert len(y["cost"][c]) == len(y["years"]) == 2
    cum = y["cost_per_kg_cumulative"][c]
    cum_u = y["cost_per_kg_cumulative_undiscounted"][c]
    if life.kpis["product_kg"] > 0:
        assert cum[-1] == pytest.approx(life.kpis["cost_per_kg_life"])
        assert cum_u[-1] == pytest.approx(life.kpis["cost_per_kg_life_undiscounted"])
    else:
        assert math.isnan(life.kpis["cost_per_kg_life"])
    # The fills of the replacements (t = 0.6, 1.2, 1.8: years 1, 2, 2) are in the yearly cost.
    assert y["replacements"] == [1, 2]


def test_yearly_table_has_the_cost_columns():
    pytest.importorskip("pandas")
    life = _deck().run_lifetime()
    table = life.yearly
    c = life.components[0]
    assert {"cost", "cost_per_kg_cumulative", "cost_per_kg_cumulative_undiscounted", f"{c}.cost"} <= set(table.columns)
    assert (table["cost"] > 0).all()


def test_manifest_flags_the_lifetime_kpis():
    rows = {k["key"]: k for k in skarstrom.kpi_manifest()}
    for key in ("cost_per_kg_life", "cost_per_kg_life_undiscounted"):
        assert rows[key]["lifetime"] is True
        assert rows[key]["better"] == "lower"
    assert rows["purity"]["lifetime"] is False
    # Not a per-cycle KPI: kpis.csv and the run table leave them out.
    from skarstrom import cli
    assert "cost_per_kg_life" not in [f for f, _ in cli.KPI_CSV_FIELDS]


def test_cli_reports_the_lifetime_cost(tmp_path):
    deck = skarstrom.examples.Perez2019_A.copy_to(str(tmp_path / "deck.json"))
    args = [sys.executable, "-m", "skarstrom", "lifetime", deck, "--set", "cycle.number_of_cycles=1",
            "--set", "cost.plant_life_years=2"]
    summary = json.loads(subprocess.run(args + ["--json", "-q"], capture_output=True, text=True, check=True).stdout)
    assert "cost_per_kg_life" in summary["kpis"] and "cost_per_kg_life_undiscounted" in summary["kpis"]
    assert set(summary["yearly"]) >= {"cost", "cost_per_kg_cumulative", "cost_per_kg_cumulative_undiscounted"}
    text = subprocess.run(args + ["-q"], capture_output=True, text=True, check=True).stdout
    assert "cost_per_kg_life" in text
