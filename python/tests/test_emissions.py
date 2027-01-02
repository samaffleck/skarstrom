"""Emissions and net CO2 removal on the Python side: the emissions.* factors, the per-cycle net
removal KPIs of sim.kpis(), the lifetime net removal of Simulation.run_lifetime() and the CLI (the
engine tests, core/test/unit/test_emissions.cpp, check the formulas)."""

import json
import math
import subprocess
import sys

import pytest

import skarstrom


def _ran():
    sim = skarstrom.examples.Perez2019_A.load()
    sim.run(cycles=2)
    return sim


def _set_zero(sim):
    for p in sim.parameters(search="emissions."):
        if p.path.startswith("emissions."):
            sim[p.path] = 0.0


def test_factors_are_unset_registry_values():
    sim = skarstrom.examples.Perez2019_A.load()
    paths = {p.path: p for p in sim.parameters(search="emissions.")}
    for key in ("electricity", "heat", "cooling", "construction", "transport_storage"):
        p = paths[f"emissions.{key}"]
        assert math.isnan(p.value)
        assert p.category == "emissions"
    ads = [p for p in paths if p.startswith("emissions.adsorbent[")]
    assert len(ads) == len(sim.adsorbents)
    # The typed group and a quantity in another unit.
    sim.emissions.electricity = 0.25
    assert sim.get("emissions.electricity") == pytest.approx(0.25)
    sim["emissions.heat"] = "100 [kg/MWh]"
    assert sim.emissions.heat == pytest.approx(0.1)
    assert math.isnan(sim.emissions.cooling)


def test_deck_round_trip_writes_only_set_factors(tmp_path):
    sim = skarstrom.examples.Perez2019_A.load()
    sim.save(str(tmp_path / "plain.json"))
    assert "emissions" not in json.loads((tmp_path / "plain.json").read_text())
    sim["emissions.cooling"] = 0.0
    sim["emissions.construction"] = 1000.0
    sim.save(str(tmp_path / "set.json"))
    saved = json.loads((tmp_path / "set.json").read_text())["emissions"]
    assert saved == {"cooling": "0", "construction": "1000"}
    back = skarstrom.Simulation(str(tmp_path / "set.json"))
    assert back.get("emissions.cooling") == 0.0
    assert back.get("emissions.construction") == 1000.0
    assert math.isnan(back.get("emissions.electricity"))


def test_zero_factors_give_the_capture():
    sim = _ran()
    _set_zero(sim)
    k = next(r for r in sim.kpis(cycle=-1) if r.component == "CarbonDioxide")
    assert k.net_removal_efficiency == 1.0
    assert k.ncrc > 0
    assert k.emissions_missing == []
    d = k.as_dict()
    assert d["net_removal_efficiency"] == 1.0 and "ncrc" in d and d["emissions_excluded"] == []


def test_unset_factors_are_named():
    # Haghpanah 2013's vacuum pump uses electricity: without its factor the net KPIs are undefined.
    sim = skarstrom.examples.Haghpanah2013_Fig5Benchmark.load()
    sim.run(cycles=1)
    k = next(r for r in sim.kpis(cycle=-1) if r.component == "CarbonDioxide")
    assert k.energy_consumption > 0
    assert math.isnan(k.net_removal_efficiency) and math.isnan(k.ncrc)
    assert k.emissions_missing == ["electricity"]
    assert k.emissions_excluded == ["construction", "transport_storage"]
    sim.emissions.electricity = 0.2
    k = next(r for r in sim.kpis(cycle=-1) if r.component == "CarbonDioxide")
    assert k.net_removal_efficiency == pytest.approx(1 - 0.2 * k.energy_consumption / 3.6e6, rel=1e-12)
    assert k.ncrc > 0


def test_a_process_with_no_energy_needs_no_factor():
    # Perez 2019 A draws no electricity or heat and prices no sorbent: nothing is required.
    sim = _ran()
    k = next(r for r in sim.kpis(cycle=-1) if r.component == "CarbonDioxide")
    assert k.emissions_missing == []
    assert k.net_removal_efficiency == 1.0


def test_net_kpis_in_manifest_and_csv():
    rows = {k["key"]: k for k in skarstrom.kpi_manifest()}
    for key in ("net_removal_efficiency", "net_removal_rate", "ncrc"):
        assert rows[key]["lifetime"] is False
    for key in ("net_removed_kg_life", "net_removal_efficiency_life", "ncrc_life", "ncrc_life_undiscounted"):
        assert rows[key]["lifetime"] is True
    assert rows["ncrc"]["better"] == "lower"
    from skarstrom import cli
    keys = [f for f, _ in cli.KPI_CSV_FIELDS]
    keys = [key for key in keys if key not in cli.KPI_DRYING_KEYS + cli.KPI_PLANT_KEYS]
    assert keys[-3:] == ["net_removal_efficiency", "net_removal_rate", "ncrc"]
    assert "ncrc_life" not in keys
    from skarstrom import sensitivity as sa
    assert "ncrc" in sa.kpi_names()


def test_lifetime_net_removal():
    sim = skarstrom.examples.Perez2019_A.load()
    sim["cost.plant_life_years"] = 2
    sim["cycle.number_of_cycles"] = 1
    _set_zero(sim)
    life = sim.run_lifetime()
    assert life.ok, life.message
    assert life.kpis["ncrc_life"] == pytest.approx(life.kpis["cost_per_kg_life"], rel=1e-12)
    assert life.kpis["net_removal_efficiency_life"] == pytest.approx(1.0, rel=1e-12)
    assert life.emissions["excluded"] == []
    y = life.as_dict()["lifetime"]["yearly"]
    assert {"net_removal_kg", "ncrc_cumulative", "ncrc_cumulative_undiscounted", "cooling_J"} <= set(y)
    pytest.importorskip("pandas")
    assert {"net_removal_kg", "ncrc_cumulative", "CarbonDioxide.ncrc_cumulative"} <= set(life.yearly.columns)


def test_cli_lifetime_reports_net_removal(tmp_path):
    deck = skarstrom.examples.Perez2019_A.copy_to(str(tmp_path / "deck.json"))
    args = [sys.executable, "-m", "skarstrom", "lifetime", deck, "--set", "cycle.number_of_cycles=1",
            "--set", "cost.plant_life_years=2", "--set", "emissions.electricity=0.2"]
    summary = json.loads(subprocess.run(args + ["--json", "-q"], capture_output=True, text=True, check=True).stdout)
    assert "ncrc_life" in summary["kpis"]
    assert set(summary["emissions"]) >= {"missing", "reason", "excluded", "year0_kg"}
    text = subprocess.run(args + ["-q"], capture_output=True, text=True, check=True).stdout
    assert "net_removed_kg_life" in text and "excluded boundary term" in text
