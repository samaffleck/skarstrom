"""Plant-size KPIs: the trains, vessels and bed volume of a plant of the simulated column."""
import csv
import math

import pytest

import skarstrom as sk
from skarstrom import cli
from skarstrom import optimisation as opt
from skarstrom import ureg as u

from test_build import assert_same_deck

KEYS = cli.KPI_PLANT_KEYS


def _deck(**plant):
    sim = sk.examples.Perez2019_A.load()
    for layer in sim.layers:
        layer.cells = 8
    for name, value in plant.items():
        setattr(sim.kpi_settings.plant, name, value)
    return sim


def _last(sim):
    return next(k for k in sim.kpis(cycle=-1) if k.component == "CarbonDioxide")


def test_kpis_of_a_run():
    sim = _deck(feed_flow=2 * u.kmol / u.s, max_diameter=3.0)
    assert sim["kpi.plant.feed_flow"] == pytest.approx(2000)
    assert sim.run(cycles=1).ok
    k = _last(sim)
    assert k.plant_kpis and set(KEYS) <= set(k.as_dict()) and set(KEYS) <= set(sk.sensitivity.kpi_names())
    derived = {e["key"]: e["value"] for e in sim.deck_view()["bed"]["derived"]}
    length = sum(layer.length for layer in sim.layers)
    assert k.plant_trains_installed == math.ceil(k.plant_trains)
    assert k.plant_vessels == k.plant_trains_installed * sim["cost.vessel_count"]
    assert k.plant_footprint == pytest.approx(k.plant_vessels * math.pi * 9 / 4)
    assert k.plant_bed_volume == pytest.approx(k.plant_footprint * length)
    assert k.plant_adsorbent_mass / k.plant_bed_volume == pytest.approx(derived["adsorbent_mass"] / derived["bed_volume"])
    assert k.plant_inert_mass == 0
    # The logged run again, with other inputs: no new simulation is necessary.
    sim.kpi_settings.plant.beds_per_train = 4
    assert _last(sim).plant_trains == pytest.approx(k.plant_trains * sim["cost.vessel_count"] / 4)
    assert_same_deck(sim, sk.Simulation.from_json(sim.to_json()))
    ns = {}
    exec(compile(sk.to_script(sim), "<plant>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])


def test_a_tapered_bed_keeps_its_shape():
    def run(shape, **values):
        sim = _deck(feed_flow=2000, max_diameter=3.0)
        sim.bed.set_shape(shape, **values)
        assert sim.run(cycles=1).ok
        return _last(sim)

    straight = run("cylinder", diameter=0.04)
    same = run("tapered", bottom_diameter=0.04, top_diameter=0.04)
    assert same.plant_trains == pytest.approx(straight.plant_trains, rel=1e-6)
    cone = run("tapered", bottom_diameter=0.04, top_diameter=0.03)
    # The larger end has the vessel diameter; the volume is that of the cone.
    share = (1 + 0.75 + 0.75**2) / 3
    assert cone.plant_bed_volume / cone.plant_vessels == pytest.approx(
        share * straight.plant_bed_volume / straight.plant_vessels, rel=1e-6)


def test_trains_as_an_optimiser_objective():
    sim = _deck(feed_flow=2000, max_diameter=3.0)
    step = next(s for s in sim.steps if s.name == "Feed") if "Feed" in [s.name for s in sim.steps] else sim.steps[0]
    path = step.path("time")
    t = step.time
    r = opt.optimise(sim, {path: (0.5 * t, t)}, objectives=[opt.minimise("CarbonDioxide", "plant_trains")],
                     constraints=[opt.at_most("CarbonDioxide", "plant_vessel_diameter", 3.5)],
                     evaluations=4, init_samples=3, cycles=1, warm_start=False, rerun_cold=False)
    values = [e["kpis"]["CarbonDioxide"]["plant_trains"] for e in r.evaluations]
    assert all(math.isfinite(v) and v > 0 for v in values) and max(values) > min(values)
    assert r.cost == pytest.approx(min(values))
    assert {m["key"] for m in opt.problem_manifest()["metrics"]} >= set(KEYS)


def test_lists_do_not_change_without_the_inputs(tmp_path, capsys):
    heads = {}
    for name, extra in (("without", []), ("with", ["--set", "kpi.plant.feed_flow=2000", "--set",
                                                   "kpi.plant.min_length_to_diameter=2"])):
        out = tmp_path / name
        assert cli.main(["run", str(sk.examples.Perez2019_A.path), "--cycles", "1", "--csv", str(out), *extra]) == 0
        assert ("plant trains" in capsys.readouterr().out) == (name == "with")
        with open(out / "kpis.csv") as f:
            heads[name] = next(csv.reader(f))
    assert [h for h in heads["with"] if h not in heads["without"]] == [
        h for key, h in cli.KPI_CSV_FIELDS if key in KEYS]
    sim = _deck()
    assert '"plant"' not in sim.to_json()
    assert sim.run(cycles=1).ok
    k = _last(sim)
    assert not k.plant_kpis and math.isnan(k.plant_trains)
    assert not [key for key in k.as_dict() if key.startswith("plant_")]
