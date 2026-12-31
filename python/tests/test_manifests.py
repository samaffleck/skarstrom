"""The deck view, its schema and the display manifests (adsim/objects/deck_view.h, manifests.h)."""

import json
import math
import os

import pytest

import skarstrom as sk
from skarstrom import cli


def _values(node):
    """Every registry value in a view (objects with path, kind and unit)."""
    if isinstance(node, dict):
        if {"path", "kind", "unit"} <= set(node):
            yield node
            return
        for v in node.values():
            yield from _values(v)
    elif isinstance(node, list):
        for v in node:
            yield from _values(v)


def test_deck_view_lists_every_registry_value_once():
    sim = sk.examples.Perez2019_A.load()
    view = sim.deck_view()
    assert view["view_version"] >= 1
    paths = [v["path"] for v in _values(view)]
    assert len(paths) == len(set(paths))
    assert set(paths) == {p.path for p in sim.parameters()}
    assert view["other"]["values"] == []
    assert view["steps"] and view["layers"] and view["adsorbents"]
    assert {c["name"] for c in view["components"]} == set(sim._sim.components)


def test_deck_view_set_back_by_path_leaves_the_deck_unchanged():
    sim = sk.examples.Perez2019_A.load()
    for v in _values(sim.deck_view()):
        if v["kind"] in ("expression", "string"):
            sim.set(v["path"], v["text"])
        elif v["kind"] == "boolean":
            sim.set(v["path"], 1.0 if v["value"] else 0.0)
        elif isinstance(v["value"], (int, float)):
            sim.set(v["path"], v["value"])
    after = sim.deck_view()
    fresh = sk.examples.Perez2019_A.load().deck_view()
    assert [(v["path"], v["text"]) for v in _values(after)] == [(v["path"], v["text"]) for v in _values(fresh)]


def test_deck_view_schema_names_the_kinds():
    schema = sk.deck_view_schema()
    assert schema["title"] == "DeckView"
    iso = schema["definitions"]["AdsorbentComponent"]["properties"]["isotherm"]["enum"]
    assert set(sk.build_kinds()["isotherm"]) <= set(iso)


def test_kpi_manifest_matches_kpi_records():
    kpis = sk.kpi_manifest()
    scalar = [k["key"] for k in kpis if not k["per_step"] and not k["diagnostic"] and not k["reaction"]
              and not k["lifetime"]]
    reaction = ["conversion", "selectivity", "reaction_yield", "space_time_yield", "peak_temperature"]
    assert scalar + reaction == list(sk.sensitivity.kpi_names())
    # Reported KPIs first, then the diagnostics.
    flags = [k["diagnostic"] for k in kpis]
    assert flags == sorted(flags)
    record_fields = {f for f in dir(sk.KPIRecord) if not f.startswith("_")}
    for k in kpis:
        assert k["lifetime"] or k["key"] in record_fields, k["key"]
        assert sk.check_unit(k["unit"])["ok"], k["unit"]
    # The CLI's columns come from the manifest; kpis.csv keeps its headers.
    assert [f for f, _ in cli.KPI_CSV_FIELDS] == scalar
    assert ("purity", "purity [mol/mol]") in cli.KPI_FIELDS
    assert "energy_consumption" not in [f for f, _ in cli.KPI_FIELDS]


def test_kpi_manifest_says_which_direction_is_better():
    better = {k["key"]: k["better"] for k in sk.kpi_manifest()}
    assert set(better.values()) <= {"higher", "lower", "none"}
    assert better["purity"] == better["recovery"] == better["productivity_mass"] == "higher"
    assert better["energy_consumption"] == better["electrical_energy"] == "lower"
    assert all(better[name] != "none" for name in sk.sensitivity.kpi_names())


def test_check_unit():
    ok = sk.check_unit("kPa", "pressure")
    assert ok["ok"] and ok["category"] == "pressure" and math.isclose(ok["factor"], 1000.0)
    assert not sk.check_unit("bar", "time")["ok"]
    bad = sk.check_unit("blargs")
    assert not bad["ok"] and bad["message"]
    units = sk.unit_manifest()
    for cat in units["categories"]:
        for u in cat["units"]:
            assert sk.check_unit(u["symbol"], cat["key"])["ok"], u["symbol"]
            assert u["display"] == sk.unit_display(u["symbol"])
    extra = {c["key"]: c for c in units["categories"] if not c["variable_category"]}
    assert {"inverse_pressure", "henry_coefficient", "molar_volume", "ldf2_rate_constant",
            "molar_heat_capacity", "power", "productivity_mass", "productivity_volume"} <= set(extra)
    assert extra["molar_volume"]["si_display"] == "m\u00b3/mol"
    assert sk.check_unit("1/bar")["category"] == "inverse_pressure"
    assert sk.unit_display("W/(m2-K)") == "W/(m\u00b2\u00b7K)"


def test_warning_and_component_manifests():
    warnings = {w["key"]: w for w in sk.warning_manifest()}
    assert warnings["channel_reynolds"]["setting"] == "settings.warn_channel_reynolds"
    assert warnings["energy_balance"]["setting"] == "settings.warn_energy_balance"
    assert warnings["energy_balance"]["code"] == "ENERGY_BALANCE"
    assert warnings["end_pressure_not_reached"]["setting"] == "settings.warn_end_pressure_not_reached"
    assert warnings["end_pressure_not_reached"]["code"] == "END_PRESSURE_NOT_REACHED"
    sim = sk.Simulation.new(title="t")
    for w in warnings.values():
        if w["setting"]:
            assert sim.get(w["setting"]) in (0.0, 1.0)
    manifest = sk.component_manifest()
    assert "NASA" in manifest["cp_reference"]
    comps = {c["name"]: c for c in manifest["components"]}
    for c in comps.values():
        assert bool(c["cp_species"]) == c["ideal_gas_heat_capacity"], c["name"]
    assert comps["CarbonDioxide"]["formula"] == "CO2"
    assert comps["Nitrogen"]["molar_mass"] == pytest.approx(0.028013, rel=1e-3)


def test_example_manifest_covers_the_bundled_decks():
    rows = sk.example_manifest()
    assert {r["name"] for r in rows} == {e.name for e in sk.examples.ALL}
    perez = next(r for r in rows if r["name"] == "Perez2019_A")
    assert perez["family"] == "Perez (2019)" and perez["family_key"] == "Perez2019"
    assert perez["application"] == "CO2 capture"
    assert perez["title"] == "CO2 capture 4-step VSA (Perez, 2019)"
    assert perez["summary"] and perez["hidden"] is False
    assert next(r for r in rows if r["name"] == "Illustrative_TSA_13X")["hidden"] is True


def test_example_variants_repeat_the_process_of_their_main_deck():
    rows = {r["name"]: r for r in sk.example_manifest()}
    variants = {n: r["variant_of"] for n, r in rows.items() if r["variant_of"]}
    assert variants["Ward2022_Q50ccm"] == "Ward2022_Q100ccm"
    assert rows["Ward2022_Q100ccm"]["variant_of"] == ""

    def process(name):
        with open(sk.examples.get(name).path, encoding="utf-8") as f:
            deck = json.load(f)
        solids = [(a["name"], a["isotherm"]) for a in deck["adsorbents"]]
        steps = [s["name"] for s in deck["cycle"]["steps"]]
        # From the source lines: the fluid also lists components that the run does not feed.
        feed = {c for line in deck["cycle"]["lines"] for c, y in line.get("y", {}).items() if y}
        return solids, steps, feed, deck["bed"]["shape"], len(deck["cycle"].get("connections", []))

    for name, main in variants.items():
        a, b = process(name), process(main)
        # A subset: the pure CO2 run (Nguyen2022_Fig4_100pct) feeds no helium.
        assert a[:2] == b[:2] and a[3:] == b[3:] and a[2] <= b[2], f"{name} vs {main}"


def test_kpi_manifest_covers_every_emitted_kpi_field():
    sim = sk.examples.Perez2019_A.load()
    sim.run(cycles=1)
    record = sim.kpis(cycle=-1)
    record = record[0] if isinstance(record, (list, tuple)) else record
    # The record's metadata (the net removal's unset factors and excluded terms are lists, not KPIs).
    emitted = set(record.as_dict()) - {"cycle", "component", "valid", "emissions_missing", "emissions_excluded"}
    assert emitted <= {k["key"] for k in sk.kpi_manifest()}


def test_manifests_are_not_empty():
    assert sk.kpi_manifest()
    assert sk.warning_manifest()
    assert sk.component_manifest()["components"]
    assert sk.example_manifest()
    units = sk.unit_manifest()
    assert units["categories"]
    # Every category lists suggested units except "custom" (any unit text the parser accepts).
    assert all(c["units"] for c in units["categories"] if c["key"] != "custom")


def test_every_warning_has_a_registry_switch():
    sim = sk.Simulation.new(title="t")
    registry = {p.path for p in sim.parameters()}
    switches = {p for p in registry if p.startswith("settings.warn_")}
    seen = set()
    for w in sk.warning_manifest():
        assert w["phase"] in ("start", "end"), w["key"]
        assert w["message"] and w["label"], w["key"]
        if w["setting"] is None:  # a warning without a switch is always on
            assert w["default_on"], w["key"]
            continue
        assert w["setting"] == f"settings.warn_{w['key']}", w["key"]
        assert w["setting"] in registry, w["key"]
        assert sim.get(w["setting"]) == (1.0 if w["default_on"] else 0.0), w["key"]
        seen.add(w["setting"])
    # No switch exists without a manifest entry.
    assert switches == seen


def test_every_example_file_in_the_manifest_exists():
    rows = sk.example_manifest()
    assert len({r["name"] for r in rows}) == len(rows)
    for r in rows:
        assert r["file"] == r["name"] + ".json"
        assert sk.examples.get(r["name"]).path.endswith(r["file"])
        assert os.path.isfile(sk.examples.get(r["name"]).path), r["file"]
        assert r["title"] and r["family"] and r["family_key"] and r["application"], r["name"]


def test_example_titles_name_the_process_and_the_source():
    # "<process>, <adsorbent>, <case> (<author>, <year>)": menus show the titles.
    rows = sk.example_manifest()
    assert len({r["title"] for r in rows}) == len(rows)
    for r in rows:
        source = r["title"].rpartition(" (")[2]
        if r["family_key"] == "Illustrative":
            assert source == "illustrative)", r["name"]
        elif r["family"] != "Other":  # a template without a source
            author, year = r["family"][:-1].split(" (")
            assert source == f"{author.replace('á', 'a').replace('ñ', 'n')}, {year})", r["name"]


def test_component_aliases_come_from_the_component_manifest():
    comps = {c["name"]: c for c in sk.component_manifest()["components"]}
    aliases = sk.component_aliases()
    assert aliases["CO2"] == "CarbonDioxide" and aliases["N2"] == "Nitrogen"
    for formula in ("CO2", "N2", "O2", "H2", "CH4", "He", "Ar", "H2O", "CO", "C2H6", "C2H4",
                    "C3H8", "C3H6", "H2S", "SO2", "NH3", "Kr", "Xe", "Ne"):
        assert aliases[formula] in comps, formula
    for alias, name in aliases.items():
        assert name in comps, alias
    # The typed objects resolve a formula through the same table.
    sim = sk.examples.Perez2019_A.load()
    assert sim.lines[0].y["CO2"] == sim.lines[0].y["CarbonDioxide"]


def test_python_keeps_no_copy_of_the_manifests():
    # The CLI's KPI columns and the sensitivity outputs are the manifest's, in its order.
    scalar = [k["key"] for k in sk.kpi_manifest() if not k["per_step"] and not k["diagnostic"] and not k["reaction"]
              and not k["lifetime"]]
    assert [f for f, _ in cli.KPI_CSV_FIELDS] == scalar
    from skarstrom import model
    assert not hasattr(model, "_COMPONENT_ALIASES")
