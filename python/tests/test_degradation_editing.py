"""Editing the sorbent degradation block from Python: ``sim.edit`` degradation operations, the registry
paths ``adsorbent[A].degradation[M].*`` and ``adsorbent[A].degradation.initial_activity[T]``, the deck
view's ``degradation`` node, ``build_kinds``, ``to_script`` and a run whose capacity follows the
initial activity."""

import numpy as np
import pytest

import skarstrom as sk
from deck_compare import text_value

CO2, N2, O2 = "CarbonDioxide", "Nitrogen", "Oxygen"
A_TEXT = "1364.97 / (0.21 * 1.01325)"  # 1/(s bar), Snackers et al. 2026


def _deck(cells=None):
    sim = sk.examples.Perez2019_A.load()
    if cells:
        sim["layer[1].cells"] = cells
    sim.add_component(O2)
    return sim


def _oxidative(sim):
    ads = sim.adsorbents["13X"]
    m = sim.edit.add_degradation(ads, "Oxidative", target=CO2, kind="power_law")
    sim.edit.set_degradation_order(ads, m, O2, 1)
    sim[f"adsorbent[{ads.id}].degradation[{m}].rate.pre_exp_factor"] = A_TEXT
    sim["adsorbent[13X].degradation[Oxidative].rate.activation_energy"] = 61.5e3
    return ads, m


def _degradation_values(sim):
    # A plain number compares by its value: a save writes its shortest form.
    return {p.path: text_value(sim.get_text(p.path)) for p in sim.parameters() if p.category == "degradation"}


def test_registry_paths_values_and_tunable():
    sim = _deck()
    ads, m = _oxidative(sim)
    sim.edit.set_initial_activity(ads, CO2, 0.9)
    head = f"adsorbent[{ads.id}].degradation[{m}]."
    assert sim.get(head + "rate.pre_exp_factor") == pytest.approx(6414.860244615982)
    assert sim.get_text(head + "rate.pre_exp_factor") == A_TEXT
    assert sim.get(head + "rate.order[Oxygen]") == 1.0
    assert sim.get(head + "activity_order") == 1.0
    assert sim.get(f"adsorbent[{ads.id}].degradation.initial_activity[CarbonDioxide]") == 0.9
    # The alias by names resolves to the same entry.
    assert sim.get("adsorbent[13X].degradation[Oxidative].rate.activation_energy") == 61.5e3

    sim[head + "rate.pre_exp_factor"] = 6414.86
    tunable = {p.path for p in sim.parameters(tunable_only=True) if p.category == "degradation"}
    assert tunable == {head + "rate.pre_exp_factor", head + "rate.activation_energy"}
    a = next(p for p in sim.parameters() if p.path == head + "rate.pre_exp_factor")
    assert a.unit == "1/(s-bar^1)"

    # Set through the value API, with units and expressions.
    sim.set(head + "rate.activation_energy", 60, unit="kJ/mol")
    assert sim.get(head + "rate.activation_energy") == pytest.approx(60e3)
    sim[f"adsorbent[{ads.id}].degradation.initial_activity[CarbonDioxide]"] = "0.5 + 0.25"
    assert sim.get(f"adsorbent[{ads.id}].degradation.initial_activity[CarbonDioxide]") == pytest.approx(0.75)
    sim[head + "basis"] = "concentration"
    assert sim.edit.degradation_mechanisms(ads)[0]["basis"] == "concentration"


def test_registry_round_trips_through_a_save(tmp_path):
    sim = _deck()
    ads, _ = _oxidative(sim)
    sim.edit.set_initial_activity(ads, "*", 0.95)
    before = _degradation_values(sim)
    assert len(before) == 6
    path = tmp_path / "deck.json"
    sim.save(str(path))
    again = sk.Simulation(str(path))
    assert _degradation_values(again) == before


def test_edit_operations_and_refusals():
    sim = _deck()
    ads = sim.adsorbents["13X"]
    a = sim.edit.add_degradation(ads)
    b = sim.edit.add_degradation(ads, "Mechanism 1", target="CO2")  # a formula resolves to the component
    mechs = sim.edit.degradation_mechanisms(ads)
    assert [m["id"] for m in mechs] == [a, b] == [1, 2]
    assert mechs[0]["name"] == "Mechanism 1" and mechs[1]["name"] != "Mechanism 1"
    assert mechs[1]["target"] == CO2 and mechs[0]["target"] == "*"
    assert mechs[0]["kind"] == "power_law"

    sim.edit.rename_degradation(ads, b, "Thermal")
    with pytest.raises(ValueError, match="already has a degradation mechanism named 'Thermal'"):
        sim.edit.rename_degradation(ads, a, "Thermal")
    sim.edit.set_degradation_target(ads, "Thermal", N2)
    with pytest.raises(KeyError, match="no 'Water'"):
        sim.edit.set_degradation_target(ads, "Thermal", "Water")
    with pytest.raises(ValueError, match="cannot describe degradation"):
        sim.edit.set_degradation_kind(ads, "Thermal", "reversible_power_law")
    with pytest.raises(ValueError, match="unknown degradation rate kind 'arrhenius'"):
        sim.edit.add_degradation(ads, "X", kind="arrhenius")
    with pytest.raises(ValueError, match=r"\(0, 1\]"):
        sim.edit.set_initial_activity(ads, CO2, 1.5)
    with pytest.raises(KeyError, match="no degradation mechanism 'Nope'"):
        sim.edit.remove_degradation(ads, "Nope")

    # LHHW structure, then the kind switch keeps the shared values.
    sim.edit.set_degradation_kind(ads, "Thermal", "lhhw")
    sim.edit.set_degradation_order(ads, "Thermal", O2, 1)
    k = sim.edit.add_degradation_denominator(ads, "Thermal")
    j = sim.edit.add_degradation_adsorption_term(ads, "Thermal", k)
    assert (k, j) == (2, 1)
    head = f"adsorbent[{ads.id}].degradation[{b}]."
    sim[head + "rate.denominator[2].adsorption[1].exponent[Oxygen]"] = 1
    sim[head + "rate.activation_energy"] = 50e3
    sim.edit.remove_degradation_adsorption_term(ads, "Thermal", 2, 1)
    sim.edit.remove_degradation_denominator(ads, "Thermal", 2)
    with pytest.raises(ValueError, match="keeps at least one denominator"):
        sim.edit.remove_degradation_denominator(ads, "Thermal", 1)
    sim.edit.set_degradation_kind(ads, "Thermal", "power_law")
    assert sim.get(head + "rate.activation_energy") == 50e3
    assert sim.get(head + "rate.order[Oxygen]") == 1
    sim.edit.remove_degradation_order(ads, "Thermal", O2)
    with pytest.raises(KeyError):
        sim.get(head + "rate.order[Oxygen]")

    sim.edit.set_degradation_kind(ads, "Thermal", "expression")
    sim[head + "rate.expression"] = "1e-6 * y_Oxygen"
    with pytest.raises(ValueError, match="has no orders"):
        sim.edit.set_degradation_order(ads, "Thermal", O2, 1)

    sim.edit.remove_degradation(ads, a)
    sim.edit.remove_degradation(ads, "Thermal")
    assert sim.edit.degradation_mechanisms(ads) == []


def test_remove_component_cascade():
    sim = _deck()
    ads, m = _oxidative(sim)
    sim.edit.add_degradation(ads, "On O2", target=O2)
    sim.edit.set_initial_activity(ads, O2, 0.5)
    sim.edit.set_initial_activity(ads, CO2, 0.9)
    sim.remove_component(O2)
    mechs = sim.edit.degradation_mechanisms(ads)
    assert [x["name"] for x in mechs] == ["Oxidative"]
    paths = set(_degradation_values(sim))
    assert not any("Oxygen" in p for p in paths)
    assert f"adsorbent[{ads.id}].degradation.initial_activity[CarbonDioxide]" in paths


def test_deck_view_node_and_unchanged_decks():
    sim = _deck()
    plain = sim.deck_view()
    assert "degradation" not in plain["adsorbents"][0]
    ads, m = _oxidative(sim)
    sim.edit.set_initial_activity(ads, CO2, 0.9)
    block = sim.deck_view()["adsorbents"][0]["degradation"]
    (mech,) = block["mechanisms"]
    assert {k: mech[k] for k in ("id", "name", "target", "kind", "basis")} == {
        "id": m, "name": "Oxidative", "target": CO2, "kind": "power_law", "basis": "partial_pressure"}
    assert mech["denominators"] == []
    assert {v["path"].rsplit(".degradation[", 1)[1].split("].", 1)[1] for v in mech["values"]} == {
        "basis", "activity_order", "rate.pre_exp_factor", "rate.activation_energy", "rate.order[Oxygen]"}
    assert [v["path"] for v in block["initial_activity"]] == [
        f"adsorbent[{ads.id}].degradation.initial_activity[CarbonDioxide]"]
    schema = sk.deck_view_schema()
    assert schema["definitions"]["DegradationMechanism"]["properties"]["kind"]["enum"] == [
        "power_law", "lhhw", "expression"]

    sim.edit.remove_degradation(ads, m)
    sim.edit.remove_initial_activity(ads, CO2)
    assert sim.deck_view() == plain


def test_build_kinds_lists_degradation_rates():
    kinds = sk.build_kinds()
    assert kinds["degradation_rate"] == ["power_law", "lhhw", "expression"]
    assert set(kinds["degradation_rate"]) <= set(kinds["reaction_rate"])


def test_to_script_writes_the_block():
    sim = _deck()
    ads, m = _oxidative(sim)
    lhhw = sim.edit.add_degradation(ads, "Site", kind="lhhw")
    sim.edit.add_degradation_adsorption_term(ads, lhhw, 1)
    sim[f"adsorbent[{ads.id}].degradation[{lhhw}].rate.denominator[1].adsorption[1].exponent[Oxygen]"] = 0.5
    sim.edit.set_initial_activity(ads, CO2, 0.9)
    src = sk.to_script(sim)
    assert "edit.add_degradation(" in src
    ns = {}
    exec(compile(src, "<script>", "exec"), ns)
    rebuilt = ns["sim"]

    def by_alias(s):
        return {p.alias: s.get_text(p.path) for p in s.parameters() if p.category == "degradation"}

    assert by_alias(rebuilt) == by_alias(sim)


def test_initial_activity_lowers_the_capacity():
    def peak_loading(activity):
        sim = _deck(cells=10)
        if activity is not None:
            sim.edit.set_initial_activity("13X", CO2, activity)
        result = sim.run(cycles=1)
        assert result.ok, result.message
        series = sim.series("adsorbed_concentration", CO2, z=0.01, cycle=-1)
        return float(np.max(series.values))

    fresh = peak_loading(None)
    aged = peak_loading(0.5)
    assert aged < 0.75 * fresh
    # A mechanism alone does not change a run: the activity is constant within it.
    assert peak_loading(1.0) == pytest.approx(fresh, rel=1e-9)


def test_adsorbent_methods():
    sim = _deck()
    ads = sim.adsorbents["13X"]
    m = ads.add_degradation("Oxidative", target=CO2, kind="power_law", pre_exp_factor=A_TEXT,
                            activation_energy=61.5 * sk.ureg.kJ / sk.ureg.mol, orders={"O2": 1})
    head = f"adsorbent[{ads.id}].degradation[{m}]."
    assert sim.get_text(head + "rate.pre_exp_factor") == A_TEXT
    assert sim.get(head + "rate.activation_energy") == pytest.approx(61.5e3)
    assert sim.get(head + "rate.order[Oxygen]") == 1
    ads.set_initial_activity(CO2, 0.9)
    ads.set_initial_activity("*", "0.5 + 0.45")
    assert sim.get(f"adsorbent[{ads.id}].degradation.initial_activity[*]") == pytest.approx(0.95)
    assert [d["name"] for d in ads.degradation.describe()] == ["Oxidative"] == [d["name"] for d in ads.degradation]
    # The node: mechanisms by name, initial activities by target.
    node = ads.degradation
    assert node.mechanisms.keys() == ["Oxidative"]
    assert node.mechanisms["Oxidative"].rate.activation_energy == pytest.approx(61.5e3)
    assert node.mechanisms["Oxidative"].rate.order["Oxygen"] == 1
    assert node.initial_activity["CarbonDioxide"] == 0.9
    node.initial_activity["CarbonDioxide"] = 0.8
    node.mechanisms["Oxidative"].activity_order = 2
    assert sim.get(head + "activity_order") == 2
    assert sim.get(f"adsorbent[{ads.id}].degradation.initial_activity[CarbonDioxide]") == 0.8
    ads.rename_degradation("Oxidative", "Ox")
    ads.set_degradation_order("Ox", O2, None)
    with pytest.raises(KeyError):
        sim.get(head + "rate.order[Oxygen]")
    ads.set_degradation_kind("Ox", "expression")
    e = ads.add_degradation("Formula", kind="expression", expression="1e-6 * y_Oxygen * a", activity_order=0)
    assert sim.get_text(f"adsorbent[{ads.id}].degradation[{e}].rate.expression") == "1e-6 * y_Oxygen * a"
    ads.remove_degradation("Ox")
    ads.remove_degradation(e)
    ads.remove_initial_activity(CO2)
    ads.remove_initial_activity("*")
    assert ads.degradation.describe() == []
    assert len(ads.degradation.mechanisms) == 0 and len(ads.degradation) == 0 and list(ads.degradation) == []
    assert "degradation" not in sim.deck_view()["adsorbents"][0]


def _without_o2():
    """A library-style mechanism on a deck without its gas: an Oxygen order, no Oxygen in the deck."""
    sim = sk.examples.Perez2019_A.load()
    ads = sim.adsorbents["13X"]
    ads.add_degradation("Oxidative", target=CO2, pre_exp_factor=A_TEXT, activation_energy=61.5e3,
                        orders={O2: 1})
    lhhw = ads.add_degradation("Site", kind="lhhw", orders={O2: 0.5})
    sim.edit.add_degradation_adsorption_term(ads, lhhw, 1)
    ads.set_initial_activity(CO2, 0.9)
    return sim


def test_order_on_a_gas_the_deck_does_not_have():
    sim = _without_o2()
    assert O2 not in sim.components
    ads = sim.adsorbents["13X"]
    assert ads.degradation.mechanisms["Oxidative"].rate.order[O2] == 1
    ads.set_degradation_order("Oxidative", O2, 2)
    assert ads.degradation.mechanisms["Oxidative"].rate.order[O2] == 2
    ads.set_degradation_order("Oxidative", O2, None)
    assert not any(p.path.endswith(".rate.order[Oxygen]") and ".degradation[1]." in p.path
                   for p in sim.parameters())
    with pytest.raises(ValueError, match="names a gas component"):
        ads.set_degradation_order("Oxidative", "CarbonDioxide*", 1)


def test_to_script_round_trips_a_deck_without_the_ordered_gas():
    sim = _without_o2()
    ns = {}
    exec(compile(sk.to_script(sim), "<script>", "exec"), ns)

    def by_alias(s):
        return {p.alias: s.get_text(p.path) for p in s.parameters() if p.category == "degradation"}

    assert by_alias(ns["sim"]) == by_alias(sim)


def _walk(node, seen):
    """Every registry path reachable from a node through attributes (as test_model does)."""
    from skarstrom import model
    if isinstance(node, model.ValueMap):
        for k in node.keys():
            seen.add(node.path(k))
        return
    if isinstance(node, model.NodeMap):
        for k in node.keys():
            _walk(node[k], seen)
        return
    for name in node.fields:
        seen.add(node.path(name))
        getattr(node, name)
    tree = node._tree
    for name in [*tree.maps, *tree.groups, *tree.keyed]:
        _walk(getattr(node, name), seen)


def test_every_degradation_value_is_reachable_as_an_attribute():
    sim = _without_o2()
    seen = set()
    for ads in sim.adsorbents:
        _walk(ads, seen)
    paths = {p.path for p in sim.parameters() if p.category == "degradation"}
    assert paths and paths <= seen
