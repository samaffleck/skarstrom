"""A version 2 deck file loads in Python with no new API: ``skarstrom.Simulation`` reads it from a
file and from text, with the values of the version 1 deck, and a bad file raises ``ValueError``
naming the place of the fault."""

import json

import pytest

import skarstrom as sk

DECKS = [pytest.param(e, id=e.name) for e in sk.examples.ALL[:6]]


def values(sim):
    return {p.path: p.value for p in sim.parameters()}


@pytest.mark.parametrize("example", DECKS)
def test_v2_deck_loads_from_a_file_and_from_text(example, tmp_path):
    sim = example.load()
    text = sim._sim.deck_file_v2()
    path = tmp_path / "deck.json"  # the extension does not choose the format
    path.write_text(text)
    want = values(sim)
    for other in (sk.Simulation(path), sk.Simulation.from_json(text), sk.Simulation(text)):
        got = values(other)
        # Both loads make the same fix-ups: the same parameters, the same values.
        assert list(got) == list(want)
        for key, value in want.items():
            assert got[key] == value or (value != value and got[key] != got[key]), key


@pytest.mark.parametrize("example", [pytest.param(e, id=e.name) for e in sk.examples.ALL])
def test_the_first_save_of_an_imported_deck_reads_back_to_its_own_bytes(example):
    text = example.load().to_json()
    assert sk.Simulation.from_json(text).to_json() == text


def test_bad_v2_deck_raises_with_its_place():
    doc = json.loads(sk.examples.ALL[0].load()._sim.deck_file_v2())
    doc["settings"]["reltl"] = "1e-6"
    with pytest.raises(ValueError, match=r'/settings/reltl: unknown key "reltl".*did you mean "reltol"'):
        sk.Simulation.from_json(json.dumps(doc))
    doc = json.loads(sk.examples.ALL[0].load()._sim.deck_file_v2())
    doc["format_version"] = 99
    with pytest.raises(ValueError, match="saved by a newer Skarstrom"):
        sk.Simulation.from_json(json.dumps(doc))


def test_a_removed_capacity_factor_mode_is_a_warning_of_each_run():
    doc = json.loads(sk.examples.get("Perez2019_D1").load().to_json())
    doc["format_version"] = 5
    coefficient = doc["adsorbents"][0]["kinetics"]["CarbonDioxide"]["coefficient"]
    coefficient["capacity_factor_mode"] = "none"
    sim = sk.Simulation.from_json(json.dumps(doc))
    kinetics = sim.adsorbents[0].kinetics
    assert kinetics["CarbonDioxide"].capacity_factor_mode == "slope"
    assert kinetics["Nitrogen"].capacity_factor_mode == "secant"
    messages = []
    sim.run(cycles=1, on_message=lambda level, text: messages.append(text))
    warnings = [m for m in messages if "capacity factor K of 13X CarbonDioxide was 1 or a fixed value" in m]
    assert len(warnings) == 1, messages
    # The saved deck is of the current format, so its load gives no warning.
    messages.clear()
    sk.Simulation.from_json(sim.to_json()).run(cycles=1, on_message=lambda level, text: messages.append(text))
    assert not any("capacity factor K of" in m for m in messages)
