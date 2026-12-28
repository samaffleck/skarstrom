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
