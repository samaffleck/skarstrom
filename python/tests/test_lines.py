"""Lines: the named sources and sinks of a cycle (``sim.add_line``, ``endpoint.set_line``, ``sim.edit.make_lines``)."""

import json

import pytest

import skarstrom as sk
from skarstrom import _core

from deck_compare import diff, normalise, parameter_diff

DECKS = [sk.examples.Perez2019_A, sk.examples.Schell2013_20bar_40s, sk.examples.FiveStepProductPurge]


def assert_same_deck(a, b):
    assert parameter_diff(a, b) == []
    assert diff(normalise(a.to_json()), normalise(b.to_json())) == []


def kpis(sim):
    return [(k.component, k.purity, k.recovery, k.energy_consumption) for k in sim.kpis(cycle=-1)]


def test_a_line_gives_an_endpoint_its_values():
    sim = sk.examples.Perez2019_A.load()
    inlet = sim.steps["Feed"].bottom
    assert inlet.line is None
    line = sim.add_line("Feed gas", "source", pressure="2 bar", temperature=300,
                        y={"CO2": 0.2, "N2": "1 - 0.2"})
    assert (line.name, line.kind, line.pressure, line.temperature) == ("Feed gas", "source", 2e5, 300.0)
    assert sim["line[Feed gas].y[Nitrogen]"] == sim[f"line[{line.id}].y[Nitrogen]"]
    inlet.set_line(line)
    inlet = sim.steps["Feed"].bottom.endpoints[0]
    assert inlet.line.id == line.id and [e.id for e in line.endpoints] == [inlet.id]
    assert f"endpoint[{inlet.id}].temperature" not in {p.path for p in sim.parameters()}
    with pytest.raises(AttributeError):
        inlet.temperature
    inlet.set_line(None)
    assert inlet.line is None and inlet.temperature == 300.0  # it keeps the values the line gave it
    with pytest.raises(ValueError, match="already"):
        sim.add_line("Feed gas")


@pytest.mark.parametrize("example", DECKS, ids=lambda e: e.name)
def test_make_lines_keeps_the_results_and_round_trips(example):
    plain, sim = example.load(), example.load()
    made = sim.edit.make_lines()
    assert made == len(sim.lines) > 0
    assert sim.edit.make_lines() == 0
    assert sim.check() == plain.check()
    # The run is the same, bit for bit.
    assert plain.run(cycles=2).ok and sim.run(cycles=2).ok
    assert kpis(sim) == kpis(plain)

    text = sim.to_json()
    assert sk.Simulation.from_json(text).to_json() == text
    doc = json.loads(text)
    assert [l["id"] for l in doc["cycle"]["lines"]] == [l.id for l in sim.lines]
    validator = pytest.importorskip("jsonschema").Draft4Validator(json.loads(_core.deck_file_schema()))
    assert not [e.message for e in validator.iter_errors(doc)]

    rebuilt = {}
    exec(compile(sk.to_script(sim), "<lines>", "exec"), rebuilt)
    assert_same_deck(sim, rebuilt["sim"])
    assert rebuilt["sim"].lines.names == sim.lines.names


def test_edits():
    sim = sk.examples.Perez2019_A.load()
    sim.edit.make_lines()
    line = sim.lines[0]
    users = [e.id for e in line.endpoints]
    sim.edit.rename_line(line, "Header")
    assert sim.lines.names[0] == "Header" and line.pressure == sim["line[Header].pressure"]
    with pytest.raises(ValueError):
        sim.edit.rename_line("Header", sim.lines.names[1])
    sim.edit.set_endpoint_line(users[0], None)
    sim.edit.set_endpoint_line(users[0], "Header")
    assert sim.edit.prune_lines() == 0
    sim.edit.remove_line("Header")
    assert "Header" not in sim.lines.names
    assert sim._endpoint(users[0]).line is None

    boundary = next(s[loc] for s in sim.describe()["steps"] for loc in ("bottom", "top") if s[loc]["kind"] == "pressure")
    sim.edit.set_pressure_boundary_name(boundary["endpoint"], "Product end")
    copy = sk.Simulation.from_json(sim.to_json())
    names = [s[loc].get("name") for s in copy.describe()["steps"] for loc in ("bottom", "top")]
    assert "Product end" in names
