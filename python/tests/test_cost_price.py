"""The adsorbent price, ``cost.adsorbent[A].cost_per_kg``: a registry path for every adsorbent
of the deck (unset until given), so Python and the CLI can add a price to a deck without one."""

import json
import math

import skarstrom
from skarstrom.cli import main


def _prices(sim):
    """The adsorbent prices the saved deck holds: {adsorbent id: text}."""
    saved = json.loads(sim.to_json()).get("cost", {}).get("adsorbent", {})
    return {k: v["cost_per_kg"] for k, v in saved.items() if "cost_per_kg" in v}


def _deck():
    sim = skarstrom.examples.Perez2019_A.load()
    assert not _prices(sim)
    return sim


def test_price_path_is_listed_unset_for_every_adsorbent():
    sim = _deck()
    paths = {p.path: p for p in sim.parameters(search="cost.adsorbent[")}
    for a in sim.adsorbents:
        p = paths[f"cost.adsorbent[{a.id}].cost_per_kg"]
        assert math.isnan(p.value)
    # An unset price is not written into the deck.
    assert not _prices(sim)


def test_a_write_creates_the_price_and_round_trips(tmp_path):
    sim = _deck()
    path = f"cost.adsorbent[{sim.adsorbents[0].id}].cost_per_kg"
    sim[path] = 7.42
    assert sim.get(path) == 7.42
    assert _prices(sim) == {str(sim.adsorbents[0].id): "7.42"}
    sim.save(str(tmp_path / "priced.json"))
    back = skarstrom.Simulation(str(tmp_path / "priced.json"))
    assert back.get(path) == 7.42


def test_cli_set_adds_the_price(capsys):
    sim = _deck()
    path = f"cost.adsorbent[{sim.adsorbents[0].id}].cost_per_kg"
    code = main(["run", "Perez2019_A", "--cycles", "1", "--set", f"{path}=5", "--json", "-q"])
    out, _ = capsys.readouterr()
    assert code == 0, out
    code = main(["params", "Perez2019_A", "--json", "--all", "--search", "cost.adsorbent["])
    out, _ = capsys.readouterr()
    assert code == 0 and path in out
