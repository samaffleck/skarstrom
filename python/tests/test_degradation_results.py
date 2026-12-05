"""Sorbent degradation per cycle on the Python side: Simulation.degradation() and
`skarstrom run --degradation` on a deck without mechanisms (the engine tests,
core/test/unit/test_degradation_cycle.cpp, cover decks with them)."""

import json
import subprocess
import sys

import pytest

import skarstrom


def test_no_mechanisms_gives_an_empty_result():
    sim = skarstrom.examples.Perez2019_A.load()
    sim.run(cycles=1)
    d = sim.degradation()
    assert d.cycle == sim.last_cycle
    assert not d and len(d) == 0
    assert d.as_dict() == {"cycle": d.cycle, "targets": []}
    assert "degradation_rate" in skarstrom._core.degradation_variables()
    assert [v["key"] for v in skarstrom.series_manifest()["degradation_variables"]] == ["degradation_rate"]


def test_cli_degradation_flag(tmp_path):
    deck = skarstrom.examples.Perez2019_A.copy_to(str(tmp_path / "deck.json"))
    out = subprocess.run([sys.executable, "-m", "skarstrom", "run", deck, "--cycles", "1", "--degradation",
                          "--json", "-q"], capture_output=True, text=True, check=True)
    assert json.loads(out.stdout)["degradation"] == [{"cycle": 0, "targets": []}]
    text = subprocess.run([sys.executable, "-m", "skarstrom", "run", deck, "--cycles", "1", "--degradation", "-q"],
                          capture_output=True, text=True, check=True).stdout
    assert "Degradation: none" in text


def test_tables_need_pandas():
    pytest.importorskip("pandas")
    sim = skarstrom.examples.Perez2019_A.load()
    sim.run(cycles=1)
    d = sim.degradation()
    assert d.summary.empty and d.by_step.empty and d.loss_per_cell.empty
