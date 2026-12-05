# Skarstrom - pressure and temperature swing adsorption simulator
# Copyright (c) 2024-2026 Sam Affleck and contributors
#
# Licensed under the terms in the LICENSE file at the repository root.
"""sim.edit.move_component and sim.edit.set_solvent (MoveComponent and SetSolvent in deck_edit.h)."""

import json

import numpy as np
import pytest

import skarstrom as sk


def _perez(cells=12):
    sim = sk.examples.Perez2019_A.load()
    for layer in sim.layers:
        layer.cells = cells
    sim.cycle.number_of_cycles = 2
    sim["css.method"] = 0
    return sim


def _deck(sim):
    """The deck as JSON without the save counter (System_Information.Version), which each save bumps."""
    d = json.loads(sim.to_json())
    d["simulation"]["System_Information"].pop("Version")
    return d


def test_move_and_back_gives_the_same_deck():
    sim = sk.examples.Perez2019_A.load()
    sim.edit.sync_kpi_config()
    before = _deck(sim)
    assert sim.components == ["CarbonDioxide", "Nitrogen"]
    sim.edit.move_component("Nitrogen", 0)
    assert sim.components == ["Nitrogen", "CarbonDioxide"]
    sim.edit.move_component("Nitrogen", 1)
    assert _deck(sim) == before


def test_refused_moves_raise_and_change_nothing():
    sim = sk.examples.Perez2019_A.load()
    before = _deck(sim)
    with pytest.raises(ValueError, match="Unobtainium"):
        sim.edit.move_component("Unobtainium", 0)
    with pytest.raises(ValueError, match="position"):
        sim.edit.move_component("Nitrogen", 2)
    with pytest.raises(ValueError):
        sim.edit.move_component("Nitrogen", -1)
    with pytest.raises(ValueError, match="gas"):
        sim.edit.set_solvent("Nitrogen")
    assert _deck(sim) == before


def test_set_solvent_on_a_liquid_deck():
    sim = sk.Simulation.new(title="liquid")
    sim.add_component("Water")
    sim.add_component("Methanol")
    sim.fluid.phase = "liquid"
    sim.fluid.solute_molar_volume["Methanol"] = 4.25e-5
    sim.edit.set_solvent("Methanol")
    assert sim.components == ["Methanol", "Water"]
    assert sim.fluid.solute_molar_volume["Methanol"] == pytest.approx(4.25e-5)  # kept by name
    sim.add_user_component("PFOA", 0.41407, molar_volume=3.6e-4)
    with pytest.raises(ValueError, match="user component"):
        sim.edit.set_solvent("PFOA")
    assert sim.components == ["Methanol", "Water", "PFOA"]


def test_a_reordered_gas_deck_gives_the_same_results():
    a = _perez()
    b = _perez()
    b.edit.move_component("Nitrogen", 0)
    assert b.components == ["Nitrogen", "CarbonDioxide"]
    ra, rb = a.run(), b.run()
    assert ra.ok and rb.ok, (ra.message, rb.message)

    ka = {k.component: k for k in a.kpis()}
    kb = {k.component: k for k in b.kpis()}
    assert ka.keys() == kb.keys() and ka
    for c in ka:
        for field in ("purity", "recovery", "productivity_mass", "energy_consumption"):
            x, y = getattr(ka[c], field), getattr(kb[c], field)
            if np.isnan(x):
                assert np.isnan(y), (c, field)
            else:
                assert y == pytest.approx(x, rel=1e-6, abs=1e-12), (c, field)

    for c in ("CarbonDioxide", "Nitrogen"):
        sa = a.series("mole_fraction", c, location="top")
        sb = b.series("mole_fraction", c, location="top")
        # The integrator may take other steps: compare on the first run's times,
        # to the solver tolerance and the interpolation error at a steep front.
        np.testing.assert_allclose(np.interp(sa.time, sb.time, sb.values), sa.values, atol=1e-3)
    ta = a.series("temperature", z=0.1)
    tb = b.series("temperature", z=0.1)
    np.testing.assert_allclose(np.interp(ta.time, tb.time, tb.values), ta.values, atol=0.05)  # [K]
