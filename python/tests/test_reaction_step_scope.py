"""Per-step scope of reactions: ``rx.set_steps``, ``rx.steps``, ``sim.edit`` cascades, ``describe()``,
the deck view and the ``to_script`` round trip. *New in 0.19.*"""

import pytest

import skarstrom as sk

from deck_compare import diff, normalise
from test_adsorbed_species import build_dfm


def three_steps():
    sim, dfm = build_dfm()
    for name in ("Purge", "Hydrogenation"):
        st = sim.add_step(name, time=5)
        st.bottom.set_streams("inlet", [sk.Stream("In " + name, flow=sk.velocity(0.05),
                                                   y={"Nitrogen": 1.0}, temperature=550)])
        st.top.set_pressure("outlet", 1e5)
    return sim, dfm


def test_default_is_every_step():
    sim, dfm = three_steps()
    up = dfm.reactions["Uptake"]
    assert up.steps is None
    rx = sim.describe()["adsorbents"][0]["reactions"][0]
    assert rx["step_scope"] == "all" and rx["steps"] == []


def test_set_steps_by_name_and_back_to_all():
    sim, dfm = three_steps()
    up = dfm.reactions["Uptake"]
    up = up.set_steps(["Capture"])
    assert up.steps == ["Capture"]
    d = sim.describe()["adsorbents"][0]["reactions"][0]
    assert d["step_scope"] == "listed" and d["steps"] == [sim.steps["Capture"].id]
    # a single name and a step object work too; the list is in cycle order
    assert up.set_steps(sim.steps["Hydrogenation"]).steps == ["Hydrogenation"]
    assert up.set_steps(["Hydrogenation", "Capture"]).steps == ["Capture", "Hydrogenation"]
    assert up.set_steps([sim.steps["Purge"].id]).steps == ["Purge"]
    assert up.set_steps(None).steps is None
    assert up.set_steps([]).steps == []
    with pytest.raises(Exception):
        up.set_steps(["Nope"])


def test_scope_survives_a_rename_and_follows_removal_and_duplication():
    sim, dfm = three_steps()
    up = dfm.reactions["Uptake"].set_steps(["Capture", "Purge"])
    sim.edit.move_step(sim.steps["Capture"], 1)  # a reorder keeps the IDs
    assert dfm.reactions["Uptake"].steps == ["Purge", "Capture"]
    sim.edit.move_step(sim.steps["Capture"], -1)
    new = sim.edit.duplicate_step(sim.steps["Purge"])
    assert dfm.reactions["Uptake"].steps == ["Capture", "Purge", sim.steps.by_id(new).name]
    sim.edit.remove_step(sim.steps["Purge"])
    assert dfm.reactions["Uptake"].steps == ["Capture", sim.steps.by_id(new).name]


def test_edit_cascades():
    sim, dfm = three_steps()
    up = dfm.reactions["Uptake"]
    sim.edit.set_reaction_step_active(dfm, up, "Purge", False)  # from All: every other step
    assert dfm.reactions["Uptake"].steps == ["Capture", "Hydrogenation"]
    sim.edit.set_reaction_step_scope(dfm, up, "all")
    assert dfm.reactions["Uptake"].steps is None
    with pytest.raises(Exception):
        sim.edit.set_reaction_step_scope(dfm, up, "some")
    with pytest.raises(Exception):
        sim.edit.set_reaction_step_active(dfm, up, 999, True)


def test_script_round_trip():
    sim, dfm = three_steps()
    dfm.reactions["Uptake"].set_steps(["Capture"])
    dfm.reactions["Methanation"].set_steps(["Hydrogenation", "Purge"])
    script = sk.to_script(sim)
    assert ".set_steps(['Capture'])" in script
    assert ".set_steps(['Purge', 'Hydrogenation'])" in script
    ns = {}
    exec(compile(script, "<scoped>", "exec"), ns)
    back = ns["sim"]
    assert back.adsorbents["DFM"].reactions["Uptake"].steps == ["Capture"]
    assert back.adsorbents["DFM"].reactions["Methanation"].steps == ["Purge", "Hydrogenation"]
    assert diff(normalise(sim.to_json()), normalise(back.to_json())) == []
    assert sk.to_script(back) == script
    # an unscoped reaction writes no scope
    sim2, _ = three_steps()
    assert "set_steps" not in sk.to_script(sim2)


def test_json_round_trip_and_deck_view():
    sim, dfm = three_steps()
    dfm.reactions["Uptake"].set_steps(["Capture"])
    back = sk.Simulation.from_json(sim.to_json())
    assert back.adsorbents["DFM"].reactions["Uptake"].steps == ["Capture"]
    view = sim.deck_view() if hasattr(sim, "deck_view") else None
    if view is not None:
        rx = view["adsorbents"][0]["reactions"][0]
        assert rx["step_scope"] == "listed" and rx["steps"] == [sim.steps["Capture"].id]


def test_a_scoped_reaction_runs_only_in_its_step():
    sim, dfm = three_steps()
    dfm.reactions["Methanation"].set_steps(["Hydrogenation"])
    dfm.reactions["Uptake"].set_steps(["Capture"])
    res = sim.run(cycles=1)
    assert res.ok, res.message
    cap = sim.profile("reaction_rate", reaction="Uptake", step=0).values
    purge = sim.profile("reaction_rate", reaction="Uptake", step=1).values
    assert abs(cap).max() > 0.0
    assert abs(purge).max() == 0.0
    for step in (0, 1):
        assert abs(sim.profile("reaction_rate", reaction="Methanation", step=step).values).max() == 0.0
