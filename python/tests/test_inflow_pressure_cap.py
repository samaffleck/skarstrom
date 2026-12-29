"""The replay options of a connected set-flow stream and the pressure cap of a buffer-tank inlet."""

import json

import pytest

import skarstrom as sk
from skarstrom import ureg as u

from test_build import assert_same_deck, build_vsa


def _saved_connection(sim, stream="Purge in"):
    """The replay options of a stream in the saved deck."""
    for step in json.loads(sim.to_json())["cycle"]["steps"]:
        for loc in ("bottom", "top"):
            for s in step.get(loc, {}).get("streams", []):
                if s["name"] == stream:
                    return s.get("connection")
    return None


def test_connect_sets_the_replay_options_and_they_round_trip():
    sim, parts = build_vsa()
    feed, evacuation = parts["feed"], parts["evacuation"]
    purge_in = evacuation.top["Purge in"]
    # build_vsa connects without options: none listed as set, none saved.
    assert purge_in.connection.max_pressure == 0
    assert purge_in.connection.non_negative is False
    assert _saved_connection(sim) == {"max_pressure": "0", "non_negative": False}

    purge_in.connection.max_pressure = 1.2 * u.bar
    purge_in.connection.non_negative = True
    assert purge_in.connection.max_pressure == pytest.approx(1.2e5)
    assert _saved_connection(sim) == {"max_pressure": "120000", "non_negative": True}
    copy = sk.Simulation.from_json(sim.to_json())
    assert copy.steps["Evacuation"].top["Purge in"].connection.non_negative is True
    assert_same_deck(sim, copy)

    # The deck view: a connection node on each connected stream that claims the options.
    streams = {s["name"]: s for st in sim.deck_view()["steps"] for loc in ("bottom", "top")
               for s in st[loc]["streams"]}
    node = streams["Purge in"]["connection"]
    assert node["partner_endpoint"] == feed.top["Purge out"].id
    assert {v["key"] for v in node["values"]} == {"max_pressure", "non_negative"}
    assert streams["Product"]["connection"] is None


def test_options_round_trip_through_a_script():
    sim, _ = build_vsa()
    # Purge out and Purge in are both set-flow streams; connect() would set the options on both.
    for ep in (sim.steps["Feed"].top["Purge out"], sim.steps["Evacuation"].top["Purge in"]):
        ep.connection.max_pressure = 1.02 * u.bar
        ep.connection.non_negative = True
    script = sk.to_script(sim)
    assert "max_pressure=" in script and "non_negative=True" in script
    ns = {}
    exec(compile(script, "<cap>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])


def test_connect_options_need_a_set_flow_stream():
    sim = sk.Simulation.new(title="valve pair")
    sim.add_component("Nitrogen")
    a = sim.add_step("A", time=10)
    a.top.set_streams("outlet", [sk.ValveStream("out", pressure="1 bar", cv=1.0)])
    b = sim.add_step("B", time=10)
    b.top.set_streams("inlet", [sk.ValveStream("in", pressure="1 bar", cv=1.0, y={"Nitrogen": 1.0})])
    with pytest.raises(ValueError, match="set-flow"):
        sim.connect(a.top["out"], b.top["in"], non_negative=True)


def test_buffer_tank_max_pressure():
    sim = sk.Simulation.new(title="buffer tank cap")
    sim.add_component("Nitrogen")
    produce = sim.add_step("Produce", time=20)
    produce.top.set_streams("outlet", [sk.Stream("Product", flow=sk.velocity(0.02))])
    lpp = sim.add_step("LPP", time=20)
    lpp.top.set_streams("inlet", [sk.Stream("LPP in", flow=sk.velocity(0.0), y={"Nitrogen": 1.0}, temperature=298)])
    inlet = lpp.top["LPP in"]
    inlet.set_buffer_tank(produce.top["Product"], percentage=50)
    assert inlet.buffer_tank.max_pressure == 0
    assert "Max_Pressure" not in sim.to_json()
    inlet.set_buffer_tank(produce.top["Product"], percentage=50, max_pressure=1.02 * u.bar)
    assert inlet.buffer_tank.max_pressure == pytest.approx(1.02e5)
    script = sk.to_script(sim)
    assert "max_pressure=" in script
    copy = sk.Simulation.from_json(sim.to_json())
    assert copy.steps["LPP"].top["LPP in"].buffer_tank.max_pressure == pytest.approx(1.02e5)


def test_options_reach_the_compiled_run():
    """sim.run integrates a compiled copy of the deck: the options must act there."""
    import numpy as np

    def run(non_negative):
        sim = sk.examples.Vysyaraju2024_PSA_exp1.load()
        sim["layer[1].cells"] = 10
        sim.steps["PER"].top.connection.non_negative = non_negative
        assert sim.run(cycles=2).ok

        def top_series(step):
            s = next(s for s in sim.streams() if s["step_name"] == step and s["location"] == "top")
            return sim.stream_series(s["step"], s["name"], "molar_flow_rate")

        donor, receiver = top_series("PED"), top_series("PER")
        given = float(np.trapezoid(donor.values, donor.time))       # out of PED through its top
        taken = -float(np.trapezoid(receiver.values, receiver.time))  # into PER through its top
        return given, taken, receiver.values.max()

    given, taken, _ = run(False)
    assert taken == pytest.approx(given, rel=1e-3)          # the default replay balances
    given, taken, most_out = run(True)
    assert most_out <= 1e-12                                 # PER's top never gives gas back
    assert taken > given * 1.01                              # PED's back-flow came from outside the pair
