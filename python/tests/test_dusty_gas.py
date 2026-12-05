"""The dusty-gas effectiveness mode from Python: ``set_effectiveness("dusty_gas")``, the pore-structure
and ``viscous_flow`` leaves, ``describe()``, ``to_script`` and a short run."""

import pytest

import skarstrom as sk

CH4, H2O, CO, H2, CO2 = "Methane", "Water", "CarbonMonoxide", "Hydrogen", "CarbonDioxide"
SMR = {CH4: -1, H2O: -1, CO: 1, H2: 3}
WGS = {CO: -1, H2O: -1, CO2: 1, H2: 1}


def _reformer():
    sim = sk.Simulation.new(title="dusty-gas reformer")
    for c in (CH4, H2O, CO, H2, CO2):
        sim.add_component(c)
    ni = sim.add_adsorbent("Ni catalyst", solid_density=2000, heat_capacity=900, thermal_conductivity=0.5,
                           particle_void_fraction=0.4)
    sim.bed.set_shape("cylinder", diameter=0.05)
    sim.wall.set_material("ss316l")
    sim.wall.set_boundary("zero_flux")
    sim.add_layer("Layer 1", composition={"Ni catalyst": 1.0}, momentum="kozeny_carman",
                  length=0.2, cells=10, bed_void_fraction=0.4, particle_diameter=3e-3)
    sim.initial_conditions.pressure = 1e5
    sim.initial_conditions.temperature = 800
    sim.initial_conditions.y[H2O] = 1.0
    feed = sim.add_step("Feed", time=2.0)
    feed.bottom.set_streams("inlet", [sk.Stream("Feed inlet", flow=sk.velocity(0.05),
                                                y={CH4: 0.2, H2O: 0.8}, temperature=800)])
    feed.top.set_pressure("outlet", 1e5)
    smr = ni.add_reaction("SMR", SMR, kind="power_law", basis="concentration")
    smr.rate.pre_exp_factor = 1e-4
    smr.rate.order[H2O] = 0.0
    return sim, ni, smr


def test_kind_is_listed():
    assert sk.build_kinds()["effectiveness"] == ["constant", "thiele", "dusty_gas"]


def test_set_effectiveness_and_leaves():
    sim, ni, smr = _reformer()
    assert ni.pore_structure.pore_radius == 0.0
    assert "viscous_flow" not in smr.fields
    assert "tortuosity" not in ni.pore_structure.fields
    smr = smr.set_effectiveness("dusty_gas", key_component=CH4)
    ni = sim.adsorbents["Ni catalyst"]
    # The first switch seeds 10 nm; the leaves appear.
    assert ni.pore_structure.pore_radius == pytest.approx(1e-8)
    assert ni.pore_structure.tortuosity == 3.0
    assert ni.pore_structure.permeability == 0.0
    assert smr.viscous_flow is True or smr.viscous_flow == 1
    assert "effectiveness" not in smr.fields and "tortuosity" not in smr.fields
    ni.pore_structure.tortuosity = 4.0
    ni.pore_structure.permeability = 2e-17
    smr.viscous_flow = False
    assert sim[f"adsorbent[{ni.id}].pore_structure.tortuosity"] == 4.0
    assert not sim[f"adsorbent[{ni.id}].reaction[{smr.id}].viscous_flow"]
    # A key component that is not a reactant is refused.
    with pytest.raises(ValueError, match="key reactant"):
        smr.set_effectiveness("dusty_gas", key_component=H2)

    info = next(a for a in sim.describe()["adsorbents"] if a["id"] == ni.id)
    rx = next(r for r in info["reactions"] if r["id"] == smr.id)
    assert rx["effectiveness"] == "dusty_gas" and rx["key_component"] == CH4
    assert rx["viscous_flow"] is False
    assert info["pore_structure"] == {"pore_radius": pytest.approx(1e-8), "tortuosity": 4.0,
                                      "permeability": 2e-17}


def test_to_script_recreates_the_deck(tmp_path):
    sim, ni, smr = _reformer()
    smr = smr.set_effectiveness("dusty_gas", key_component=CH4)
    ni = sim.adsorbents["Ni catalyst"]
    ni.pore_structure.tortuosity = 4.5
    ni.pore_structure.permeability = 3e-17
    ni.pore_structure.pore_radius = 2e-8
    smr.viscous_flow = False
    script = sk.to_script(sim)
    assert "effectiveness='dusty_gas'" in script
    assert "pore_structure.tortuosity = 4.5" in script
    assert "pore_structure.permeability = 3e-17" in script
    assert ".viscous_flow = False" in script
    ns = {"sk": sk}
    exec(script, ns)
    back = ns["sim"]
    b_ni = back.adsorbents["Ni catalyst"]
    assert b_ni.pore_structure.tortuosity == 4.5
    assert b_ni.pore_structure.permeability == 3e-17
    assert b_ni.pore_structure.pore_radius == 2e-8
    b_rx = b_ni.reactions["SMR"]
    assert not b_rx.viscous_flow
    # The defaults are left out of the script.
    smr = sim.adsorbents["Ni catalyst"].reactions["SMR"]
    smr.viscous_flow = True
    ni = sim.adsorbents["Ni catalyst"]
    ni.pore_structure.tortuosity = 3.0
    ni.pore_structure.permeability = 0.0
    script = sk.to_script(sim)
    assert "viscous_flow" not in script
    assert "pore_structure.tortuosity" not in script
    assert "pore_structure.permeability" not in script

    # The deck file round trip.
    f = tmp_path / "deck.json"
    sim.save(f)
    again = sk.Simulation(str(f))
    rx = next(r for r in again.describe()["adsorbents"][0]["reactions"] if r["name"] == "SMR")
    assert rx["effectiveness"] == "dusty_gas"


def test_short_run_is_healthy():
    sim, ni, smr = _reformer()
    smr.set_effectiveness("dusty_gas", key_component=CH4)
    result = sim.run(cycles=1)
    assert result.ok, result.message
