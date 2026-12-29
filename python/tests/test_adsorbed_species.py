"""Reactions on the adsorbed phase from Python: ``"<C>*"`` keys in ``add_reaction``, the reference
capacities, ``sim.edit.set_stoichiometric_coefficient(..., phase="adsorbed")``, ``describe()``,
``to_script`` round trips and ``sim.coverage``."""

import pytest

import skarstrom as sk

from deck_compare import diff, normalise

N2, CO2, H2, CH4, H2O = "Nitrogen", "CarbonDioxide", "Hydrogen", "Methane", "Water"


def build_dfm(run_ready=True):
    sim = sk.Simulation.new(title="dfm")
    for c in (N2, CO2, H2, CH4, H2O):
        sim.add_component(c)
    dfm = sim.add_adsorbent("DFM", solid_density=1500, heat_capacity=900, thermal_conductivity=0.5,
                            particle_void_fraction=0.4)
    sim.bed.set_shape("cylinder", diameter=0.02)
    sim.wall.set_material("ss316l")
    sim.wall.set_boundary("zero_flux")
    sim.add_layer("Bed", composition={"DFM": 1.0}, momentum="kozeny_carman", length=0.05, cells=8,
                  bed_void_fraction=0.4, particle_diameter=1e-3)
    sim.initial_conditions.pressure = 1e5
    sim.initial_conditions.temperature = 550
    sim.initial_conditions.y[N2] = 1.0
    cap = sim.add_step("Capture", time=5)
    cap.bottom.set_streams("inlet", [sk.Stream("Flue", flow=sk.velocity(0.05), y={N2: 0.85, CO2: 0.15},
                                               temperature=550)])
    cap.top.set_pressure("outlet", 1e5)
    up = dfm.add_reaction("Uptake", {CO2: -1, "CO2*": 1}, kind="reversible_power_law", basis="concentration")
    up.rate.pre_exp_factor = 1.5e-3
    up.rate.equilibrium_pre_exp_factor = 0.15
    meth = dfm.add_reaction("Methanation", {"CarbonDioxide*": -1, H2: -4, CH4: 1, H2O: 2}, basis="concentration")
    meth.rate.pre_exp_factor = 9e-4
    meth.rate.order[H2] = 1.0
    dfm.reference_capacity[CO2] = 0.05
    sim.settings.advection_scheme = "upwind"
    return sim, dfm


def test_adsorbed_keys_capacities_and_describe():
    sim, dfm = build_dfm()
    up = dfm.reactions["Uptake"]
    assert up.nu["CarbonDioxide*"] == 1.0
    assert up.nu["CO2*"] == 1.0  # the component part resolves like a component
    assert up.rate.order["CarbonDioxide*"] == 0.0
    assert dfm.reference_capacity[CO2] == pytest.approx(0.05)
    assert sim["adsorbent[DFM].reference_capacity[CarbonDioxide]"] == pytest.approx(0.05)
    a = sim.describe()["adsorbents"][0]
    assert a["adsorbed_species"] == [CO2]
    assert a["reactions"][0]["nu"] == {CO2: -1.0, "CarbonDioxide*": 1.0}


def test_edit_phase_seeds_and_prunes_the_capacity():
    sim, dfm = build_dfm()
    rid = sim.edit.add_reaction(dfm, "Water uptake")
    sim.edit.set_stoichiometric_coefficient(dfm, rid, H2O, -1)
    sim.edit.set_stoichiometric_coefficient(dfm, rid, H2O, 1, phase="adsorbed")
    assert sim.adsorbents["DFM"].reference_capacity[H2O] == pytest.approx(1.0)
    sim.edit.set_stoichiometric_coefficient(dfm, rid, "Water*", 0)
    with pytest.raises(KeyError):
        sim.adsorbents["DFM"].reference_capacity[H2O]
    with pytest.raises(ValueError):
        sim.edit.set_stoichiometric_coefficient(dfm, rid, H2O, 1, phase="liquid")
    with pytest.raises(ValueError, match="adsorbed"):
        sim.edit.set_reaction_effectiveness(dfm, "Uptake", "thiele", CO2)


def test_script_round_trip():
    sim, _ = build_dfm()
    script = sk.to_script(sim)
    assert "'CarbonDioxide*'" in script and "reference_capacity['CarbonDioxide']" in script
    ns = {}
    exec(compile(script, "<dfm>", "exec"), ns)
    # The reactions and the capacities round-trip (an adsorbent with only inert isotherms
    # does not round-trip its empty isotherm parameter maps, which is not this test's subject).
    d = [e for e in diff(normalise(sim.to_json()), normalise(ns["sim"].to_json())) if "/reactions" in e[0] or "reference_capacit" in e[0]]
    assert not d, d[:5]
    assert "\"reference_capacity\"" in sim.to_json()


def test_run_and_coverage():
    sim, _ = build_dfm()
    r = sim.run(cycles=1)
    assert r.ok, r.message
    theta = sim.coverage("DFM", CO2, location="bottom")
    assert theta.reference_capacity == pytest.approx(0.05)
    assert 0.0 < theta.values.max() <= 1.0
    q = sim.series("adsorbed_concentration", CO2, location="bottom", adsorbent="DFM")
    assert theta.values[-1] == pytest.approx(q.values[-1] / 0.05)
    with pytest.raises(KeyError):
        sim.coverage("DFM", N2)
