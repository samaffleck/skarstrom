# Skarstrom - pressure and temperature swing adsorption simulator
# Copyright (c) 2024-2026 Sam Affleck and contributors
#
# Licensed under the terms in the LICENSE file at the repository root.
"""The gas equation of state (fluid.equation_of_state) and the binary interaction parameters through the Python model."""

import pytest

import skarstrom as sk


def _gas_sim():
    sim = sk.Simulation.new(title="real gas")
    sim.add_component("CarbonDioxide")
    sim.add_component("Nitrogen")
    return sim


def test_equation_of_state_defaults_to_the_ideal_gas_and_round_trips():
    sim = _gas_sim()
    assert sim.fluid.equation_of_state == "ideal_gas"
    assert "Equation_Of_State" not in sim.to_json()  # an ideal-gas deck saves no block
    sim.fluid.equation_of_state = "peng_robinson"
    sim.fluid.binary_interaction["CO2", "N2"] = -0.02
    assert sim.get("fluid.equation_of_state") == 1
    copy = sk.Simulation.from_json(sim.to_json())
    assert copy.fluid.equation_of_state == "peng_robinson"
    assert copy.fluid.binary_interaction["Nitrogen", "CarbonDioxide"] == pytest.approx(-0.02)


def test_equation_of_state_is_a_registry_choice_and_k_ij_is_symmetric():
    sim = _gas_sim()
    (p,) = [p for p in sim.parameters(search="fluid.equation_of_state") if p.path == "fluid.equation_of_state"]
    assert list(p.choices) == ["ideal_gas", "peng_robinson", "soave_redlich_kwong"]
    sim["fluid.equation_of_state"] = "soave_redlich_kwong"
    assert sim.fluid.equation_of_state == "soave_redlich_kwong"
    sim["fluid.binary_interaction[CarbonDioxide][Nitrogen]"] = 0.01
    assert sim.get("fluid.binary_interaction[Nitrogen][CarbonDioxide]") == pytest.approx(0.01)
    assert list(sim.fluid.binary_interaction.keys()) == [("CarbonDioxide", "Nitrogen")]
    with pytest.raises(KeyError):
        sim.fluid.binary_interaction["CO2", "CO2"]


def test_a_cubic_run_completes_close_to_the_ideal_gas_at_one_bar():
    def run(eos):
        sim = sk.examples.Ward2022_Q100ccm.load()
        sim.fluid.equation_of_state = eos
        sim["css.method"] = 0
        for p in sim.parameters(search="cells"):
            if p.path.startswith("layer[") and p.path.endswith(".cells"):
                sim[p.path] = 10
        result = sim.run(cycles=1)
        assert result.ok, result.message
        return sim.series("pressure", z=0.0).values

    ideal = run("ideal_gas")
    real = run("peng_robinson")
    assert len(ideal) > 0 and len(real) > 0
    # Near 1 bar the real gas is close to the ideal one.
    assert real[-1] == pytest.approx(ideal[-1], rel=1e-2)
