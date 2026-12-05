# Skarstrom - pressure and temperature swing adsorption simulator
# Copyright (c) 2024-2026 Sam Affleck and contributors
#
# Licensed under the terms in the LICENSE file at the repository root.
"""User components of a liquid deck, the diffusivity and tolerance overrides, and mass units."""

import pytest

import skarstrom as sk
from skarstrom import ureg as u

M_PFOA = 0.41407  # [kg/mol]


def _liquid_sim():
    sim = sk.Simulation.new(title="liquid")
    sim.add_component("Water")
    sim.fluid.phase = "liquid"
    sim.fluid.liquid_molar_volume = 1.8068e-5
    return sim


def test_define_round_trip_and_remove():
    sim = _liquid_sim()
    sim.add_user_component("PFOA", 414.07 * u.g / u.mol, molar_volume=3.6e-4, formula="C8HF15O2")
    assert "PFOA" in sim.components
    assert sim.get("fluid.user_component[PFOA].molar_mass") == pytest.approx(M_PFOA)
    assert sim.get_text("fluid.user_component[PFOA].formula") == "C8HF15O2"
    assert sim.fluid.solute_molar_volume["PFOA"] == pytest.approx(3.6e-4)
    sim.fluid.solute_diffusivity["PFOA"] = 5e-10
    copy = sk.Simulation.from_json(sim.to_json())
    assert "PFOA" in copy.components
    assert copy.fluid.solute_diffusivity["PFOA"] == pytest.approx(5e-10)

    sim.edit.edit_user_component("PFOA", molar_mass=0.5, formula="X")
    assert sim.get("fluid.user_component[PFOA].molar_mass") == pytest.approx(0.5)
    with pytest.raises(ValueError):
        sim.edit.edit_user_component("PFOA", molar_mass=-1)

    sim.remove_component("PFOA")
    assert "PFOA" not in sim.components
    with pytest.raises(KeyError):
        sim.get("fluid.user_component[PFOA].molar_mass")


@pytest.mark.parametrize("name", ["CO2", "methanol", "PF OA", "-x"])
def test_invalid_names_are_refused(name):
    sim = _liquid_sim()
    with pytest.raises(ValueError):
        sim.add_user_component(name, 0.1, molar_volume=1e-4)


def test_refused_on_a_gas_deck_and_without_a_volume_or_diffusivity():
    sim = sk.Simulation.new(title="gas")
    sim.add_component("Water")
    with pytest.raises(ValueError, match="liquid"):
        sim.add_user_component("PFOA", M_PFOA, molar_volume=3.6e-4)
    sim = _liquid_sim()
    with pytest.raises(ValueError, match="molar volume"):
        sim.add_user_component("PFOA", M_PFOA)
    sim.add_user_component("PFOA", M_PFOA, diffusivity=5e-10)


def test_mass_concentration_units_round_trip():
    sim = _liquid_sim()
    sim.add_user_component("PFOA", M_PFOA, molar_volume=3.6e-4)
    (p,) = [p for p in sim.parameters() if p.path == "initial.y[PFOA]"]
    assert p.mass_unit == "kg/m3"
    sim.set("initial.y[PFOA]", 1 * u.mg / u.L)
    x = 1e-3 * 1.8068e-5 / M_PFOA
    assert sim.get("initial.y[PFOA]") == pytest.approx(x, rel=1e-12)
    assert sim.get("initial.y[PFOA]", unit="mg/L") == pytest.approx(1.0, rel=1e-12)
    sim.set("initial.y[PFOA]", 250, unit="ng/L")
    assert sim.get("initial.y[PFOA]", unit="ng/L") == pytest.approx(250.0, rel=1e-12)
    sim["initial.y[PFOA]"] = "3 [ug/L]"
    assert sim.get("initial.y[PFOA]", unit="ug/L") == pytest.approx(3.0, rel=1e-12)
    # A mole fraction still works, and a wrong dimension is refused.
    assert sim.get("initial.y[PFOA]", unit="%") == pytest.approx(100 * sim.get("initial.y[PFOA]"))
    with pytest.raises(ValueError):
        sim.set("initial.y[PFOA]", 1 * u.bar)


def test_trace_tolerance_settings_and_series_names():
    sim = _liquid_sim()
    assert sim.settings.trace_tolerance_factor == pytest.approx(1e-4)
    sim.fluid.component_abstol["Water"] = 1e-9
    assert sim.get("fluid.component_abstol[Water]") == pytest.approx(1e-9)
    names = sk.component_variables()
    assert "mass_concentration" in names and "mass_loading" in names


def test_every_parameter_of_a_user_component_deck_is_reachable_as_an_attribute():
    from test_model import _walk

    sim = _liquid_sim()
    sim.add_user_component("PFOA", M_PFOA, molar_volume=3.6e-4, formula="C8HF15O2")
    seen = set()
    for group in (sim.settings, sim.initial_conditions, sim.fluid):
        _walk(group, seen)
    paths = {p.path for p in sim.parameters()
             if p.path.startswith(("fluid.", "initial.", "settings.trace"))}
    assert paths - seen == set()
    assert sim.fluid.user_component["PFOA"].molar_mass == pytest.approx(M_PFOA)
