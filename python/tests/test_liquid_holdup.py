"""The liquid hold-up on the solid (condensation.holdup) through the Python package.

A short humid DAC breakthrough with a wet bed at the start: the feed (49 % RH) is
below saturation, so the initial hold-up evaporates into it.
"""
import json

import pytest

import skarstrom as sk
from deck_compare import diff, normalise


def _wet_breakthrough(holdup: bool) -> sk.Simulation:
    sim = sk.examples.Illustrative_Humid_DAC_Breakthrough.load()
    sim["layer[1].cells"] = 8
    sim["step[1].time"] = 120.0
    sim.condensation.holdup.enabled["Water"] = holdup
    sim.initial_conditions.liquid_holdup = 5.0
    return sim


def test_paths_objects_and_defaults():
    sim = sk.examples.Illustrative_Humid_DAC_Breakthrough.load()
    holdup = sim.condensation.holdup
    assert holdup.enabled["Water"] is False and holdup.enabled["Nitrogen"] is False
    assert holdup.rate_multiplier == pytest.approx(1.0)
    assert holdup.evaporation_holdup == pytest.approx(1e-3)
    assert holdup.max_holdup == 0.0
    assert sim.initial_conditions.liquid_holdup == 0.0
    assert sim.settings.warn_liquid_holdup is True
    paths = {p.path: p for p in sim.parameters()}
    assert paths["condensation.holdup.evaporation_holdup"].unit == "mol/m3"
    assert paths["condensation.holdup.max_holdup"].unit == "mol/m3"
    assert paths["initial.liquid_holdup"].unit == "mol/m3"
    assert "condensation.holdup.enabled[Water]" in paths

    holdup.enabled["Water"] = True
    holdup.rate_multiplier = 20.0
    holdup.evaporation_holdup = 2e-3
    holdup.max_holdup = 100.0
    sim.initial_conditions.liquid_holdup = 1.5
    assert sim["condensation.holdup.enabled[Water]"] is True
    assert sim["condensation.holdup.rate_multiplier"] == pytest.approx(20.0)
    assert sim["condensation.holdup.evaporation_holdup"] == pytest.approx(2e-3)
    assert sim["condensation.holdup.max_holdup"] == pytest.approx(100.0)
    assert sim["initial.liquid_holdup"] == pytest.approx(1.5)


def test_round_trip_through_json_and_script():
    sim = sk.examples.Illustrative_Humid_DAC_Breakthrough.load()
    sim.condensation.holdup.enabled["Water"] = True
    sim["condensation.holdup.max_holdup"] = 50.0
    sim["initial.liquid_holdup"] = 0.25
    again = sk.Simulation(sim.to_json())
    assert again.condensation.holdup.enabled["Water"] is True
    assert again["condensation.holdup.max_holdup"] == pytest.approx(50.0)
    assert again["initial.liquid_holdup"] == pytest.approx(0.25)
    # The load adds what the deck leaves out (zero adsorbed-phase heat capacities); a second
    # save and load changes nothing.
    assert diff(normalise(sim.to_json()), normalise(again.to_json())) == []
    assert sk.Simulation(again.to_json()).to_json() == again.to_json()
    script = sk.to_script(sim)
    assert "sim.condensation.holdup.enabled['Water'] = True" in script
    assert "sim.condensation.holdup.max_holdup" in script


def test_film_and_holdup_must_condense_the_same_component():
    sim = sk.examples.Illustrative_Humid_DAC_Breakthrough.load()
    sim.condensation.holdup.enabled["Water"] = True
    sim.condensation.wall_film.enabled["CarbonDioxide"] = True
    result = sim.run(cycles=1)
    assert result.status == "failed"
    assert "same component" in result.message


def test_wet_bed_dries_and_the_holdup_is_logged():
    sim = _wet_breakthrough(holdup=True)
    result = sim.run()
    assert result.ok, result.message
    assert "liquid_holdup" in sk.bulk_variables()
    L = sim.profile("liquid_holdup", cycle=-1, step=0)
    assert L.unit.strip("[]") == "mol/m^3"
    assert L.values[0].max() == pytest.approx(5.0)
    assert L.values[-1].max() < 5.0  # it evaporates into the sub-saturated feed
    cycle = sim.run_health().cycles[-1]
    assert cycle.liquid_holdup_ratio == cycle.liquid_holdup_ratio  # a number, not NaN
    # Without the hold-up nothing is logged for it.
    dry = _wet_breakthrough(holdup=False)
    assert dry.run().ok
    with pytest.raises(Exception):
        dry.profile("liquid_holdup", cycle=-1, step=0).values.max()
