"""The wall liquid film (condensation.wall_film) through the Python package.

A short humid DAC breakthrough with a cold wall: the feed water (1.15 %) is
above its saturation pressure at a 0 C wall, so it condenses there when the
film is on.
"""
import json

import pytest

import skarstrom as sk
from deck_compare import diff, normalise


def _cold_wall_breakthrough(film: bool) -> sk.Simulation:
    sim = sk.examples.Illustrative_Humid_DAC_Breakthrough.load()
    sim["layer[1].cells"] = 8
    sim["step[1].time"] = 120.0
    sim["initial.wall_temperature"] = 273.15
    sim["bed.ambient_temperature"] = 273.15
    sim.condensation.wall_film.enabled["Water"] = film
    return sim


def test_paths_objects_and_defaults():
    sim = sk.examples.Illustrative_Humid_DAC_Breakthrough.load()
    film = sim.condensation.wall_film
    assert film.enabled["Water"] is False and film.enabled["Nitrogen"] is False
    assert film.rate_multiplier == pytest.approx(1.0)
    assert film.evaporation_holdup == pytest.approx(1e-3)
    assert sim.initial_conditions.wall_liquid_film == 0.0
    paths = {p.path: p for p in sim.parameters()}
    assert paths["condensation.wall_film.evaporation_holdup"].unit == "mol/m2"
    assert paths["initial.wall_liquid_film"].unit == "mol/m2"
    assert "condensation.wall_film.enabled[Water]" in paths

    film.enabled["Water"] = True
    film.rate_multiplier = 2.0
    film.evaporation_holdup = 2e-3
    sim.initial_conditions.wall_liquid_film = 0.1
    assert sim["condensation.wall_film.enabled[Water]"] is True
    assert sim["condensation.wall_film.rate_multiplier"] == pytest.approx(2.0)
    assert sim["condensation.wall_film.evaporation_holdup"] == pytest.approx(2e-3)
    assert sim["initial.wall_liquid_film"] == pytest.approx(0.1)


def test_round_trip_through_json():
    sim = sk.examples.Illustrative_Humid_DAC_Breakthrough.load()
    sim.condensation.wall_film.enabled["Water"] = True
    sim["condensation.wall_film.rate_multiplier"] = 0.5
    sim["initial.wall_liquid_film"] = 0.25
    again = sk.Simulation(sim.to_json())
    assert again.condensation.wall_film.enabled["Water"] is True
    assert again["condensation.wall_film.rate_multiplier"] == pytest.approx(0.5)
    assert again["initial.wall_liquid_film"] == pytest.approx(0.25)
    # The load adds what the deck leaves out (zero adsorbed-phase heat capacities); a second
    # save and load changes nothing.
    assert diff(normalise(sim.to_json()), normalise(again.to_json())) == []
    assert sk.Simulation(again.to_json()).to_json() == again.to_json()


def test_a_second_condensing_component_is_refused():
    sim = sk.examples.Illustrative_Humid_DAC_Breakthrough.load()
    sim.condensation.wall_film.enabled["Water"] = True
    sim.condensation.wall_film.enabled["CarbonDioxide"] = True
    result = sim.run(cycles=1)
    assert result.status == "failed"
    assert "Only one component" in result.message


def test_film_forms_on_a_cold_wall_and_is_logged():
    sim = _cold_wall_breakthrough(film=True)
    result = sim.run()
    assert result.ok, result.message
    assert "wall_liquid_film" in sk.bulk_variables()
    film = sim.profile("wall_liquid_film", cycle=-1, step=0)
    assert film.unit.strip("[]") == "mol/m^2"
    assert film.values.max() > 0.0
    # Without the film nothing is logged for it.
    dry = _cold_wall_breakthrough(film=False)
    assert dry.run().ok
    with pytest.raises(Exception):
        dry.profile("wall_liquid_film", cycle=-1, step=0).values.max()
