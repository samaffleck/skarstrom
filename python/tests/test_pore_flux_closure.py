"""The pore-flux closure of the macropore term (kinetics leaf ``pore_flux_closure``)."""

import pytest

import skarstrom as sk
from test_build import assert_same_deck, build_vsa


def _kinetics(sim):
    return sim.adsorbents["13X"].kinetics["CO2"]


def test_closure_is_listed_with_molecular_diffusion_only():
    sim, _ = build_vsa()
    ads = sim.adsorbents["13X"].set_rate_model("CO2", "ldf", "series_resistance",
                                               resistances=["macropore", "knudsen"], pore_radius=5e-8)
    kn = ads.kinetics["CO2"]
    assert kn.pore_flux_closure == "dilute"
    assert "stagnant_fraction_floor" not in kn.fields
    ads = ads.set_rate_resistance("CO2", "molecular", False)
    assert "pore_flux_closure" not in ads.kinetics["CO2"].fields
    ads = ads.set_rate_model("CO2", "ldf", "series_resistance", resistances=["lumped"])
    assert "pore_flux_closure" not in ads.kinetics["CO2"].fields


def test_stagnant_closure_builds_saves_and_round_trips():
    sim, _ = build_vsa()
    ads = sim.adsorbents["13X"].set_rate_model("CO2", "ldf", "series_resistance",
                                               resistances=["macropore", "knudsen"], pore_radius=5e-8,
                                               pore_flux_closure="stagnant", stagnant_fraction_floor=0.02)
    kn = ads.kinetics["CO2"]
    assert kn.pore_flux_closure == "stagnant"
    assert kn.stagnant_fraction_floor == pytest.approx(0.02)
    path = kn.path("pore_flux_closure")
    assert sim[path] == 1
    with pytest.raises(ValueError):
        kn.pore_flux_closure = "graham"
    # Save and load.
    back = sk.Simulation(sim.to_json())
    assert _kinetics(back).pore_flux_closure == "stagnant"
    assert _kinetics(back).stagnant_fraction_floor == pytest.approx(0.02)
    # The script writer.
    script = sk.to_script(sim)
    assert "pore_flux_closure='stagnant'" in script
    ns = {}
    exec(compile(script, "<closure>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    # The display equation of the deck view.
    view = sim.deck_view()
    rows = [c for a in view["adsorbents"] for c in a["components"] if c["component"] == "CarbonDioxide"]
    assert rows and "S_i" in rows[0]["equation"]
    assert sim.run(cycles=1).ok


def test_dilute_closure_is_left_out_of_scripts():
    sim, _ = build_vsa()
    sim.adsorbents["13X"].set_rate_model("CO2", "ldf", "series_resistance", resistances=["macropore"])
    assert _kinetics(sim).pore_flux_closure == "dilute"
    assert "pore_flux_closure" not in sk.to_script(sim)


def test_stagnant_closure_without_knudsen_warns():
    sim, _ = build_vsa()
    sim.adsorbents["13X"].set_rate_model("CO2", "ldf", "series_resistance", resistances=["macropore"],
                                         pore_flux_closure="stagnant")
    messages = []
    result = sim.run(cycles=1, on_message=lambda *a: messages.append(" ".join(str(x) for x in a)))
    assert result.ok
    assert any("stagnant pore-flux closure" in m for m in messages)
