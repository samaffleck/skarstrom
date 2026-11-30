"""The adsorbent's pore radius for the Thiele diffusivity (Bosanquet mean)."""
import skarstrom as sk
from skarstrom import ureg as u


def _sim(**kwargs):
    sim = sk.Simulation.new(title="pore radius")
    sim.add_component("Butane")
    sim.add_component("Nitrogen")
    ads = sim.add_adsorbent("Cat", solid_density=1000.0, particle_void_fraction=0.4, **kwargs)
    return sim, ads


def test_default_is_unset():
    sim, ads = _sim()
    assert ads.pore_structure.pore_radius == 0.0
    path = ads.pore_structure.path("pore_radius")
    assert path == f"adsorbent[{ads.id}].pore_structure.pore_radius"
    info = next(p for p in sim.parameters() if p.path == path)
    assert info.unit == "m" and info.bounds == (0.0, 1e-5)


def test_set_build_and_round_trip(tmp_path):
    sim, ads = _sim(pore_radius=20 * u.nm)
    assert abs(ads.pore_structure.pore_radius - 2e-8) < 1e-20
    ads.pore_structure.pore_radius = 5e-9
    sim["adsorbent[Cat].pore_structure.pore_radius"] = 6e-9
    assert sim["adsorbent[Cat].pore_structure.pore_radius"] == 6e-9

    # The deck file and the script both carry it.
    f = tmp_path / "deck.json"
    sim.save(f)
    back = sk.Simulation(str(f))
    assert back.adsorbents["Cat"].pore_structure.pore_radius == 6e-9
    script = sk.to_script(sim)
    assert "pore_radius=" in script
    ns = {"sk": sk}
    exec(script, ns)
    assert ns["sim"].adsorbents["Cat"].pore_structure.pore_radius == 6e-9


def test_unset_is_left_out_of_scripts():
    sim, _ = _sim()
    assert "pore_radius" not in sk.to_script(sim)
