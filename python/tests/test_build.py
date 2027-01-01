"""Tests for building a simulation from scratch (skarstrom.build and the builder methods)."""

import json
from pathlib import Path

import numpy as np
import pytest

import skarstrom as sk
from deck_compare import connections, diff, normalise, parameter_diff

RUN_CHECKED = ["Perez2019_A", "Perez2019_E", "Ward2022_Q100ccm", "Illustrative_TSA_13X", "Arora2021_LiLSX_PSA"]


def assert_same_deck(a, b):
    """The same structure and values: deck JSON, registry values by alias, connections."""
    assert diff(normalise(a.to_json()), normalise(b.to_json())) == []
    assert parameter_diff(a, b) == []
    assert connections(a) == connections(b)


def assert_same_run(a, b, cycles):
    ra, rb = a.run(cycles=cycles), b.run(cycles=cycles)
    assert ra.ok and rb.ok, (ra.message, rb.message)
    assert ra.cycles_run == rb.cycles_run
    ka, kb = a.kpis(), b.kpis()
    assert len(ka) == len(kb)
    for x, y in zip(ka, kb):
        dx, dy = x.as_dict(), y.as_dict()
        assert dx.keys() == dy.keys()
        for k in dx:
            if isinstance(dx[k], list) and any(isinstance(v, str) for v in dx[k] + dy[k]):
                assert dx[k] == dy[k], k  # the net removal's factor names
            elif isinstance(dx[k], (float, list)):
                np.testing.assert_allclose(dy[k], dx[k], rtol=1e-9, atol=0, err_msg=k)
            else:
                assert dx[k] == dy[k], k
    for var, comps in (("pressure", [None]), ("temperature", [None]), ("mole_fraction", a.components)):
        for c in comps:
            for loc in ("top", "bottom"):
                sa, sb = a.series(var, c, location=loc), b.series(var, c, location=loc)
                np.testing.assert_allclose(sb.time, sa.time, rtol=1e-12)
                np.testing.assert_allclose(sb.values, sa.values, rtol=1e-9, atol=1e-12 * np.max(np.abs(sa.values)))
    assert [(s["step"], s["name"]) for s in a.streams()] == [(s["step"], s["name"]) for s in b.streams()]
    for s in a.streams():
        fa = a.stream_series(s["step"], s["name"], "molar_flow_rate")
        fb = b.stream_series(s["step"], s["name"], "molar_flow_rate")
        np.testing.assert_allclose(fb.values, fa.values, rtol=1e-9, atol=1e-15)


# ---- kinds ------------------------------------------------------------------------------------


def test_build_kinds():
    kinds = sk.build_kinds()
    for family in ("isotherm", "rate_model", "rate_coefficient", "momentum", "dispersion", "heat_dispersion",
                   "internal_heat_transfer", "external_heat_transfer", "particle_heat_transfer",
                   "thermal_equilibrium", "bed_shape", "wall_material", "wall_boundary", "profile", "flow",
                   "pump", "pump_energy", "pump_efficiency"):
        assert kinds[family], family
    assert set(sk.isotherm_kinds()) <= set(kinds["isotherm"]) and "inert" in kinds["isotherm"]
    assert kinds["momentum"] == ["kozeny_carman", "ergun", "blake_kozeny"]
    assert kinds["flow"] == ["velocity", "volumetric_flow", "molar_flow", "mass_flow"]


def test_unknown_kinds_list_the_valid_ones():
    sim = sk.Simulation.new()
    sim.add_component("Nitrogen")
    ads = sim.add_adsorbent("5A")
    with pytest.raises(ValueError, match="langmuir"):
        ads.set_isotherm("not_an_isotherm", components=["Nitrogen"])
    with pytest.raises(ValueError, match="ldf2"):
        ads.set_rate_model("Nitrogen", "fickian")
    with pytest.raises(ValueError, match="cylinder"):
        sim.bed.set_shape("sphere", diameter=0.1)
    with pytest.raises(ValueError, match="ergun"):
        sim.add_layer("bed", composition={"5A": 1.0}, momentum="darcy")
    layer = sim.add_layer("bed", composition={"5A": 1.0})
    with pytest.raises(ValueError, match="yagi_kunii"):
        layer.set_heat_dispersion("magic")
    step = sim.add_step("Feed", time=10)
    with pytest.raises(ValueError, match="molar_flow"):
        step.bottom.set_streams("inlet", [sk.Stream("feed", flow=sk.Flow("litres", sk.constant(1.0)))])
    with pytest.raises(ValueError, match="inlet"):
        step.top.set_pressure("sideways", 1e5)
    with pytest.raises(ValueError, match="bed pressure"):
        step.top.set_pressure("outlet", sk.linear(1e5, start=2e5))
    with pytest.raises(ValueError, match="pressure"):
        sim.add_variable("p_feed", 1e5, category="pressures")
    with pytest.raises(ValueError, match="built-in"):
        sim.add_variable("T", 300.0, category="temperature")
    with pytest.raises(KeyError):
        ads.set_rate_model("Argon")
    with pytest.raises(TypeError):
        step.top.set_streams("outlet", ["not a stream"])


# ---- a deck from scratch ----------------------------------------------------------------------


def build_vsa():
    """A small two-component VSA that touches every builder operation."""
    sim = sk.Simulation.new(title="Builder test", author="tests")
    sim.add_variable("t_feed", "1 min", category="time", description="feed and evacuation time")
    sim.add_variable("t_blowdown", category="time", formula="t_feed / 3")
    sim.add_component("CarbonDioxide")
    sim.add_component("Nitrogen")
    sim.fluid.adsorbed_heat_capacity["CO2"] = "30.7 J/(mol*K)"

    ads = sim.add_adsorbent("13X", solid_density="1138 kg/m3", heat_capacity=900.0,
                            thermal_conductivity=0.63, particle_void_fraction=0.35)
    ads.set_isotherm("extended_dual_site_langmuir_c", {
        "CO2": {"m1": 2.768, "b1": 3.934e-7, "q1": "40.98 kJ/mol", "m2": 2.758, "b2": 1.256e-7, "q2": 34190.0},
        "N2": {"m1": 2.768, "b1": 3.134e-6, "q1": 15710.0, "m2": 2.758, "b2": 3.134e-6, "q2": 15720.0},
    })
    ads.set_rate_model("CO2", "ldf", "macropore", tortuosity=3.0, macropore_void_fraction=0.35)
    ads.set_rate_model("N2", "ldf", "constant", k=0.5)
    ads.heat_of_adsorption["CO2"] = "30.85 kJ/mol"
    ads.heat_of_adsorption["N2"] = 15930.0
    inert = sim.add_adsorbent("Beads", solid_density=2500.0, heat_capacity=800.0, thermal_conductivity=1.0,
                              particle_void_fraction=0.3)
    inert.set_isotherm("inert", components=["CO2", "N2"])

    sim.bed.set_shape("cylinder", diameter="3.2 cm")
    sim.bed.set_thermal_equilibrium("lte")
    sim.wall.set_material("ss316l")
    sim.wall.thickness = "3.1 mm"
    sim.wall.set_boundary("zero_flux")

    layer = sim.add_layer("13X", composition={"13X": 0.9, "Beads": 0.1}, momentum="kozeny_carman",
                          length="0.3 m", cells=20, bed_void_fraction=0.41, particle_diameter="1.5 mm")
    layer.set_dispersion("ruthven")
    layer.set_heat_dispersion("constant", heat_dispersion_coefficient=0.0903)
    layer.set_internal_heat_transfer("constant", internal_htc=8.6)
    layer.set_external_heat_transfer("constant", external_htc=10.0)

    sim.initial_conditions.pressure = "1 bar"
    sim.initial_conditions.temperature = 298.0
    sim.initial_conditions.wall_temperature = 298.0
    sim.initial_conditions.y["N2"] = 1.0
    sim.initial_conditions.y["CO2"] = 0.0

    feed = sim.add_step("Feed", time="t_feed")
    feed.bottom.set_streams("inlet", [
        sk.Stream("Feed inlet", flow=sk.velocity(sk.linear("8 cm/s", start="2 cm/s", time="5 s")),
                  y={"CO2": 0.15, "N2": 0.85}, temperature=sk.exponential(310.0, start=298.0, time=10.0)),
    ])
    product, purge = feed.top.set_streams("outlet", [
        sk.ValveStream("Product", pressure="1 bar", cv=10.0, xt=0.53),
        sk.Stream("Purge out", flow=sk.molar_flow(1e-4)),
    ])
    feed.add_energy_source(layer, power="-1 W")

    blowdown = sim.add_step("Blowdown", time="t_blowdown")
    blowdown.top.set_pressure("outlet", sk.exponential("0.2 bar"), y={"N2": 1.0})

    evacuation = sim.add_step("Evacuation", time="t_feed")  # connected to Feed: same duration
    evacuation.bottom.set_pressure("outlet", sk.exponential("0.05 bar"),
                                   pump=sk.Pump("vacuum_pump", "adiabatic", "vacuum_pump", eta_max=0.7, alpha=2.0,
                                                discharge_pressure="1 bar"))
    evacuation.top.set_streams("inlet", [
        sk.Stream("Purge in", flow=sk.molar_flow(1e-4), y={"N2": 1.0}, temperature=298.0),
    ])

    pressurisation = sim.add_step("Pressurisation", time=20.0)
    pressurisation.bottom.set_pressure("inlet", sk.linear("1 bar"), y={"CO2": 0.15, "N2": 0.85}, temperature=298.0)

    sim.connect(feed.top["Purge out"], evacuation.top["Purge in"])
    sim.kpi.track("CO2", feed=[feed.bottom, pressurisation.bottom], product=[evacuation.bottom])
    return sim, dict(feed=feed, blowdown=blowdown, evacuation=evacuation, product=product, purge=purge, layer=layer)


def test_from_scratch_structure():
    sim, parts = build_vsa()
    d = sim.describe()
    assert d["components"] == ["CarbonDioxide", "Nitrogen"]
    ads = {a["name"]: a for a in d["adsorbents"]}
    assert ads["13X"]["isotherms"] == [{"kind": "extended_dual_site_langmuir_c",
                                        "components": ["CarbonDioxide", "Nitrogen"]}]
    assert ads["13X"]["rate_models"]["Nitrogen"] == {"model": "ldf", "coefficient": "constant"}
    assert ads["Beads"]["isotherms"][0]["kind"] == "inert"
    assert d["bed"]["shape"] == "cylinder" and d["bed"]["wall_material"] == "ss316l"
    (layer,) = d["layers"]
    assert layer["momentum"] == "kozeny_carman" and layer["dispersion"] == "ruthven"
    assert sorted(f for _, f in layer["composition"]) == [0.1, 0.9]
    assert [s["name"] for s in d["steps"]] == ["Feed", "Blowdown", "Evacuation", "Pressurisation"]
    feed, blowdown, evac, press = d["steps"]
    assert feed["bottom"]["kind"] == "flow" and feed["bottom"]["direction"] == "inlet"
    assert [s["type"] for s in feed["top"]["streams"]] == ["valve", "flow"]
    assert feed["bottom"]["streams"][0]["flow"] == "velocity"
    assert feed["bottom"]["streams"][0]["profile"] == "linear"
    assert feed["bottom"]["streams"][0]["temperature_profile"] == "exponential"
    assert blowdown["bottom"]["kind"] == "closed"
    assert blowdown["top"]["profile"] == "exponential"
    assert evac["bottom"]["pump"] == {"kind": "vacuum_pump", "energy": "adiabatic", "efficiency": "vacuum_pump"}
    assert press["top"]["kind"] == "closed"
    assert len(d["connections"]) == 1
    assert d["kpis"] == [{"component": "CarbonDioxide",
                          "feed": [feed["bottom"]["streams"][0]["endpoint"], press["bottom"]["endpoint"]],
                          "product": [evac["bottom"]["endpoint"]], "recycle": []}]
    assert connections(sim) == {frozenset({"Feed/top/1", "Evacuation/top/0"})}

    assert d["variables"] == [
        {"name": "t_feed", "category": "time", "formula": "", "description": "feed and evacuation time"},
        {"name": "t_blowdown", "category": "time", "formula": "t_feed / 3", "description": ""},
    ]
    assert sim.variables["t_feed"] == 60.0
    assert sim.steps["Feed"].time == 60.0 and sim.get_text("step[Feed].time") == "t_feed"
    assert sim.steps["Blowdown"].time == pytest.approx(20.0)

    # values went through the registry, units converted
    assert sim.get("bed.diameter") == pytest.approx(0.032)
    assert sim.layers["13X"].particle_diameter == pytest.approx(1.5e-3)
    assert sim.layers["13X"].cells == 20
    assert sim.adsorbents["13X"].isotherm["CO2"].q1 == pytest.approx(40980.0)
    assert sim.adsorbents["13X"].kinetics["N2"].k == 0.5
    assert sim.fluid.adsorbed_heat_capacity["CO2"] == 30.7
    inlet = parts["feed"].bottom["Feed inlet"]
    assert inlet.velocity_linear_start == pytest.approx(0.02)
    assert inlet.velocity_linear_end == pytest.approx(0.08)
    assert inlet.temperature_exponential_end == 310.0
    assert parts["product"].valve.cv == 10.0
    assert parts["purge"].molar_flow == 1e-4
    pump = parts["evacuation"].bottom.pump
    assert (pump.eta_max, pump.alpha, pump.discharge_pressure) == (0.7, 2.0, 1e5)
    assert parts["feed"].energy_sources["13X"].power == -1.0
    assert sim.check()[0], sim.check()


def test_from_scratch_runs():
    sim, _ = build_vsa()
    r = sim.run(cycles=2)
    assert r.ok, r.message
    (kpi,) = sim.kpis(cycle=-1)
    assert kpi.component == "CarbonDioxide" and kpi.valid and 0 < kpi.recovery <= 1


def test_recycle_counts_against_recovery_not_purity():
    # N2 product leaves at the Feed top; the purge stream carries part of it back
    # into the bed during Evacuation. As recycle it lowers the net recovery and
    # leaves the purity alone.
    sim, parts = build_vsa()
    feed, evacuation = parts["feed"], parts["evacuation"]
    sim.kpi.track("N2", feed=[feed.bottom], product=[feed.top])
    assert sim.run(cycles=2).ok
    gross = {k.component: k for k in sim.kpis(cycle=-1)}["Nitrogen"]
    sim.kpi.track("N2", feed=[feed.bottom], product=[feed.top], recycle=[evacuation.top["Purge in"]])
    assert sim.describe()["kpis"][1]["recycle"] == [evacuation.top["Purge in"].id]
    net = {k.component: k for k in sim.kpis(cycle=-1)}["Nitrogen"]
    assert net.purity == pytest.approx(gross.purity, rel=1e-12)
    assert 0 < net.recovery < gross.recovery
    assert net.production_rate < gross.production_rate
    script = sk.to_script(sim)
    assert "recycle=[" in script


def test_from_scratch_round_trips_through_a_script():
    sim, _ = build_vsa()
    ns = {}
    exec(compile(sk.to_script(sim), "<vsa>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])


def test_blake_kozeny_momentum_builds_and_round_trips():
    sim, parts = build_vsa()
    layer = parts["layer"].set_momentum("blake_kozeny")
    assert sim.describe()["layers"][0]["momentum"] == "blake_kozeny"
    assert layer.momentum_model == "blake_kozeny"
    assert sim.get("layer[13X].momentum_model") == 2
    assert json.loads(sim.to_json())["layers"][0]["momentum_model"] == "blake_kozeny"
    copy = sk.Simulation.from_json(sim.to_json())
    assert copy.describe()["layers"][0]["momentum"] == "blake_kozeny"
    assert_same_deck(sim, copy)
    script = sk.to_script(sim)
    assert "momentum='blake_kozeny'" in script
    ns = {}
    exec(compile(script, "<blake_kozeny>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    # By registry name too, and back.
    sim["layer[13X].momentum_model"] = "ergun"
    assert sim.describe()["layers"][0]["momentum"] == "ergun"
    sim["layer[13X].momentum_model"] = "blake_kozeny"
    assert sim.describe()["layers"][0]["momentum"] == "blake_kozeny"
    assert sim.run(cycles=1).ok


def test_ruthven_dispersion_takes_no_diffusivity_and_round_trips():
    sim, parts = build_vsa()
    layer = parts["layer"]
    assert sim.describe()["layers"][0]["dispersion"] == "ruthven"
    # Each component's mixture-averaged D_m,i: no input on the layer.
    assert "molecular_diffusion_coefficient" not in layer.fields
    assert "component_diffusivity" not in layer.fields
    assert json.loads(sim.to_json())["layers"][0]["dispersion"] == {"kind": "ruthven"}  # no diffusivity
    copy = sk.Simulation.from_json(sim.to_json())
    assert copy.describe()["layers"][0]["dispersion"] == "ruthven"
    assert_same_deck(sim, copy)
    script = sk.to_script(sim)
    assert "set_dispersion('ruthven')" in script
    ns = {}
    exec(compile(script, "<ruthven>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    assert sim.run(cycles=1).ok
    layer = layer.set_dispersion("constant", dispersion_coefficient=1e-4)
    assert layer.dispersion_coefficient == 1e-4


def test_structured_layers_build_and_round_trip():
    """A monolith and a laminate layer: the kind API, the structured fields, the packed-bed
    values kept for a switch back, describe(), and the generated script."""
    kinds = sk.build_kinds()
    assert kinds["layer"] == ["packed", "monolith", "laminate"]
    assert kinds["channel_shape"] == ["square", "circular"]
    sim, parts = build_vsa()
    layer = parts["layer"]
    layer.particle_shape = "cylinder"  # a packed-bed value the monolith keeps, unlisted
    layer.bed_void_fraction = 0.37
    layer = layer.set_kind("monolith", channel_shape="circular", cell_density="400 1/in2",
                           wall_thickness="0.2 mm", washcoat_thickness=2e-5)
    assert "bed_void_fraction" not in layer.fields and "particle_shape" not in layer.fields
    assert layer.channel_shape == "circular" and layer.cell_density == pytest.approx(400 / 0.0254**2)
    assert layer.wall_thickness == pytest.approx(2e-4)
    described = sim.describe()["layers"][0]
    assert (described["kind"], described["channel_shape"], described["dispersion"]) == ("monolith", "circular",
                                                                                         "taylor_aris")
    sheets = sim.add_layer("Sheets", composition={"Beads": 1.0}, kind="laminate", length=0.05, cells=5,
                           sheet_thickness="0.5 mm", gap="0.4 mm", entrance_effects=True)
    assert sheets.gap == pytest.approx(4e-4) and sheets.entrance_effects is True
    assert "channel_shape" not in sheets.fields and "cell_density" not in sheets.fields
    with pytest.raises(AttributeError):
        sim.add_layer("Bad", kind="laminate", bed_void_fraction=0.4)  # a packed-bed field on a laminate
    sim.edit.remove_layer(sim.layers["Bad"].id)
    with pytest.raises(ValueError, match="layer kind"):
        sheets.set_kind("honeycomb")
    ok, message = sim.check()
    assert ok, message

    copy = sk.Simulation.from_json(sim.to_json())
    assert_same_deck(sim, copy)
    script = sk.to_script(sim)
    assert "set_kind('monolith', channel_shape='circular'" in script
    assert "set_kind('laminate'" in script
    ns = {}
    exec(compile(script, "<structured>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])

    # A switch back to packed restores the packed-bed values.
    layer = layer.set_kind("packed")
    assert layer.particle_shape == "cylinder" and layer.bed_void_fraction == 0.37
    assert "cell_density" not in layer.fields
    assert sim.describe()["layers"][0]["dispersion"] == "constant"


def test_layer_fractions_as_expressions_build_and_round_trip():
    """Mass fractions written as x and 1 - x over a deck variable: the builder,
    the registry, describe(), the generated script and a sweep over x."""
    sim, parts = build_vsa()
    sim.add_variable("x", 0.9)
    layer = parts["layer"].set_composition({"13X": "x", "Beads": "1 - x"})
    assert sim.get_text("layer[13X].mass_fraction[Beads]") == "1 - x"
    assert sim.get("layer[13X].mass_fraction[13X]") == 0.9
    described = sim.describe()["layers"][0]
    assert described["composition"] == [(1, 0.9), (2, 1 - 0.9)]
    assert described["composition_expressions"] == {1: "x", 2: "1 - x"}
    ok, message = sim.check()
    assert ok, message
    copy = sk.Simulation.from_json(sim.to_json())
    assert_same_deck(sim, copy)
    script = sk.to_script(sim)
    assert "composition={'13X': 'x', 'Beads': '1 - x'}" in script
    ns = {}
    exec(compile(script, "<blend_x>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    # A sweep over x moves both fractions; numbers still work.
    sim["variable[x]"] = 0.7
    assert layer.composition["Beads"] == pytest.approx(0.3)
    sim["layer[13X].mass_fraction[Beads]"] = "2 * x"
    ok, message = sim.check()
    assert not ok and "(x = 0.7, 2 * x = 1.4) sum to 2.1" in message, message
    parts["layer"].set_composition({"13X": 0.8, "Beads": 0.2})
    assert sim.get_text("layer[13X].mass_fraction[Beads]") == "0.2"


def test_constant_gas_properties_and_isosteric_rt_build_and_round_trip():
    sim, _ = build_vsa()
    fl = sim.fluid
    assert fl.gas_heat_capacity_mode == "ideal_gas" and fl.viscosity_mode == "polynomial"
    fl.gas_heat_capacity_mode = "coolprop"  # the former name of ideal_gas is still accepted
    assert fl.gas_heat_capacity_mode == "ideal_gas"
    assert fl.gas_heat_capacity["N2"] == pytest.approx(29.12)  # seeded (Cp0 at 25 degC), unused until "constant"
    assert fl.gas_heat_capacity["CO2"] == pytest.approx(37.14)
    fl.gas_heat_capacity_mode = "constant"
    fl.gas_heat_capacity["CO2"] = "30.7 J/(mol*K)"
    fl.gas_heat_capacity["N2"] = 30.7
    fl.viscosity_mode = "constant"
    fl.viscosity = "1.72e-5 Pa*s"
    assert fl.thermal_conductivity_mode == "polynomial"
    fl.thermal_conductivity_mode = "constant"
    fl.thermal_conductivity = "0.04 W/(m*K)"
    fl.heat_of_adsorption_convention = "isosteric_rt"
    assert fl.viscosity == pytest.approx(1.72e-5)
    assert sim.get("fluid.heat_of_adsorption_convention") == 2
    copy = sk.Simulation.from_json(sim.to_json())
    assert copy.fluid.gas_heat_capacity_mode == "constant"
    assert copy.fluid.gas_heat_capacity["CO2"] == pytest.approx(30.7)
    assert copy.fluid.viscosity_mode == "constant"
    assert copy.fluid.thermal_conductivity_mode == "constant"
    assert copy.fluid.thermal_conductivity == pytest.approx(0.04)
    assert copy.fluid.heat_of_adsorption_convention == "isosteric_rt"
    assert_same_deck(sim, copy)
    script = sk.to_script(sim)
    assert "fluid.gas_heat_capacity['CarbonDioxide'] = " in script and "fluid.viscosity_mode = 'constant'" in script
    ns = {}
    exec(compile(script, "<constant_gas_properties>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    assert sim.run(cycles=1).ok


def test_constant_macropore_diffusivity_builds_and_round_trips():
    sim, _ = build_vsa()
    ads = sim.adsorbents["13X"]
    for kind in ("macropore", "macropore_capacity", "macropore_knudsen"):
        ads = ads.set_rate_model("CO2", "ldf", kind, tortuosity=3.0, macropore_void_fraction=0.35)
        assert ads.kinetics["CO2"].molecular_diffusion_coefficient == 0.0  # default: from T and P
        ads = ads.set_rate_model("CO2", "ldf", kind, tortuosity=3.0, macropore_void_fraction=0.35,
                                 molecular_diffusion_coefficient=1.6e-5)
        kn = ads.kinetics["CO2"]
        assert kn.molecular_diffusion_coefficient == pytest.approx(1.6e-5)
        path = kn.path("molecular_diffusion_coefficient")
        assert path.endswith("kinetics[CarbonDioxide].molecular_diffusion_coefficient")
        sim[path] = "0.16 [cm**2/s]"
        assert sim.get(path) == pytest.approx(1.6e-5)
        with pytest.raises(ValueError):
            kn.molecular_diffusion_coefficient = 2 * sk.ureg.bar
        assert '"molecular_diffusion_coefficient"' in sim.to_json()
        copy = sk.Simulation.from_json(sim.to_json())
        assert copy.adsorbents["13X"].kinetics["CO2"].molecular_diffusion_coefficient == pytest.approx(1.6e-5)
        assert_same_deck(sim, copy)
        script = sk.to_script(sim)
        assert "molecular_diffusion_coefficient=" in script
        ns = {}
        exec(compile(script, f"<{kind}>", "exec"), ns)
        assert_same_deck(sim, ns["sim"])
    assert sim.run(cycles=1).ok


def test_knudsen_alone_builds_and_round_trips():
    # resistances=[...] keeps molecular diffusion on with macropore (the form
    # before it had a switch); Knudsen alone switches it off after, and the
    # script writer does the same.
    sim, _ = build_vsa()
    ads = sim.adsorbents["13X"]
    ads = ads.set_rate_model("CO2", "ldf", "series_resistance", resistances=["macropore", "knudsen"],
                             tortuosity=3.0, macropore_void_fraction=0.35, pore_radius=2e-9)
    assert ads.kinetics["CO2"].resistances.molecular is True
    ads = ads.set_rate_resistance("CO2", "molecular", False)
    kn = ads.kinetics["CO2"]
    assert kn.resistances.molecular is False and kn.resistances.knudsen is True
    assert "molecular_diffusion_coefficient" not in kn.fields
    with pytest.raises(ValueError):
        ads.set_rate_resistance("CO2", "knudsen", False)  # the macropore term needs one of the two
    saved = json.loads(sim.to_json())["adsorbents"][0]["kinetics"]["CarbonDioxide"]["coefficient"]
    assert saved["resistances"]["molecular"] is False
    script = sk.to_script(sim)
    assert "'molecular', False" in script
    ns = {}
    exec(compile(script, "<knudsen_alone>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    # A set without macropore switches molecular and knudsen off with it.
    ads = ads.set_rate_model("CO2", "ldf", "series_resistance", resistances=["lumped"])
    assert ads.kinetics["CO2"].resistances.lumped is True
    assert "molecular" not in ads.kinetics["CO2"].resistances.fields
    assert sim.run(cycles=1).ok


def test_surface_diffusion_builds_and_round_trips():
    # Surface diffusion refines the macropore term; a dual-rate slow site keeps
    # its own surface switch through the script writer.
    sim, _ = build_vsa()
    ads = sim.adsorbents["13X"]
    ads = ads.set_rate_model("CO2", "dual_rate_ldf", "series_resistance", resistances=["macropore", "surface"],
                             capacity_factor_mode="slope", split=0.6, tortuosity=3.0, macropore_void_fraction=0.35,
                             surface_diffusivity=2e-9, surface_activation_energy=1.2e4)
    kn = ads.kinetics["CO2"]
    assert kn.resistances.surface is True and kn.resistances.molecular is True
    assert kn.surface_diffusivity == pytest.approx(2e-9)
    assert kn.surface_activation_energy == pytest.approx(1.2e4)
    # The fast site without surface diffusion (to_script writes only the leaves
    # of enabled terms, so its values go back to the defaults first); the slow
    # site keeps it, with its own values.
    kn.surface_diffusivity = 1e-10
    kn.surface_activation_energy = 0.0
    ads = ads.set_rate_resistance("CO2", "surface", False)
    kn = ads.kinetics["CO2"]
    assert kn.resistances.surface is False
    assert "surface_diffusivity" not in kn.fields
    assert kn.slow_resistances.surface is True
    kn.slow_surface_diffusivity = 5e-9
    kn.slow_surface_activation_energy = 1.2e4
    script = sk.to_script(sim)
    assert "'surface', True, site='slow'" in script
    ns = {}
    exec(compile(script, "<surface>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    copy = ns["sim"].adsorbents["13X"].kinetics["CO2"]
    assert copy.slow_resistances.surface is True and copy.resistances.surface is False
    assert copy.slow_surface_diffusivity == pytest.approx(5e-9)
    assert copy.slow_surface_activation_energy == pytest.approx(1.2e4)
    # Surface needs macropore.
    ads = ads.set_rate_model("CO2", "ldf", "series_resistance", resistances=["lumped"])
    with pytest.raises(ValueError):
        ads.set_rate_resistance("CO2", "surface", True)
    assert sim.run(cycles=1).ok


def test_log_linear_profiles_build_and_round_trip():
    sim, parts = build_vsa()
    press = sim.steps["Pressurisation"]
    press.bottom.set_pressure("inlet", sk.log_linear("1 bar"), y={"CO2": 0.15, "N2": 0.85}, temperature=298.0)
    parts["feed"].bottom.set_streams("inlet", [
        sk.Stream("Feed inlet", flow=sk.velocity(sk.log_linear("8 cm/s", start="2 cm/s", time="5 s")),
                  y={"CO2": 0.15, "N2": 0.85}, temperature=sk.log_linear(310.0, start=298.0, time=10.0)),
    ])
    d = {s["name"]: s for s in sim.describe()["steps"]}
    assert d["Pressurisation"]["bottom"]["profile"] == "log_linear"
    assert d["Feed"]["bottom"]["streams"][0]["profile"] == "log_linear"
    assert d["Feed"]["bottom"]["streams"][0]["temperature_profile"] == "log_linear"
    assert press.bottom.pressure_log_linear_end == pytest.approx(1e5)
    inlet = parts["feed"].bottom["Feed inlet"]
    assert inlet.velocity_log_linear_start == pytest.approx(0.02)
    assert inlet.velocity_log_linear_time == pytest.approx(5.0)
    assert inlet.temperature_log_linear_end == 310.0
    script = sk.to_script(sim)
    assert "sk.log_linear(" in script
    ns = {}
    exec(compile(script, "<log_linear>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    assert sim.run(cycles=1).ok


def test_pressure_ramp_time_and_exponential_factor_build_and_round_trip():
    sim, parts = build_vsa()
    press = sim.steps["Pressurisation"]
    # A 5 s ramp inside the 20 s pressurisation, then hold; a sharper blowdown.
    press.bottom.set_pressure("inlet", sk.linear("1 bar", time="5 s"), y={"CO2": 0.15, "N2": 0.85},
                              temperature=298.0)
    sim.steps["Blowdown"].top.set_pressure("outlet", sk.exponential("0.2 bar", factor=1000), y={"N2": 1.0})
    assert press.bottom.pressure_linear_use_step_time is False
    assert press.bottom.pressure_linear_time == pytest.approx(5.0)
    assert sim.steps["Blowdown"].top.pressure_exponential_factor == pytest.approx(1000.0)
    assert sim.steps["Blowdown"].top.pressure_exponential_use_step_time is True
    script = sk.to_script(sim)
    assert "time=" in script and "factor=" in script
    ns = {}
    exec(compile(script, "<ramp_time>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    assert sim.run(cycles=1).ok
    with pytest.raises(ValueError, match="exponential"):
        press.bottom.set_pressure("inlet", sk.Profile("linear", 1e5, factor=10.0))
    press.bottom.set_pressure("inlet", sk.linear("1 bar", time="25 s"), y={"CO2": 0.15, "N2": 0.85},
                              temperature=298.0)
    ok, message = sim.check()
    assert not ok and "longer than the step" in message


def test_structure_edits_replace_what_was_there():
    sim, parts = build_vsa()
    feed = parts["feed"]
    feed.top.set_closed()
    d = sim.describe()
    assert d["steps"][0]["top"]["kind"] == "closed"
    assert d["connections"] == []  # the connected stream went with the end
    ads = sim.adsorbents["13X"]
    ads.set_isotherm("henry", {"N2": {"k": 1e-4, "Q": 15000.0}})
    kinds = {i["kind"]: i["components"] for i in sim.describe()["adsorbents"][0]["isotherms"]}
    assert kinds == {"extended_dual_site_langmuir_c": ["CarbonDioxide"], "henry": ["Nitrogen"]}
    assert sim.adsorbents["13X"].isotherm["N2"].k == 1e-4
    parts["layer"].set_momentum("ergun")
    assert sim.describe()["layers"][0]["momentum"] == "ergun"
    parts["evacuation"].bottom.set_pump(None)
    assert sim.describe()["steps"][2]["bottom"]["pump"] is None


DOCS = Path(__file__).resolve().parents[2] / "docs" / "python.md"


@pytest.mark.skipif(not DOCS.is_file(), reason="docs/ not found (not a repository checkout)")
def test_the_documented_example_runs():
    section = DOCS.read_text(encoding="utf-8").split("## Building a simulation in Python", 1)[1]
    code = section.split("```python\n", 1)[1].split("```", 1)[0]
    ns = {}
    exec(code.replace("number_of_cycles = 50", "number_of_cycles = 1"), ns)
    assert ns["result"].ok, ns["result"].message
    (kpi,) = ns["sim"].kpis(cycle=-1)
    assert kpi.valid and kpi.energy_consumption > 0  # the vacuum pump counts
    assert kpi.electrical_energy == kpi.energy_consumption


def test_objects_held_in_variables_follow_structural_edits():
    sim, parts = build_vsa()
    bed, feed, layer = sim.bed, parts["feed"], parts["layer"]
    sim.bed.set_shape("square", width="5 cm")
    assert bed.width == pytest.approx(0.05) and "diameter" not in bed.fields
    blowdown_top = parts["blowdown"].top
    blowdown_top.set_streams("outlet", [sk.Stream("Vent", flow=sk.velocity(0.01))])
    assert blowdown_top["Vent"].velocity == 0.01
    layer.set_dispersion("constant", dispersion_coefficient=1e-4)
    assert layer.dispersion_coefficient == 1e-4
    assert feed.energy_sources["13X"].power == -1.0


# ---- the example decks, rebuilt -------------------------------------------------------------


@pytest.mark.parametrize("example", sk.examples.ALL, ids=lambda e: e.name)
def test_every_example_round_trips_through_to_script(example):
    deck = example.load()
    ns = {}
    exec(compile(sk.to_script(deck), example.name, "exec"), ns)
    assert_same_deck(deck, ns["sim"])


@pytest.mark.parametrize("name", RUN_CHECKED)
def test_generated_scripts_run_like_their_decks(name):
    deck = sk.examples.get(name).load()
    ns = {}
    exec(compile(sk.to_script(deck), name, "exec"), ns)
    assert_same_run(deck, ns["sim"], cycles=min(2, deck.cycle.number_of_cycles))


# ---- pump-driven streams, buffer tanks, experimental data ----------------------------


def test_pump_stream_sets_the_flow_from_the_power():
    from skarstrom import ureg as u

    sim = sk.examples.Perez2019_A.load()
    feed, evac = sim.steps["Feed"], sim.steps["Evacuation"]
    (vac,) = evac.bottom.set_streams("outlet", [
        sk.PumpStream("Vacuum pump", power=40 * u.W,
                      pump=sk.Pump(efficiency_model="vacuum_pump", eta_max=0.7, alpha=19.55,
                                   discharge_pressure=1 * u.bar)),
    ])
    assert vac.power == 40.0 and vac.pump.eta_max == 0.7 and vac.pump.discharge_pressure == 1e5
    st = sim.describe()["steps"][2]["bottom"]["streams"][0]
    assert st["type"] == "pump" and st["power"] == "constant"
    assert st["pump"] == {"kind": "vacuum_pump", "energy": "isothermal", "efficiency": "vacuum_pump"}
    sim.kpi.track("CO2", feed=[feed.bottom], product=[vac])
    r = sim.run(cycles=2)
    assert r.ok, r.message
    out = sim.endpoint_series(vac.id, "molar_flow_rate")
    assert np.all(out.values < 0) and out.values.min() < -1e-5  # gas leaves through the bottom
    (kpi,) = sim.kpis(cycle=-1)
    assert kpi.valid and kpi.energy_consumption > 0

    rebuilt = {}
    exec(compile(sk.to_script(sim), "<pump>", "exec"), rebuilt)
    assert_same_deck(sim, rebuilt["sim"])


def test_pump_stream_with_a_power_polynomial():
    sim = sk.examples.Perez2019_A.load()
    (vac,) = sim.steps["Evacuation"].bottom.set_streams("outlet", [
        sk.PumpStream("Vacuum pump", power=sk.polynomial_power(a=20.0, b=1e-3), pump=sk.Pump(efficiency=0.6)),
    ])
    assert (vac.power_poly_a, vac.power_poly_b, vac.power_poly_f) == (20.0, 1e-3, 0.0)
    assert vac.pump.efficiency == 0.6
    assert sim.describe()["steps"][2]["bottom"]["streams"][0]["power"] == "polynomial"
    sim.kpi.track("CO2", feed=[sim.steps["Feed"].bottom], product=[vac])
    assert sim.check()[0], sim.check()
    with pytest.raises(ValueError, match="always has a pump"):
        vac.set_pump(None)
    rebuilt = {}
    exec(compile(sk.to_script(sim), "<poly>", "exec"), rebuilt)
    assert_same_deck(sim, rebuilt["sim"])


def test_buffer_tank_feeds_an_inlet_from_another_steps_product():
    from skarstrom import ureg as u

    sim = sk.examples.Perez2019_A.load()
    product = sim.steps["Feed"].top                       # the N2 product outlet
    press = sim.steps["Pressurisation"].bottom
    assert press.buffer_tank is None
    press.set_buffer_tank(product, percentage=40 * u.percent)
    tank = sim.steps["Pressurisation"].bottom.buffer_tank
    assert tank.percentage == pytest.approx(40.0) and tank.source.id == product.id
    assert sim.describe()["steps"][3]["bottom"]["buffer_tank"] == product.id
    with pytest.raises(ValueError, match="only an inlet"):
        sim.steps["Blowdown"].top.set_buffer_tank(product)
    assert sim.run(cycles=2).ok

    rebuilt = {}
    script = sk.to_script(sim)
    assert ".set_buffer_tank(" in script
    exec(compile(script, "<tank>", "exec"), rebuilt)
    assert_same_deck(sim, rebuilt["sim"])

    sim.steps["Pressurisation"].bottom.set_buffer_tank(None)
    assert sim.steps["Pressurisation"].bottom.buffer_tank is None


def test_experimental_data_is_stored_in_the_deck(tmp_path):
    sim = sk.examples.Ward2022_Q100ccm.load()
    sim.experimental_data.clear()
    assert len(sim.experimental_data) == 0
    csv = tmp_path / "outlet.csv"
    csv.write_text("time [s],y_CO2 [-]\n0,0\n1000,0.2\n2000,0.9\n3000,1.0\n")
    s = sim.experimental_data.load_csv(csv)
    assert s.name == "outlet" and s.x_label == "time [s]" and list(s.y) == [0, 0.2, 0.9, 1.0]
    sim.experimental_data.add("T at 7 cm", [0, 60], [291.4, 300.0], "time [s]", "T [K]")
    assert sim.experimental_data.names() == ["outlet", "T at 7 cm"]

    copy = sk.Simulation.from_json(sim.to_json())          # saved with the deck
    assert copy.experimental_data["T at 7 cm"].y.tolist() == [291.4, 300.0]

    assert sim.run().ok
    y = sim.series("mole_fraction", "CarbonDioxide", location="top", cycle=0)
    fit = sim.experimental_data["outlet"].compare(y.time, y.values)
    assert fit["points"] == 4 and 0 <= fit["nrmse"] < 1
    sim.experimental_data.remove("outlet")
    assert "outlet" not in sim.experimental_data and len(sim.experimental_data) == 1


def test_double_exponential_pressure_and_capacity_factor_build_and_round_trip():
    """The Perez 2019 forms: a two-term exponential evacuation pressure and the
    capacity-factor macropore coefficient (SI Eqs. S4 and the evacuation profile)."""
    sim = sk.examples.Perez2019_A.load()
    evac = sim.steps["Evacuation"]
    evac.bottom.set_pressure("outlet", sk.double_exponential("3.2 kPa", rate_1=0.019, rate_2=0.101, weight=0.3),
                             y={"CarbonDioxide": 0.0, "Nitrogen": 1.0}, temperature=298.0)
    assert evac.bottom.pressure_double_exponential_end == pytest.approx(3200.0)
    assert evac.bottom.pressure_double_exponential_rate_1 == pytest.approx(0.019)
    assert evac.bottom.pressure_double_exponential_weight == pytest.approx(0.3)
    ads = sim.adsorbents[0]
    ads.set_rate_model("CarbonDioxide", "ldf", "macropore_capacity", tortuosity=3.0, macropore_void_fraction=0.35)
    assert ads.kinetics["CarbonDioxide"].concentration_floor == pytest.approx(1e-3)
    assert "macropore_capacity" in sk.build_kinds()["rate_coefficient_preset"]
    d = {s["name"]: s for s in sim.describe()["steps"]}
    assert d["Evacuation"]["bottom"]["profile"] == "double_exponential"
    script = sk.to_script(sim)
    assert "sk.double_exponential(" in script and "macropore_capacity" in script
    ns = {}
    exec(compile(script, "<double_exponential>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])
    result = sim.run(cycles=1)
    assert result.ok, result.message
    k = sim.series("mass_transfer_coefficient", "CarbonDioxide", location="bottom")
    import numpy as np
    assert np.all(np.isfinite(k.values)) and np.all(k.values >= 0.0)


def test_iast_mixing_rule_builds_describes_and_round_trips():
    """The per-adsorbent mixing rule: a builder call, a registry field, the
    describe() output, and the generated script."""
    sim = sk.examples.Perez2019_A.load()
    ads = sim.adsorbents[0]
    assert ads.mixing_rule == "none"
    assert sk.build_kinds()["mixing_rule"] == ["none", "iast"]
    assert "set_mixing_rule" not in sk.to_script(sim)

    ads = ads.set_mixing_rule("iast")
    assert ads.mixing_rule == "iast"
    assert sim.describe()["adsorbents"][0]["mixing_rule"] == "iast"
    script = sk.to_script(sim)
    assert ".set_mixing_rule('iast')" in script
    ns = {}
    exec(compile(script, "<iast>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])

    ads.mixing_rule = "none"
    assert sim.describe()["adsorbents"][0]["mixing_rule"] == "none"
    with pytest.raises(ValueError, match="iast"):
        ads.set_mixing_rule("rast")


def test_evaluate_iast_equal_capacity_langmuir_is_extended_langmuir():
    """The textbook identity behind the IAST tests: equal-capacity Langmuir
    isotherms under IAST give the extended Langmuir loadings."""
    m, P, T = 3.2, 2e5, 300.0
    R = 8.31446261815324
    params = [{"m1": m, "b1": 2e-9, "q1": 2.5e4}, {"m1": m, "b1": 3e-10, "q1": 1.8e4}]
    y = [0.15, 0.85]
    q = sk.evaluate_iast(["single_site_langmuir_p"] * 2, params, pressure=P, temperature=T, mole_fraction=y)
    B = [p["b1"] * np.exp(p["q1"] / (R * T)) for p in params]
    denominator = 1 + sum(b * P * yi for b, yi in zip(B, y))
    expected = [m * b * P * yi / denominator for b, yi in zip(B, y)]
    np.testing.assert_allclose(q, expected, rtol=1e-10)

    # Mixed kinds and an inert carrier; the inert loads nothing and each
    # adsorbing component loads less than it would alone at its partial pressure.
    kinds = ["toth", "dual_site_langmuir_p", "inert"]
    params = [{"q_sat": 4.0, "b": 2e-5, "v": 0.6},
              {"m1": 2.0, "b1": 3e-9, "q1": 2.5e4, "m2": 1.5, "b2": 1e-10, "q2": 3e4}, {}]
    y = [0.3, 0.3, 0.4]
    q = sk.evaluate_iast(kinds, params, pressure=P, temperature=T, mole_fraction=y)
    assert q[2] == 0.0
    for i in range(2):
        alone = sk.evaluate_isotherm(kinds[i], params[i], pressure=P, temperature=T, mole_fraction=y[i])[0]
        assert 0.0 < q[i] < alone

    with pytest.raises(ValueError, match="unknown parameter"):
        sk.evaluate_iast(["sips", "sips"], [{"q_sat": 4.0, "nope": 1.0}, {}], pressure=P, temperature=T,
                         mole_fraction=[0.5, 0.5])
    with pytest.raises(ValueError, match="one entry per component"):
        sk._core.evaluate_iast(["sips", "sips"], [{}], P, T, [0.5, 0.5])


def test_thermal_energy_and_cooling_duty_of_a_tsa_deck():
    # As shipped, a heating medium heats (Heating) and cools (Cooling) the column.
    sim = sk.examples.Illustrative_TSA_13X.load()
    result = sim.run(cycles=1)
    assert result.ok, result.message
    (k,) = sim.kpis(cycle=-1)
    assert k.valid and k.thermal_energy > 0 and k.cooling_duty > 0  # a heating and a cooling step
    assert len(k.step_thermal_energy) == len(k.step_cooling_duty) == len(sim.steps)
    assert sum(k.step_thermal_energy) == pytest.approx(k.thermal_energy, rel=1e-12)
    assert sum(k.step_cooling_duty) == pytest.approx(k.cooling_duty, rel=1e-12)
    names = [s.name for s in sim.steps]
    assert k.step_thermal_energy[names.index("Heating")] == pytest.approx(k.thermal_energy, rel=1e-12)
    assert k.step_cooling_duty[names.index("Cooling")] == pytest.approx(k.cooling_duty, rel=1e-12)

    # The same cycle heated and cooled by energy sources: the heat supplied and
    # removed are 30 W and 12 W over their steps' times.
    sim = sk.examples.Illustrative_TSA_13X.load()
    sim.steps["Heating"].medium.enabled = False
    sim.steps["Cooling"].medium.enabled = False
    sim.steps["Heating"].add_energy_source("13X", power=30)
    sim.steps["Cooling"].add_energy_source("13X", power=-12)
    result = sim.run(cycles=1)
    assert result.ok, result.message
    (k,) = sim.kpis(cycle=-1)
    t = {s.name: sim.get(f"step[{s.id}].time") for s in sim.steps}
    heat = k.step_thermal_energy[names.index("Heating")]
    cool = k.step_cooling_duty[names.index("Cooling")]
    assert heat / cool == pytest.approx((30 * t["Heating"]) / (12 * t["Cooling"]), rel=1e-9)
    d = k.as_dict()
    assert {"thermal_energy", "cooling_duty", "step_thermal_energy", "step_cooling_duty"} <= set(d)



def test_legacy_yagi_kunii_layer_is_named():
    # An old deck's legacy heat dispersion kind is named, not mistaken for the
    # kind at its index in the offered list. (Illustrative_Diluted_Bed keeps
    # yagi_kunii; the Ward decks moved to the paper's constant K_z.)
    sim = sk.examples.Illustrative_Diluted_Bed.load()
    assert {layer["heat_dispersion"] for layer in sim.describe()["layers"]} == {"yagi_kunii"}
    assert "yagi_kunii" not in sk.build_kinds()["heat_dispersion"]
    assert {"krupiczka", "zehner_schlunder"} <= set(sk.build_kinds()["heat_dispersion"])


def test_legacy_holman_layer_is_named():
    # holman is not offered, but a deck that uses it is named, its script
    # builds it again, and the kinds after it keep their names.
    sim = sk.examples.Ward2022_Q100ccm.load()
    assert {layer["external_heat_transfer"] for layer in sim.describe()["layers"]} == {"holman"}
    assert "set_external_heat_transfer('holman'" in sk.to_script(sim).replace('"', "'")
    offered = sk.build_kinds()["external_heat_transfer"]
    assert "holman" not in offered
    layer = sim.layers[0]
    for kind in [*offered, "holman"]:
        layer.set_external_heat_transfer(kind)
        assert sim.describe()["layers"][0]["external_heat_transfer"] == kind


def test_valve_stream_law_and_liquid_kpi_outputs():
    sim = sk.examples.Perez2019_A.load()
    step = sim.steps[0]
    step.top.set_streams("outlet", [sk.ValveStream("Vent", pressure=1e5, cv=1.0, law="liquid_isa")])
    eid = step.top[0].id
    assert sim.get_text(f"endpoint[{eid}].valve.law") == "1"
    assert ", law='liquid_isa'" in sk.to_script(sim)
    for name in ("bed_volumes_treated", "bv10", "bv50", "carbon_use_rate"):
        assert name in sk.sensitivity.kpi_names()


@pytest.mark.parametrize("temperature", [
    400.0,
    sk.linear(400, start=300, time=60),
    sk.exponential(420, start=300, time=60, factor=50),
    sk.log_linear(400, start=300, time=60),
    sk.double_exponential(400, 0.1, 0.01, 0.4, start=300),
])
def test_heating_medium_builds_and_round_trips(temperature):
    sim, parts = build_vsa()
    evacuation = parts["evacuation"]
    evacuation.set_heating_medium(temperature, heat_transfer_coefficient=250, exchanger_area_per_volume=20,
                                  exchanger_heat_transfer_coefficient=50)
    view = sim.deck_view()["steps"][evacuation._index]["heating_medium"]
    assert view["enabled"]
    kind = temperature.kind if isinstance(temperature, sk.Profile) else "constant"
    assert view["temperature_profile"] == kind
    base = f"step[{evacuation._id}].medium"
    assert sim.get(f"{base}.heat_transfer_coefficient") == 250
    if kind == "constant":
        assert sim.get(f"{base}.temperature") == 400
    else:
        assert sim.get(f"{base}.temperature_{kind}_end") == temperature.value
        assert sim.get(f"{base}.temperature_{kind}_start") == 300
    script = sk.to_script(sim)
    assert "set_heating_medium(" in script
    ns = {}
    exec(compile(script, "<medium>", "exec"), ns)
    assert_same_deck(sim, ns["sim"])


def test_heating_medium_can_be_switched_off():
    sim, parts = build_vsa()
    feed = parts["feed"]
    feed.set_heating_medium(sk.linear(400, start=300, time=60), heat_transfer_coefficient=100)
    feed.set_heating_medium(enabled=False)
    assert not sim.deck_view()["steps"][feed._index]["heating_medium"]["enabled"]
    assert "set_heating_medium(" not in sk.to_script(sim)
    with pytest.raises(TypeError, match="unknown heating medium field"):
        feed.set_heating_medium(400, htc=5)
    with pytest.raises(ValueError, match="profile"):
        feed.set_heating_medium(sk.Profile("cubic", 400))


def test_describe_stream_types_are_the_kind_table_tags():
    """Every stream `type` of describe() is a tag of the `stream` kind table, as in the deck view."""
    import skarstrom
    tags = {k["tag"] for k in skarstrom.model_kinds()["stream"]}
    assert {"flow", "valve", "pump"} <= tags
    seen = set()
    for ex in (skarstrom.examples.Perez2019_A, skarstrom.examples.Ward2022_Q100ccm):
        for step in ex.load().describe()["steps"]:
            for end in ("bottom", "top"):
                for st in step[end].get("streams", []):
                    assert st["type"] in tags
                    seen.add(st["type"])
    assert "flow" in seen
