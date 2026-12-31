"""KPI quadratures: the reported KPIs are integrated by IDAS alongside the
solution; the trapezoid KPIs are kept beside them (trapezoid_*), with the
cycle mole-balance error of each."""
import math

import pytest

import skarstrom as sk
from deck_compare import without_lines

FIELDS = ["purity", "recovery", "productivity_mass", "productivity_volume", "production_rate"]


def test_trapezoid_kpis_sit_beside_the_reported_kpis():
    sim = sk.examples.Perez2019_A.load()
    for layer in sim.layers:
        layer.cells = 20
    result = sim.run(cycles=2)
    assert result.ok, result.message
    for k in sim.kpis():
        d = k.as_dict()
        for name in FIELDS:
            assert d["trapezoid_" + name] == pytest.approx(d[name], rel=1e-4), name
        assert "trapezoid_energy_consumption" in d
        assert "quadrature_purity" not in d
        assert abs(k.mass_balance_error) < 1e-6  # component flows on the face basis
        assert math.isfinite(k.trapezoid_mass_balance_error)


@pytest.mark.parametrize("name, vent_gas, expect_inflow", [("Perez2019_A", True, False), ("Perez2019_B", True, False),
                                                           ("Perez2019_C1", True, False), ("Perez2019_D1", True, False),
                                                           ("Perez2019_D1", False, True)])
def test_uncounted_inflow_diagnostic(name, vent_gas, expect_inflow):
    """Gross CO2 inflow through unconnected endpoints that are not feed or recycle: negligible
    (about 1e-6 of the feed, a start-of-step transient at the Feed outlet) for the Perez 2019 A,
    B and C1 decks. D1's vent valves back-feed, but their gas is N2, so no CO2 enters there.
    With the vents' composition all zero (`vent_gas` False) the back-fed gas is the bed-end gas,
    and about 0.4 % of the CO2 feed enters through them."""
    sim = without_lines(getattr(sk.examples, name))
    # Start from a feed-loaded bed (the decks start from N2, as the rig did): in two cycles
    # from N2 the top of the bed holds no CO2, so the vents could back-feed none.
    sim["initial.y[CarbonDioxide]"] = 0.15
    sim["initial.y[Nitrogen]"] = 0.85
    if not vent_gas:
        for endpoint in (2, 5):  # the Feed 1 and Feed 2 vents
            sim[f"endpoint[{endpoint}].y[Nitrogen]"] = 0.0
    for layer in sim.layers:
        layer.cells = 20
    result = sim.run(cycles=2)
    assert result.ok, result.message
    k = sim.kpis(cycle=-1)[0]
    d = k.as_dict()
    assert "uncounted_inflow" in d and "uncounted_inflow_fraction" in d
    if expect_inflow:
        assert k.uncounted_inflow > 0
        assert k.uncounted_inflow_fraction > 1e-3  # 0.42 % at CSS on the full grid; larger in two cycles on 20 cells
    else:
        assert 0 <= k.uncounted_inflow_fraction < 1e-5


def test_cycle_energy_balance_fields():
    """The cycle energy balance: the same on every record of a cycle, the
    error is small, and the warning switch is a registry leaf."""
    sim = sk.examples.Perez2019_A.load()
    for layer in sim.layers:
        layer.cells = 20
    assert sim.settings.warn_energy_balance is True
    result = sim.run(cycles=2)
    assert result.ok, result.message
    records = sim.kpis()
    assert records
    first = {}
    for k in records:
        d = k.as_dict()
        ref = first.setdefault(k.cycle, k)
        for name in ("energy_balance_error", "trapezoid_energy_balance_error", "energy_in", "energy_out",
                     "heat_exchanged", "energy_conversion", "energy_stored_change"):
            assert math.isfinite(d[name]), name
            assert d[name] == getattr(ref, name)
        assert abs(k.energy_balance_error) < 1e-2
    assert sim.run_health().cycles[-1].energy_balance_error == pytest.approx(records[-1].energy_balance_error)
    sim.set("settings.warn_energy_balance", False)
    assert sim.settings.warn_energy_balance is False

