"""Condensation after the column: sim.outlet_condensation and skarstrom.dew_point.

One cycle of the humid DAC TVSA deck. The water-rich gas drawn from the bed
in the heating step is below its dew point in the line and condenses once it
is at 1 atm and 25 C; the moles balance over the step.
"""
import math

import pytest

import skarstrom as sk
from skarstrom import ureg as u


def test_dew_point():
    assert sk.dew_point("Water", 3169.9) == pytest.approx(298.15, abs=0.02)
    assert sk.dew_point("Water", 3.1699 * u.kPa) == pytest.approx(298.15, abs=0.02)
    assert math.isnan(sk.dew_point("Water", 0.0))


@pytest.fixture(scope="module")
def tvsa():
    sim = sk.examples.Illustrative_Humid_DAC_TVSA.load()
    sim.run(cycles=1)
    return sim


def test_outlet_condensation_balances(tvsa):
    total = 0.0
    for s in tvsa.streams():
        r = tvsa.outlet_condensation(s["step"], s["name"], "H2O")  # a formula resolves to Water
        assert r.component == "Water"
        assert r.pressure == 101325.0 and r.pressure_source == "default"
        assert r.gas_out["Water"] + r.condensed == pytest.approx(r.vapour_out, rel=1e-9, abs=1e-12)
        assert len(r.time) == len(r.condensation_rate) == len(r.dew_point_line)
        total += r.condensed
    assert total > 0.0


def test_outlet_condensation_arguments(tvsa):
    s = next(s for s in tvsa.streams() if s["step_name"] == "Heating")
    at_1atm = tvsa.outlet_condensation(s["step"], s["name"])
    assert at_1atm.condensed > 0.0
    assert at_1atm.max_dew_point_line < at_1atm.max_dew_point_knockout
    assert at_1atm.max_dew_point_knockout > 298.15
    # A higher pressure condenses more; a hot knock-out less.
    at_2bar = tvsa.outlet_condensation(s["step"], s["name"], pressure=2 * u.bar)
    assert at_2bar.pressure_source == "given" and at_2bar.pressure == pytest.approx(2e5)
    assert at_2bar.condensed > at_1atm.condensed
    hot = tvsa.outlet_condensation(s["step"], s["name"], temperature=u.Quantity(90, "degC"))
    assert hot.temperature == pytest.approx(363.15)
    assert hot.condensed < at_1atm.condensed
    with pytest.raises(ValueError):
        tvsa.outlet_condensation(s["step"], s["name"], pressure=2 * u.s)
    with pytest.raises(IndexError):
        tvsa.outlet_condensation(s["step"], "no such stream")
