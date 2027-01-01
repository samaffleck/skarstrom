"""Drying KPIs: the water content and the dew point of the product gas."""
import csv
import math

import numpy as np
import pytest

import skarstrom as sk
from skarstrom import cli, humidity
from skarstrom import optimisation as opt
from skarstrom import ureg as u

ATM = 101325.0


@pytest.fixture(scope="module")
def sim():
    s = sk.examples.Illustrative_Humid_DAC_TVSA.load()
    assert s.run(cycles=1).ok
    return s


def test_stream_series(sim):
    assert {"water_ppmv", "dew_point", "dew_point_atm"} <= set(sk.stream_variables())
    for s in sim.streams():
        y = np.asarray(sim.stream_series(s["step"], s["name"], "mole_fraction", "Water").values)
        P = np.asarray(sim.stream_series(s["step"], s["name"], "pressure").values)
        ppmv = sim.stream_series(s["step"], s["name"], "water_ppmv")
        line = sim.stream_series(s["step"], s["name"], "dew_point")
        atm = sim.stream_series(s["step"], s["name"], "dew_point_atm")
        assert (ppmv.unit, line.unit, atm.unit) == ("ppmv", "K", "K")
        np.testing.assert_allclose(ppmv.values, 1e6 * y, rtol=1e-12)
        np.testing.assert_allclose(line.values, humidity.dew_or_frost_point(y, P), rtol=1e-9)
        np.testing.assert_allclose(atm.values, humidity.dew_or_frost_point(y, ATM), rtol=1e-9)


def test_kpis(sim):
    k = next(k for k in sim.kpis(cycle=-1) if k.component == "CarbonDioxide")
    y = k.product_water_ppmv / 1e6
    assert 0.0 < y < 1.0
    assert k.product_dew_point_atm == pytest.approx(humidity.dew_or_frost_point(y, ATM))
    assert k.dew_point_mean < k.dew_point_max
    assert k.as_dict()["dew_point_max"] == k.dew_point_max
    steps = sim.operating_limits().steps
    peaks = [s.max_product_dew_point for s in steps if math.isfinite(s.max_product_dew_point)]
    assert max(peaks) == pytest.approx(k.dew_point_max)


def test_limits_of_the_optimiser():
    deck = sk.examples.Illustrative_Humid_DAC_TVSA.load()
    step = deck.steps[0]
    r = opt.optimise(
        deck, {step.path("time"): (0.9 * step.time, step.time)},
        objectives=[opt.maximise("CarbonDioxide", "recovery")],
        limits=[opt.limit("dew_point", u.Quantity(-40, "degC"), penalty=2), opt.limit("water_ppmv", 100, penalty=3)],
        evaluations=1, cycles=1, rerun_cold=False)
    e = r.evaluations[0]
    limits = e["limits"]
    assert not e["feasible"]
    assert limits["dew_point"] > 233.15 and limits["water_ppmv"] > 100
    cost = -e["kpis"]["CarbonDioxide"]["recovery"] + 2 * (limits["dew_point"] - 233.15) + 3 * (limits["water_ppmv"] / 100 - 1)
    assert e["cost"] == pytest.approx(cost, rel=1e-6)


def test_csv_columns_only_with_water(tmp_path, capsys):
    heads = {}
    for name in ("Illustrative_Humid_DAC_TVSA", "Perez2019_A"):
        out = tmp_path / name
        assert cli.main(["run", str(getattr(sk.examples, name).path), "--cycles", "1", "--csv", str(out), "-q"]) == 0
        text = capsys.readouterr().out
        with open(out / "kpis.csv") as f:
            heads[name] = next(csv.reader(f))
        assert ("product water" in text) == (name != "Perez2019_A")
    assert "max dew point [K]" in heads["Illustrative_Humid_DAC_TVSA"]
    assert not [h for h in heads["Perez2019_A"] if "dew point" in h or "water" in h]
