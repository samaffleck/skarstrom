"""skarstrom.calibration.fit_degradation: fitting a degradation mechanism to synthetic ageing data."""

import math

import numpy as np
import pytest

from skarstrom import calibration as cal
from skarstrom import ureg as u

A_TRUE = 6414.86  # 1/(s bar)
E_TRUE = 61500.0  # J/mol
R = 8.314462618


def _data(activity_order=1.0, noise=0.0):
    data = []
    for t_c in (50, 70, 90, 110):
        for y in (0.12, 0.21):
            data.append(cal.DegradationSeries(name=f"{t_c}C {y:.0%}", temperature=u.Quantity(t_c, "degC"),
                                              partial_pressure={"Oxygen": y * u.bar}, pressure=1 * u.bar,
                                              time=np.arange(0, 73, 6) * u.hour, activity=None))
    truth = cal.evaluate_degradation(data, orders={"Oxygen": 1}, activity_order=activity_order,
                                     values={"pre_exp_factor": A_TRUE, "activation_energy": E_TRUE})
    rng = np.random.default_rng(3)
    for s, a in zip(data, truth):
        s.activity = np.clip(a + rng.normal(0, noise, a.size), 0, 1) if noise else a
    return data


def test_evaluate_matches_closed_form():
    data = _data()
    a = cal.evaluate_degradation(data, orders={"Oxygen": 1},
                                 values={"pre_exp_factor": A_TRUE, "activation_energy": E_TRUE})
    k = A_TRUE * math.exp(-E_TRUE / (R * 383.15)) * 0.21
    assert a[-1][-1] == pytest.approx(math.exp(-k * 72 * 3600), rel=1e-9)


def test_recovers_parameters_without_noise():
    fit = cal.fit_degradation(_data(), orders={"Oxygen": 1})
    assert fit.ok, fit.error
    assert fit.converged
    assert fit.parameters["rate.pre_exp_factor"] == pytest.approx(A_TRUE, rel=1e-6)
    assert fit.parameters["rate.activation_energy"] == pytest.approx(E_TRUE, rel=1e-6)
    assert fit.parameters["rate.order[Oxygen]"] == 1.0
    assert fit.free == ["rate.pre_exp_factor", "rate.activation_energy"]
    assert fit.n == 104 and fit.dof == 102
    assert len(fit.series) == 8 and fit.series[0]["name"] == "50C 12%"
    assert "rate.pre_exp_factor" in fit.table()
    assert fit.mechanism()["values"]["rate.activation_energy"] == pytest.approx(E_TRUE, rel=1e-6)


def test_noisy_fit_with_free_order_and_activity_order():
    fit = cal.fit_degradation(_data(activity_order=2.0, noise=0.004), orders={"Oxygen": 0.5},
                              free=["pre_exp_factor", "activation_energy", "order[Oxygen]", "activity_order"])
    assert fit.ok, fit.error
    assert fit.parameters["rate.activation_energy"] == pytest.approx(E_TRUE, rel=0.05)
    assert fit.parameters["rate.order[Oxygen]"] == pytest.approx(1.0, abs=0.1)
    assert fit.parameters["activity_order"] == pytest.approx(2.0, abs=0.3)
    assert fit.rmse == pytest.approx(0.004, rel=0.35)
    assert fit.covariance.shape == (4, 4)
    assert all(math.isfinite(v) and v > 0 for v in fit.std_errors.values())
    ln_k = math.log(A_TRUE) - E_TRUE / (R * fit.t_ref)
    assert fit.ln_k_ref["rate.pre_exp_factor"] == pytest.approx(ln_k, abs=0.1)
    # The fitted mechanism predicts the data it was fitted to.
    pred = fit.predict(_data(activity_order=2.0))
    assert np.allclose(pred[0], fit.series[0]["fit"])


def test_bad_input_is_refused():
    data = _data()
    data[0].activity = np.array(data[0].activity) * 100  # a percentage
    fit = cal.fit_degradation(data, orders={"Oxygen": 1})
    assert not fit.ok
    assert "percentage" in fit.error
    assert not cal.fit_degradation([], orders={"Oxygen": 1}).ok
    with pytest.raises(ValueError, match="not in free"):
        cal.fit_degradation(_data(), bounds={"activity_order": (0, 2)})
    with pytest.raises(ValueError, match="unknown series field"):
        cal.fit_degradation([{"temperature": 300, "time": [0, 1], "activity": [1, 0.9], "oxygen": 0.2}])
    with pytest.raises(ValueError, match="expects"):
        cal.fit_degradation([{"temperature": 300 * u.s, "time": [0, 1], "activity": [1, 0.9]}])


def test_apply_writes_the_fit_into_a_deck():
    import skarstrom

    fit = cal.fit_degradation(_data(), orders={"Oxygen": 1})
    sim = skarstrom.examples.Perez2019_A.load()
    sim.add_component("Oxygen")  # the rate law's order needs the gas in the fluid
    ads = sim.adsorbents[0]
    m = fit.apply(sim, ads)
    path = f"adsorbent[{ads.id}].degradation[{m}]."
    assert sim.get(path + "rate.pre_exp_factor") == pytest.approx(A_TRUE, rel=1e-6)
    assert sim.get(path + "rate.activation_energy") == pytest.approx(E_TRUE, rel=1e-6)
    assert sim.get(path + "rate.order[Oxygen]") == 1.0
    assert [d["name"] for d in ads.degradation] == ["Fitted"]
    # Applying again onto the same mechanism changes it in place.
    assert fit.apply(sim, ads, mechanism="Fitted") == m
    assert len(ads.degradation) == 1
