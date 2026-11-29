import numpy as np
import pandas as pd
import pytest

from csci5897_finalproject import check
from csci5897_finalproject.config import Config

C = Config()
T = np.arange(0, 300.0001, 0.05)
FLAT = check.Curve(T, 0.005 * T)  # constant daily hazard


@pytest.mark.parametrize("vaccine,risk_ve,rate_ve", [("aon", 60.00, 64.75), ("leaky", 54.91, 60.00)])
def test_constant_hazard_matches_hand_formulas(vaccine, risk_ve, rate_ve):
    r = check.expected(FLAT, vaccine, 0.0, 30, 84, C)
    assert r["ve_risk_pct"] == pytest.approx(risk_ve, abs=0.02)
    assert r["ve_rate_pct"] == pytest.approx(rate_ve, abs=0.02)
    assert r["risk_placebo"] == pytest.approx(0.5 * (1 - np.exp(-0.42)), rel=1e-4)


@pytest.mark.parametrize("vaccine", ["aon", "leaky"])
def test_waning_lowers_ve(vaccine):
    a, b = (check.expected(FLAT, vaccine, w, 30, 84, C)["ve_risk_pct"] for w in (0.0, 0.0056))
    assert b < a


@pytest.mark.parametrize("start,followup,waning,risk,persontime,ve", [
    (76, 28, 0.0, 0.04860, 26.19, {"aon": (60.00, 61.60), "leaky": (58.38, 60.01)}),
    (53, 84, 0.0056, 0.16685, 61.16, {"aon": (54.15, 61.98), "leaky": (49.41, 57.50)}),
])
def test_solved_epidemic_matches_reference_values(start, followup, waning, risk, persontime, ve):
    curve = check.solve_epidemic(C, 250)
    for vaccine, (risk_ve, rate_ve) in ve.items():
        r = check.expected(curve, vaccine, waning, start, followup, C)
        assert r["risk_placebo"] == pytest.approx(risk, rel=0.003)
        assert r["persontime_placebo"] == pytest.approx(persontime, rel=0.003)
        assert r["ve_risk_pct"] == pytest.approx(risk_ve, abs=0.05)
        assert r["ve_rate_pct"] == pytest.approx(rate_ve, abs=0.05)


def test_curve_ending_before_last_window_is_an_error():
    with pytest.raises(ValueError):
        check.expected(FLAT, "aon", 0.0, 200, 84, C)


def rows(offset, ve_shift=0.0, risk_factor=1.0, rate_shift=0.0):
    r = check.expected(FLAT, "aon", 0.0, 30, 84, C)
    return pd.DataFrame([dict(vaccine_model="aon", waning_rate=0.0, start_offset_pct=offset,
                              trial_start_day=30, followup_days=84,
                              ve_risk_pct=r["ve_risk_pct"] + ve_shift,
                              ve_rate_pct=r["ve_rate_pct"] + rate_shift,
                              risk_placebo=r["risk_placebo"] * risk_factor)])


@pytest.mark.parametrize("offset,ve_shift,risk_factor,rate_shift,passed", [
    (0, 0.0, 1.0, 0.0, True), (0, 0.9, 1.0, 0.0, True), (0, 1.5, 1.0, 0.0, False),
    (20, 1.5, 1.0, 0.0, True), (20, 2.5, 1.0, 0.0, False), (10, 0.0, 1.04, 0.0, False),
    (20, 0.0, 1.05, 0.0, True), (30, 0.0, 0.93, 0.0, False), (0, np.nan, 1.0, 0.0, False),
    (0, -1.5, 1.0, 0.0, False), (0, 0.0, 1.0, 1.5, False), (0, 0.0, 1.0, -1.5, False),
    (20, 0.0, 1.0, 1.5, True), (0, 0.0, 1.0, np.nan, False), (0, 0.0, np.nan, 0.0, False),
])
def test_thresholds(offset, ve_shift, risk_factor, rate_shift, passed):
    table = rows(offset, ve_shift, risk_factor, rate_shift)
    assert bool(check.validate(table, C, FLAT)["passed"].iloc[0]) is passed


def test_validate_solves_the_epidemic_when_no_curve_is_given():
    out = check.validate(rows(0), C)
    solved = check.expected(check.solve_epidemic(C, 250), "aon", 0.0, 30, 84, C)
    assert out["ve_risk_check"].iloc[0] == pytest.approx(solved["ve_risk_pct"], abs=1e-4)
    assert out["risk_placebo_check"].iloc[0] == pytest.approx(solved["risk_placebo"], rel=1e-4)
