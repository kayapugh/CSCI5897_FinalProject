import math

import numpy as np
import pytest

from csci5897_finalproject.estimators import estimate_ve, window_counts


def test_window_counts_by_hand():
    x = np.array([0, 0, 2, 4, 6, 8, 10.0])
    s = np.array([10, 9, 8, 7, 6, 5, 4.0])
    assert window_counts(x, s, entry_day=2, followup=3) == (16.0, 19.5)


def test_window_past_end_of_series_raises():
    with pytest.raises(ValueError):
        window_counts(np.zeros(5), np.zeros(5), entry_day=2, followup=3)


def test_known_counts_and_ranges():
    r = estimate_ve(40, 100, 1000, 1000, 1000, 1000)
    assert r["status"] == "ok"
    assert (r["risk_vaccine"], r["risk_placebo"]) == (0.04, 0.1)
    assert r["ve_risk_pct"] == pytest.approx(60)
    assert (r["ve_risk_lo"], r["ve_risk_hi"]) == pytest.approx((42.89, 71.98), abs=0.01)
    assert r["ve_rate_pct"] == pytest.approx(60)
    assert (r["ve_rate_lo"], r["ve_rate_hi"]) == pytest.approx((42.28, 72.28), abs=0.01)


def test_unequal_denominators_and_negative_ve():
    assert estimate_ve(30, 100, 500, 1000, 1, 1)["ve_risk_pct"] == pytest.approx(40)
    assert estimate_ve(150, 100, 1000, 1000, 1, 1)["ve_risk_pct"] == pytest.approx(-50)


def test_rate_uses_person_time():
    assert estimate_ve(40, 100, 1000, 1000, 2000, 1000)["ve_rate_pct"] == pytest.approx(80)


def test_no_placebo_cases_is_blank():
    r = estimate_ve(0, 0, 1000, 1000, 1000, 1000)
    assert r["status"] == "no_placebo_cases"
    for k in ("ve_risk_pct", "ve_risk_lo", "ve_risk_hi", "ve_rate_pct", "ve_rate_lo", "ve_rate_hi"):
        assert math.isnan(r[k])
    assert estimate_ve(40, 0, 1000, 1000, 1000, 1000)["status"] == "no_placebo_cases"


def test_ten_cases_in_both_arms_is_ok():
    assert estimate_ve(10, 10, 1000, 1000, 1000, 1000)["status"] == "ok"


def test_no_vaccine_cases():
    r = estimate_ve(0, 50, 1000, 1000, 1000, 1000)
    assert r["status"] == "no_vaccine_cases"
    assert r["ve_risk_pct"] == 100 and r["ve_rate_pct"] == 100
    assert math.isnan(r["ve_risk_lo"]) and math.isnan(r["ve_rate_hi"])


@pytest.mark.parametrize("a,c", [(9.9, 100), (40, 9.9)])
def test_sparse_flag_keeps_estimate(a, c):
    r = estimate_ve(a, c, 1000, 1000, 1000, 1000)
    assert r["status"] == "sparse" and not math.isnan(r["ve_risk_pct"])
