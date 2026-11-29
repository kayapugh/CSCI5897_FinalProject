from dataclasses import replace

import numpy as np
import pytest

from csci5897_finalproject.config import Config, VACCINES
from csci5897_finalproject.estimators import estimate_ve, window_counts
from csci5897_finalproject.models import ARMS, add_cohort, build_model
from csci5897_finalproject.simulate import (base_epidemic, peak_day, run_cohort, run_model,
                                            trial_start_day)

FAST = Config(dt=0.1)
ARMS_ = ("placebo", "vaccine")


def pooled(vaccine, config, start, followup, waning=0.0):
    """VE estimates for one full 28-cohort scenario."""
    tot = {a: np.zeros(3) for a in ARMS_}  # entered, cases, person-time
    for k in range(config.recruitment_days):
        d0 = start + k + config.immunity_delay_days
        arms = run_cohort(vaccine, waning, d0, config)
        for a in ARMS_:
            x, pt = window_counts(arms[a].infections, arms[a].uninfected, d0, followup)
            tot[a] += (arms[a].entered, 0.5 * x, pt)
    p, v = tot["placebo"], tot["vaccine"]
    return estimate_ve(v[1], p[1], v[0], p[0], v[2], p[2]), p, v


def test_base_peak_day():
    assert 75 <= peak_day(base_epidemic(Config())) <= 77


def test_start_days():
    assert [trial_start_day(76, o) for o in Config().start_offsets_pct] == [53, 61, 68, 76, 84, 91, 99]


@pytest.mark.parametrize("vaccine", VACCINES)
def test_arms_conserve_participants_and_stay_nonnegative(vaccine):
    c = FAST
    m = build_model(vaccine, c, waning=0.0056)
    days, d0 = 150, 60
    from epydemix.utils import compute_simulation_dates
    end = str(np.datetime64(c.start_date) + np.timedelta64(days, "D"))
    dates = compute_simulation_dates(c.start_date, end, dt=c.dt)
    day = ((dates - dates[0]) // np.timedelta64(1, "D")).astype(int)
    add_cohort(m, vaccine, np.where(day == d0, 1000.0 * c.scale, 0.0))
    comps, flows = run_model(m, c, days, seed=1)
    assert min(v.min() for v in comps.values()) >= 0
    for arm in ARMS[vaccine].values():
        inside = sum(comps[k] for k in arm.compartments)
        entered = np.cumsum(sum(flows[k] for k in arm.entry))
        np.testing.assert_allclose(inside, entered, atol=1e-6)
        assert 450 < entered[-1] < 505


def test_cohort_enters_only_on_entry_day_and_cases_accumulate():
    arms = run_cohort("leaky", 0.0, 80, FAST)
    for a in arms.values():
        assert a.entered == pytest.approx(4000 / 28 / 2, rel=0.01)
        assert a.infections[:80].sum() == 0 and a.uninfected[:80].sum() == 0
        assert a.uninfected[80] + a.infections[80] == pytest.approx(a.entered)
        counts = [window_counts(a.infections, a.uninfected, 80, f)[0] for f in FAST.followups]
        assert counts == sorted(counts) and counts[0] > 0


def test_same_seed_same_result():
    a, b = (run_cohort("aon", 0.0, 80, FAST) for _ in range(2))
    np.testing.assert_array_equal(a["vaccine"].infections, b["vaccine"].infections)


def test_no_transmission_gives_no_cases_and_blank_ve():
    result, placebo, vaccine = pooled("aon", replace(FAST, r0=0.0), start=20, followup=14)
    assert placebo[1] == 0 and vaccine[1] == 0
    assert result["status"] == "no_placebo_cases"


@pytest.mark.parametrize("vaccine", VACCINES)
def test_zero_efficacy_vaccine_matches_placebo(vaccine):
    result, *_ = pooled(vaccine, replace(FAST, nominal_ve=0.0), start=76, followup=28)
    assert abs(result["ve_risk_pct"]) < 2 and abs(result["ve_rate_pct"]) < 2


def test_aon_without_waning_is_nominal():
    result, *_ = pooled("aon", FAST, start=76, followup=28)
    assert result["ve_risk_pct"] == pytest.approx(60, abs=1)
