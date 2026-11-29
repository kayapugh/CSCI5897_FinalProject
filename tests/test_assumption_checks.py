import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from csci5897_finalproject import check
from csci5897_finalproject.config import Config

spec = importlib.util.spec_from_file_location(
    "assumption_checks", Path(__file__).parents[1] / "scripts" / "assumption_checks.py")
script = importlib.util.module_from_spec(spec)
spec.loader.exec_module(script)


def test_no_vaccinees_gives_the_check_epidemic():
    mine = script.solve_with_trial("leaky", 53, 200, Config(), vaccinees=0)
    theirs = check.solve_epidemic(Config(), 200)
    np.testing.assert_allclose(mine.cumulative_hazard, theirs.cumulative_hazard, rtol=1e-5)


@pytest.mark.parametrize("vaccine", ["aon", "leaky"])
def test_vaccinees_lower_transmission_only_after_entry(vaccine):
    without = script.solve_with_trial(vaccine, 53, 200, Config(), vaccinees=0)
    with_trial = script.solve_with_trial(vaccine, 53, 200, Config())
    diff = without.cumulative_hazard - with_trial.cumulative_hazard
    np.testing.assert_allclose(diff[without.t <= 67], 0, atol=1e-6)
    assert diff[-1] > 0.001


def test_coverage_counts_inside_and_zero_placebo_as_outside():
    def share(lo, hi, cases_placebo=100.0):
        row = pd.Series(dict(cases_vaccine=40.0, cases_placebo=cases_placebo, n_eligible_vaccine=2000.2,
                             n_eligible_placebo=1999.8, ve_risk_lo=lo, ve_risk_hi=hi))
        return script.coverage(row, np.random.default_rng(0))

    assert share(-np.inf, np.inf) == 1
    assert share(101, 102) == 0
    # placebo risk 1/2000: P(no placebo case) = (1 - 1/1999.8)**2000, about 0.37
    assert share(-np.inf, np.inf, cases_placebo=1999.8 / 2000) == pytest.approx(1 - 0.368, abs=0.01)
