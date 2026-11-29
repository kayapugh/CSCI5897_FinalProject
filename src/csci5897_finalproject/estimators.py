"""Follow-up windows and vaccine efficacy estimators (spec sections 6 and 7)."""

import numpy as np

SPARSE_CASES = 10


def window_counts(
    infections: np.ndarray, uninfected: np.ndarray, entry_day: int, followup: int
) -> tuple[float, float]:
    """Infections and person-time for people entering during entry_day.

    infections is per day, uninfected is the count at the end of each day.
    """
    d0, end = entry_day, entry_day + followup
    if min(len(infections), len(uninfected)) < end + 1:
        raise ValueError(f"follow-up needs days up to {end}, but the series is too short")
    # entry is spread over day d0: infections count all of day d0 and half of day d0+F,
    # person-time counts half of each of those two days
    total = infections[d0:end].sum() + 0.5 * infections[end]
    person_time = 0.5 * uninfected[d0] + uninfected[d0 + 1:end].sum() + 0.5 * uninfected[end]
    return float(total), float(person_time)


def _ve_range(rr: float, variance: float) -> tuple[float, float, float]:
    """VE in percent with its 95% range, from a risk or rate ratio and the variance of its log."""
    spread = np.exp(1.96 * np.sqrt(variance))
    return 100 * (1 - rr), 100 * (1 - rr * spread), 100 * (1 - rr / spread)


def estimate_ve(cases_vaccine, cases_placebo, n_vaccine, n_placebo, pt_vaccine, pt_placebo) -> dict:
    """Cumulative-risk and incidence-rate VE; counts need not be whole numbers."""
    a, c = cases_vaccine, cases_placebo
    risk_vaccine, risk_placebo = a / n_vaccine, c / n_placebo
    ve_risk = ve_rate = (np.nan, np.nan, np.nan)

    if c == 0:
        status = "no_placebo_cases"
    elif a == 0:
        status = "no_vaccine_cases"
        ve_risk = ve_rate = (100.0, np.nan, np.nan)
    else:
        status = "sparse" if min(a, c) < SPARSE_CASES else "ok"
        ve_risk = _ve_range(risk_vaccine / risk_placebo, 1 / a - 1 / n_vaccine + 1 / c - 1 / n_placebo)
        ve_rate = _ve_range((a / pt_vaccine) / (c / pt_placebo), 1 / a + 1 / c)

    return {
        "risk_vaccine": risk_vaccine,
        "risk_placebo": risk_placebo,
        **dict(zip(("ve_risk_pct", "ve_risk_lo", "ve_risk_hi"), ve_risk)),
        **dict(zip(("ve_rate_pct", "ve_rate_lo", "ve_rate_hi"), ve_rate)),
        "status": status,
    }
