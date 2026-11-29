"""Deterministic check of the simulation (spec section 8).

Written from the spec alone: it shares no model code with epydemix, models or simulate.
"""

from typing import NamedTuple

import numpy as np
import pandas as pd
from scipy.integrate import cumulative_trapezoid, solve_ivp, trapezoid

from .config import Config

STEP = 0.05  # days
ENTRY_TIMES = 280  # evenly spaced over recruitment, equally weighted


class Curve(NamedTuple):
    t: np.ndarray
    cumulative_hazard: np.ndarray


def solve_epidemic(config: Config, days: float) -> Curve:
    """Base SEIAR epidemic, returning the integral of the force of infection."""
    p, sigma, gamma = config.asymptomatic_share, config.sigma, config.gamma

    def derivative(_, y):
        s, e, i, a, _hazard = y
        force = (config.beta * i + config.beta_a * a) / config.population
        return [-force * s,
                force * s - sigma * e,
                (1 - p) * sigma * e - gamma * i,
                p * sigma * e - gamma * a,
                force]

    t = np.linspace(0, days, round(days / STEP) + 1)
    start = [config.population - config.initial_infectious, 0, config.initial_infectious, 0, 0]
    solution = solve_ivp(derivative, (0, days), start, t_eval=t, rtol=1e-8, atol=1e-8)
    if not solution.success:
        raise RuntimeError(solution.message)
    return Curve(solution.t, solution.y[4])


def expected(curve: Curve, vaccine: str, waning: float, start_day: float, followup: float,
             config: Config) -> dict:
    """Expected symptomatic risk and person-time per participant in each arm, and both VEs."""
    entry = (start_day + config.immunity_delay_days
             + (np.arange(ENTRY_TIMES) + 0.5) * config.recruitment_days / ENTRY_TIMES)
    if entry[-1] + followup > curve.t[-1]:
        raise ValueError(f"epidemic curve ends on day {curve.t[-1]:g}, "
                         f"before the last window ends on day {entry[-1] + followup:g}")
    since = np.linspace(0, followup, round(followup / STEP) + 1)
    t = entry[:, None] + since  # one row per entry time
    hazard = np.interp(t, curve.t, curve.cumulative_hazard)
    dl = hazard - hazard[:, :1]

    arms = {  # (protected share f, hazard multiplier m of the protected)
        "placebo": (0.0, 1.0),
        "vaccine": {"aon": (config.nominal_ve, 0.0), "leaky": (1.0, 1 - config.nominal_ve)}[vaccine],
    }
    out = {}
    for arm, (f, m) in arms.items():
        protected = f * np.exp(-waning * since - m * dl)
        waned = cumulative_trapezoid(waning * protected * np.exp(dl), since, initial=0)
        unprotected = np.exp(-dl) * ((1 - f) + waned)
        uninfected = protected + unprotected
        out[f"risk_{arm}"] = float((1 - config.asymptomatic_share) * np.mean(1 - uninfected[:, -1]))
        out[f"persontime_{arm}"] = float(np.mean(trapezoid(uninfected, since)))

    risk_ratio = out["risk_vaccine"] / out["risk_placebo"]
    out["ve_risk_pct"] = 100 * (1 - risk_ratio)
    out["ve_rate_pct"] = 100 * (1 - risk_ratio * out["persontime_placebo"] / out["persontime_vaccine"])
    return out


def validate(results: pd.DataFrame, config: Config, curve: Curve | None = None) -> pd.DataFrame:
    """Compare each simulated row with the check and mark whether it is within tolerance."""
    if curve is None:
        last_window_end = (results["trial_start_day"] + results["followup_days"]).max()
        curve = solve_epidemic(
            config, float(last_window_end + config.immunity_delay_days + config.recruitment_days))
    rows = []
    for r in results.itertuples():
        c = expected(curve, r.vaccine_model, r.waning_rate, r.trial_start_day, r.followup_days, config)
        ve_tol, risk_tol = (1.0, 3.0) if r.start_offset_pct <= 10 else (2.0, 6.0)
        ve_risk_diff = r.ve_risk_pct - c["ve_risk_pct"]
        ve_rate_diff = r.ve_rate_pct - c["ve_rate_pct"]
        risk_diff = 100 * (r.risk_placebo / c["risk_placebo"] - 1)
        rows.append(dict(
            vaccine_model=r.vaccine_model, waning_rate=r.waning_rate,
            start_offset_pct=r.start_offset_pct, followup_days=r.followup_days,
            ve_risk_main=r.ve_risk_pct, ve_risk_check=c["ve_risk_pct"], ve_risk_diff=ve_risk_diff,
            ve_rate_main=r.ve_rate_pct, ve_rate_check=c["ve_rate_pct"], ve_rate_diff=ve_rate_diff,
            risk_placebo_main=r.risk_placebo, risk_placebo_check=c["risk_placebo"],
            risk_diff_pct=risk_diff, ve_tolerance=ve_tol, risk_tolerance_pct=risk_tol,
            # NaN and inf fail these comparisons
            passed=bool(abs(ve_risk_diff) <= ve_tol and abs(ve_rate_diff) <= ve_tol
                        and abs(risk_diff) <= risk_tol),
        ))
    return pd.DataFrame(rows)
