"""Reproduce the two assumption checks quoted under Limitations in docs/fixed-n-ve.md.

    uv run python scripts/assumption_checks.py

(a) Feedback: how much the results change if the trial's own vaccinees alter transmission.
(b) Coverage: how often the cumulative-risk VE range holds the VE of a simulated trial.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from csci5897_finalproject import check
from csci5897_finalproject.config import VACCINES, Config

RESULTS = Path(__file__).parents[1] / "results" / "fixed_n_results.csv"
DRAWS = 100_000
SEED = 20261129


def solve_with_trial(vaccine: str, start_day: int, days: float, config: Config,
                     vaccinees: float | None = None) -> check.Curve:
    """The check's SEIAR epidemic, with the vaccine arm leaving the susceptibles during entry.

    vaccinees defaults to half of config.n_total, spread evenly over the entry days.
    """
    if vaccinees is None:
        vaccinees = config.n_total / 2
    first = start_day + config.immunity_delay_days
    last = first + config.recruitment_days
    p, sigma, gamma = config.asymptomatic_share, config.sigma, config.gamma
    # AoN: the protected share leaves and is immune; the rest stay ordinary susceptibles.
    # Leaky: everyone moves to v, infected at (1 - VE) times the force of infection.
    leaving, joining_v = {"aon": (config.nominal_ve, 0.0), "leaky": (1.0, 1.0)}[vaccine]

    def derivative(t, y):
        s, v, e, i, a, _hazard = y
        force = (config.beta * i + config.beta_a * a) / config.population
        moving = vaccinees / config.recruitment_days if first <= t < last else 0.0
        leaky_infections = (1 - config.nominal_ve) * force * v
        return [-force * s - leaving * moving,
                joining_v * moving - leaky_infections,
                force * s + leaky_infections - sigma * e,
                (1 - p) * sigma * e - gamma * i,
                p * sigma * e - gamma * a,
                force]

    t = np.linspace(0, days, round(days / check.STEP) + 1)
    start = [config.population - config.initial_infectious, 0, 0, config.initial_infectious, 0, 0]
    # max_step keeps the solver from stepping over the start or end of entry
    solution = solve_ivp(derivative, (0, days), start, t_eval=t, rtol=1e-8, atol=1e-8,
                         max_step=check.STEP)
    if not solution.success:
        raise RuntimeError(solution.message)
    return check.Curve(solution.t, solution.y[5])


def feedback_table(results: pd.DataFrame, config: Config) -> pd.DataFrame:
    """Expected placebo risk and VE with and without feedback, no waning."""
    starts = results.drop_duplicates("start_offset_pct").set_index("start_offset_pct")["trial_start_day"]
    rows = []
    for vaccine in VACCINES:
        for offset in (-30, 0):
            start = int(starts[offset])
            days = start + config.immunity_delay_days + config.recruitment_days + 84
            without, with_trial = (solve_with_trial(vaccine, start, days, config, n)
                                   for n in (0, None))
            for followup in (28, 84):
                old, new = (check.expected(curve, vaccine, 0.0, start, followup, config)
                            for curve in (without, with_trial))
                rows.append({
                    "vaccine": vaccine, "start_pct": offset, "followup": followup,
                    "placebo_cases_change_pct": 100 * (new["risk_placebo"] / old["risk_placebo"] - 1),
                    "ve_risk_without": old["ve_risk_pct"], "ve_risk_with": new["ve_risk_pct"],
                    "ve_risk_change": new["ve_risk_pct"] - old["ve_risk_pct"],
                    "ve_rate_change": new["ve_rate_pct"] - old["ve_rate_pct"],
                })
    return pd.DataFrame(rows)


def coverage(row: pd.Series, rng: np.random.Generator) -> float:
    """Share of simulated trials whose cumulative-risk VE falls inside the row's range.

    Case counts are independent binomials; a trial with no placebo cases counts as outside.
    """
    n1, n0 = round(row.n_eligible_vaccine), round(row.n_eligible_placebo)
    a = rng.binomial(n1, row.cases_vaccine / row.n_eligible_vaccine, DRAWS)
    c = rng.binomial(n0, row.cases_placebo / row.n_eligible_placebo, DRAWS)
    a, c = a[c > 0], c[c > 0]
    ve = 100 * (1 - (a / n1) / (c / n0))
    return float(((ve >= row.ve_risk_lo) & (ve <= row.ve_risk_hi)).sum() / DRAWS)


def main() -> None:
    config = Config()
    results = pd.read_csv(RESULTS)

    feedback = feedback_table(results, config)
    print("(a) Trial feedback on transmission (2000 vaccinees, no waning; changes are with - without)")
    print(feedback.to_string(index=False, float_format="%.3f"))
    cases = feedback.placebo_cases_change_pct
    print(f"placebo cases change: {cases.max():.2f}% to {cases.min():.2f}%")
    print(f"largest absolute VE change, points: risk {feedback.ve_risk_change.abs().max():.3f}, "
          f"rate {feedback.ve_rate_change.abs().max():.3f}")

    rng = np.random.default_rng(SEED)
    results["coverage"] = [coverage(row, rng) for _, row in results.iterrows()]
    print(f"\n(b) Coverage of the cumulative-risk VE range "
          f"(independent binomial case counts, {DRAWS:,} draws per row, seed {SEED})")
    summary = results.groupby("status")["coverage"].agg(["count", "min", "median", "max"])
    print(summary.to_string(float_format="%.4f"))


if __name__ == "__main__":
    main()
