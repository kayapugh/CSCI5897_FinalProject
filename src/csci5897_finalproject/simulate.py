"""Run the base epidemic and single enrollment cohorts (spec sections 5 and 6)."""

from typing import NamedTuple

import numpy as np
import pandas as pd
from epydemix import EpiModel
from epydemix.utils import compute_simulation_dates

from csci5897_finalproject.config import VACCINES, Config
from csci5897_finalproject.models import ARMS, add_cohort, build_model


class ArmSeries(NamedTuple):
    entered: float
    infections: np.ndarray  # per day
    uninfected: np.ndarray  # at the end of each day


def _end_date(config: Config, days: int) -> str:
    return str(np.datetime64(config.start_date) + np.timedelta64(days, "D"))


def run_model(model: EpiModel, config: Config, days: int, seed) -> tuple[dict, dict]:
    """One stochastic run; daily compartments and flows for days 0..days, scaled back down.

    The last output day holds only one time step.
    """
    # epydemix calls pd.infer_freq; False keeps the current return type and silences pandas' warning
    with pd.option_context("future.infer_freq_returns_offset", False):
        results = model.run_simulations(
            start_date=config.start_date,
            end_date=_end_date(config, days),
            initial_conditions_dict={
                "S": (config.population - config.initial_infectious) * config.scale,
                "I": config.initial_infectious * config.scale,
            },
            Nsim=1,
            dt=config.dt,
            rng=np.random.default_rng(seed),
        )

    def totals(stacked):
        return {
            name.removesuffix("_total"): series[0] / config.scale
            for name, series in stacked.items()
            if name.endswith("_total")
        }

    return totals(results.get_stacked_compartments()), totals(results.get_stacked_transitions())


def base_epidemic(config: Config) -> np.ndarray:
    """Daily new infections for days 0..config.base_days."""
    model = build_model("base", config)
    _, flows = run_model(model, config, config.base_days + 1, [config.seed])
    return flows["S_to_E"][:-1]  # the final output day holds only one time step


def peak_day(incidence: np.ndarray) -> int:
    return int(np.argmax(incidence))


def trial_start_day(peak: int, offset_pct: int) -> int:
    return round(peak * (1 + offset_pct / 100))


def run_cohort(vaccine: str, waning: float, entry_day: int, config: Config) -> dict[str, ArmSeries]:
    """One cohort recruited during entry_day, followed for the longest follow-up."""
    days = entry_day + max(config.followups) + 1
    dates = compute_simulation_dates(config.start_date, _end_date(config, days), dt=config.dt)
    day = (dates - dates[0]) // np.timedelta64(1, "D")
    per_day = config.n_total / config.recruitment_days * config.scale

    model = build_model(vaccine, config, waning)
    add_cohort(model, vaccine, np.where(day == entry_day, per_day, 0.0))
    seed = [config.seed, VACCINES.index(vaccine), round(waning * 1_000_000), entry_day]
    compartments, flows = run_model(model, config, days, seed)

    return {
        name: ArmSeries(
            entered=float(sum(flows[k] for k in arm.entry).sum()),
            infections=sum(flows[k] for k in arm.infections),
            uninfected=sum(compartments[k] for k in arm.uninfected),
        )
        for name, arm in ARMS[vaccine].items()
    }
