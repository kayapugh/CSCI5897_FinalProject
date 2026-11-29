"""Simulate every scenario, check it and write the result files (spec sections 4, 6 and 9)."""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import product, repeat
from pathlib import Path

import pandas as pd

from csci5897_finalproject import check
from csci5897_finalproject.config import VACCINES, Config
from csci5897_finalproject.estimators import estimate_ve, window_counts
from csci5897_finalproject.simulate import base_epidemic, peak_day, run_cohort, trial_start_day

COLUMNS = [
    "vaccine_model", "waning_rate", "nominal_ve", "start_offset_pct", "peak_day", "trial_start_day",
    "recruitment_days", "immunity_delay_days", "followup_days", "endpoint",
    "incidence_at_start_per_100k", "n_eligible_placebo", "n_eligible_vaccine",
    "cases_placebo", "cases_vaccine", "risk_placebo", "risk_vaccine",
    "persontime_placebo", "persontime_vaccine",
    "ve_risk_pct", "ve_risk_lo", "ve_risk_hi", "ve_rate_pct", "ve_rate_lo", "ve_rate_hi",
    "status", "r0", "scale", "dt", "seed",
]


def run_sweep(config: Config, workers: int | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Result rows and the base epidemic curve; workers=1 runs in this process."""
    incidence = base_epidemic(config)
    per_100k = incidence * 1e5 / config.population
    peak = peak_day(incidence)
    starts = {offset: trial_start_day(peak, offset) for offset in config.start_offsets_pct}
    entry_days = {
        offset: range(start + config.immunity_delay_days,
                      start + config.immunity_delay_days + config.recruitment_days)
        for offset, start in starts.items()
    }

    # starts share entry days, so each cohort runs once
    keys = list(product(VACCINES, config.waning_rates, sorted(set().union(*entry_days.values()))))
    args = (*zip(*keys), repeat(config))
    if workers == 1:
        runs = list(map(run_cohort, *args))
    else:
        with ProcessPoolExecutor(workers) as pool:
            runs = list(pool.map(run_cohort, *args))
    cohorts = dict(zip(keys, runs))

    rows = []
    for vaccine, waning, offset, followup in product(
            VACCINES, config.waning_rates, config.start_offsets_pct, config.followups):
        row = dict(
            vaccine_model=vaccine, waning_rate=waning, nominal_ve=config.nominal_ve,
            start_offset_pct=offset, peak_day=peak, trial_start_day=starts[offset],
            recruitment_days=config.recruitment_days,
            immunity_delay_days=config.immunity_delay_days, followup_days=followup,
            endpoint="symptomatic", incidence_at_start_per_100k=per_100k[starts[offset]],
            r0=config.r0, scale=config.scale, dt=config.dt, seed=config.seed,
        )
        for arm in ("placebo", "vaccine"):
            entered = infections = persontime = 0.0
            for day in entry_days[offset]:
                series = cohorts[vaccine, waning, day][arm]
                x, t = window_counts(series.infections, series.uninfected, day, followup)
                entered += series.entered
                infections += x
                persontime += t
            row[f"n_eligible_{arm}"] = entered
            row[f"cases_{arm}"] = (1 - config.asymptomatic_share) * infections
            row[f"persontime_{arm}"] = persontime
        row |= estimate_ve(
            row["cases_vaccine"], row["cases_placebo"],
            row["n_eligible_vaccine"], row["n_eligible_placebo"],
            row["persontime_vaccine"], row["persontime_placebo"],
        )
        rows.append(row)

    curve = pd.DataFrame({"day": range(len(per_100k)), "new_infections_per_100k": per_100k})
    return pd.DataFrame(rows, columns=COLUMNS), curve


def main(argv: list[str] | None = None, config: Config = Config()) -> int:
    parser = argparse.ArgumentParser(description="Run the vaccine trial scenario sweep.")
    parser.add_argument("--out", type=Path, default=Path("results"), help="output folder")
    parser.add_argument("--workers", type=int, help="parallel processes (default: one per core)")
    parser.add_argument("--seed", type=int, help=f"random seed, 0 or more (default: {config.seed})")
    args = parser.parse_args(argv)
    if args.seed is not None:
        config = replace(config, seed=args.seed)

    args.out.mkdir(parents=True, exist_ok=True)
    # so a crash in the check cannot leave an old file beside new results
    (args.out / "validation.csv").unlink(missing_ok=True)
    results, curve = run_sweep(config, args.workers)
    results.to_csv(args.out / "fixed_n_results.csv", index=False)
    curve.to_csv(args.out / "epidemic_curve.csv", index=False)
    validation = check.validate(results, config)
    validation.to_csv(args.out / "validation.csv", index=False)

    failed = validation[~validation["passed"]]
    print(f"{len(results)} result rows written to {args.out}; "
          f"check: {len(validation) - len(failed)} passed, {len(failed)} failed")
    if len(failed):
        print("Rows outside the check tolerance:", failed.to_string(index=False),
              sep="\n", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
