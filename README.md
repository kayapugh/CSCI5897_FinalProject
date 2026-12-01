# Trial timing and vaccine efficacy

CSCI 4897 (Infectious Disease Modeling) final project by Kaya Pugh, Willie Chuter and Brendan McCall: *How Timing of Randomized Control Trials Relative to Epidemic Peak Affects Sample Sizes Needed to Achieve Statistically Significant Vaccine Efficacy*.

Research questions:

1. How does incidence at the time of a study affect the sample size needed for a desired statistical power?
2. How does study length affect the efficacy estimate and its power?
3. How do these relationships differ between leaky and all-or-nothing (AoN) vaccines?

Main reference: Kim et al. (2025), [doi:10.1080/21645515.2025.2467554](https://doi.org/10.1080/21645515.2025.2467554).

## Setup

Requires [uv](https://docs.astral.sh/uv/). `uv run` installs Python dependencies from the lock file; the models are built with [epydemix](https://pypi.org/project/epydemix/).

## Repository layout

| Path | Contents |
|---|---|
| `BaseInfluenzaModel.py` | Epidemic model without a trial |
| `AoNinfluenzaModel.py`, `LeakyInfluenzaModel.py` | Trial models; the only place the models are defined |
| `sweep.py` | Runs the two trial models over trial timings |
| `visualizations.py` | Draws bar charts from the sweep results |
| `results/`, `figures/` | Saved outputs |
| `docs/` | Design history of an earlier, removed module |

Each model script also runs on its own, for example `uv run python AoNinfluenzaModel.py`, and shows plots.

## Sweep and charts

```sh
uv run python sweep.py            # writes results/sweep.csv (--workers, default 4; --seed; --out)
uv run python visualizations.py   # reads results/sweep.csv, writes figures/
```

The sweep runs the AoN and leaky scripts, with 14-day recruitment, for 7 trial starts from 30% before to 30% after the epidemic peak, follow-up of 2, 4, 8 or 12 weeks, with and without waning. It records each script's efficacy estimate and its required total sample size for 90% power.

`sweep.py` does not edit the model scripts. Before each run it replaces four lines in memory: `timing_shift = ...`, `follow_up_weeks = ...`, the `"w": ...` parameter and `from seed import SEED` (set to `--seed`). If a script no longer has exactly one match for each, the sweep stops with an error.

`seed.py` holds the random seed. The model scripts use it when run directly, and it is the default for `--seed`.

When quoting results:

- The scripts enroll about 1,600-1,900 people per arm, not 2,000, and have no delay between vaccination and immunity.
- Each value comes from the median of 100 stochastic runs with a 1-day time step, using one seed. There are no error bars.
- Results depend on the seed, most at late starts. Between seeds 20261129 (default) and 1, the AoN required sample size at +30% with waning and 4-week follow-up went from about 2,200 to 2,800, and the peak day moved from 73 to 76. Check another seed before interpreting a difference.
