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
| `BaseInfluenzaModel.py` | Exploratory epidemic model without a trial |
| `AoNinfluenzaModel.py`, `LeakyInfluenzaModel.py` | Exploratory trial models |
| `src/csci5897_finalproject/` | Fixed-sample-size comparison module (below) |
| `scripts/`, `tests/` | Assumption checks and tests |
| `results/`, `figures/` | Saved outputs of the module |
| `docs/` | Module notes, design and implementation plan |

The three exploratory scripts run on their own, for example `uv run python AoNinfluenzaModel.py`, and show plots. They have [known problems](docs/fixed-n-ve.md#problems-in-the-original-scripts) (including about 80 trial participants instead of 4,000), so use the module's results for the report.

## Module: fixed-sample-size VE comparison

Compares AoN and leaky vaccines (nominal efficacy 60%) in a 4,000-person trial: 7 start times from 30% before to 30% after the epidemic peak, follow-up of 2, 4, 8 or 12 weeks, with and without waning. Each participant is followed from 14 days after enrollment. It uses repaired copies of the exploratory models. **Sample size and power are not analysed yet.**

```sh
uv run python -m csci5897_finalproject.sweep   # simulate and check; writes results/
uv run python -m csci5897_finalproject.plots   # draws figures/ from results/
uv run python scripts/assumption_checks.py     # checks behind two stated limitations
uv run pytest                                  # tests
```

Start with `results/fixed_n_results.csv`, `figures/epidemic.png` and `figures/ve_grid_risk_nowaning.png`.

Vaccine efficacy after 12 weeks without waning, `AoN / leaky`:

| Trial start | Cumulative risk | Incidence rate |
|---|---|---|
| 30% before peak | 59.9 / 54.5% | 67.3 / 62.4% |
| Peak | 59.9 / 58.4% | 62.2 / 60.7% |
| 30% after peak (too few cases to be reliable) | 59.6 / 60.0% | 60.0 / 60.4% |

When quoting results:

- Do not interpret AoN-vs-leaky differences for starts 10% or more after the peak, or in the 2-week results at the peak: they are within simulation noise.
- Figure whiskers show the approximate spread of a single trial. They are not a significance test.
- The independent check tests the code, not the modeling assumptions (for example, there is no age structure).

Definitions, full results and all limitations: [docs/fixed-n-ve.md](docs/fixed-n-ve.md).
