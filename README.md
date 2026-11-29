# Trial timing and vaccine efficacy: all-or-nothing vs leaky vaccines

CSCI 4897 final project by Kaya Pugh, Willie Chuter and Brendan McCall: *How Timing of Randomized Control Trials Relative to Epidemic Peak Affects Sample Sizes Needed to Achieve Statistically Significant Vaccine Efficacy*. Reference: Kim et al. (2025), doi:10.1080/21645515.2025.2467554.

This milestone fixes the trial at 4,000 participants and measures vaccine efficacy (VE) across trial start times and follow-up lengths for two vaccine types. **Sample size and power are not analysed yet.** Full design: `docs/superpowers/specs/2026-11-29-fixed-n-aon-leaky-ve-design.md`.

## Run it

Requires [uv](https://docs.astral.sh/uv/). `uv run` installs the locked dependencies itself.

```sh
uv run python -m csci5897_finalproject.sweep   # simulate and check; writes results/
uv run python -m csci5897_finalproject.plots   # draws figures/ from results/ (no simulation)
uv run pytest                                  # tests
```

The sweep and the tests each took about 70 seconds on the machine that made these results; the sweep uses all cores. A second run there gave identical CSV files. Options: `sweep --out DIR --workers N`; `plots --results DIR --figures DIR`.

## Model

A susceptible-exposed-infectious-recovered epidemic with symptomatic and asymptomatic branches, run with epydemix: population 100,000, 10 initial symptomatic infections, R0 1.46 (`beta` 0.6424), asymptomatic infectiousness half of that, latent rate `sigma` 0.666/day, recovery rate `gamma` 0.33/day, 50% of infections asymptomatic. Day 0 is 2024-01-01. The **peak** (most new infections) is day 76.

Nominal vaccine efficacy is 60%:

- **All-or-nothing (AoN):** 60% of vaccinees cannot be infected; the other 40% get no protection.
- **Leaky:** every vaccinee is infected at 40% of the normal rate.
- **Waning:** protected people become fully susceptible at 0 per day (primary) or 0.0056 per day (secondary).

## Trial definitions

- **Scenarios:** 2 vaccines x 2 waning rates x 7 trial starts x 4 follow-up lengths = 112. A start is a percentage of the peak day: -30% to +30% in steps of 10, which is days 53, 61, 68, 76, 84, 91 and 99.
- **Cohorts and immunity delay:** people enroll on 28 consecutive days from the trial start, in equal numbers. Each daily cohort enters its arm 14 days after enrollment, spread over that day. Vaccine protection and waning begin at entry.
- **Eligible participants:** only people still susceptible enter, split 1:1. The target is 4,000; each arm gets 1,995 to 2,002.
- **Follow-up window:** each person is counted for 14, 28, 56 or 84 days from entry.
- **Endpoint:** symptomatic cases (half of infections), dated by infection.
- **Person-time:** days spent uninfected during follow-up. It ends at *any* infection, including an asymptomatic one.
- **Expected values:** each cohort is one run with all numbers multiplied by 1,000 and the counts divided back (fixed seed), so counts are close to expected values and need not be whole.

| Estimator | VE (%) | Approximate 95% range: `100 * (1 - RR * exp(±1.96 * se))` |
|---|---|---|
| Cumulative risk (primary) | `100 * (1 - (a/n1) / (c/n0))` | `se = sqrt(1/a - 1/n1 + 1/c - 1/n0)` |
| Incidence rate | `100 * (1 - (a/T1) / (c/T0))` | `se = sqrt(1/a + 1/c)` |

`a`, `c`: vaccine and placebo cases; `n1`, `n0`: eligible participants; `T1`, `T0`: person-time; `RR`: the risk or rate ratio.

A range (the whiskers in the figures) shows roughly how much the VE of a **single trial** of this size would vary. It is **not a significance test**, and overlapping ranges do not test AoN against leaky. No power analysis exists yet.

**Status** of each result: `ok`; `sparse` (fewer than 10 expected cases in an arm); `no_placebo_cases` (VE blank); `no_vaccine_cases` (VE 100, ranges blank). This run has only `ok` and `sparse`.

## Outputs

| File | Contents |
|---|---|
| `results/fixed_n_results.csv` | One row per scenario: settings, eligible counts, cases, risks, person-time, both VEs with ranges, status, seed; `incidence_at_start_per_100k` is new infections per day on the start day |
| `results/epidemic_curve.csv` | Daily new infections per 100,000 without a trial, days 0 to 250 |
| `results/validation.csv` | Each scenario's simulated and independently calculated values, differences, tolerances, pass/fail |
| `figures/epidemic.png` | Epidemic curve, peak, and the seven **recruitment (enrollment)** windows; entry to the arms is 14 days later |
| `figures/ve_grid_{risk,rate}_{nowaning,waning}.png` | VE by follow-up, one panel per start |
| `figures/ve_by_start_{nowaning,waning}.png` | Cumulative-risk VE by start, 28-day follow-up |
| `figures/ve_by_followup_{nowaning,waning}.png` | Cumulative-risk VE by follow-up, start at the peak |

In the figures, hatched bars are `sparse`. Case counts under the bars are the mean of the two vaccines' expected placebo cases (the two differ by less than 1%).

## Results

Without waning. VE cells are `AoN / leaky` in percent.

| Start | Day | Incidence at start (per 100,000 per day) | Placebo cases, 28 d | Risk VE, 28 d | Risk VE, 84 d | Rate VE, 84 d |
|---|---|---|---|---|---|---|
| -30% | 53 | 487 | 282 | 59.9 / 55.6 | 59.9 / 54.5 | 67.3 / 62.4 |
| -20% | 61 | 821 | 215 | 59.8 / 56.6 | 59.8 / 56.0 | 65.2 / 61.6 |
| -10% | 68 | 1,123 | 154 | 59.9 / 57.5 | 59.8 / 57.1 | 63.6 / 61.0 |
| 0% | 76 | 1,278 | 96 | 59.9 / 58.5 | 59.9 / 58.4 | 62.2 / 60.7 |
| +10% | 84 | 1,118 | 55 | 59.9 / 59.1 | 59.8 / 59.1 | 61.1 / 60.4 |
| +20% (one sparse row) | 91 | 825 | 32 | 60.0 / 59.2 | 59.9 / 59.3 | 60.7 / 60.1 |
| +30% (all sparse) | 99 | 502 | 17 | 59.7 / 59.9 | 59.6 / 60.0 | 60.0 / 60.4 |

- **Cumulative-risk VE:** AoN stays at about 60% (59.6 to 60.0). Leaky falls below 60% as exposure accumulates (54.5 to 60.1), most for early starts with long follow-up. Values just above 60% occur only in sparse +30% rows and are simulation noise: without waning, leaky VE cannot exceed 60% in this model.
- **Incidence-rate VE:** AoN rises with follow-up for starts -30% to +20%, up to 67.3% (flat at about 60% for +30%). Leaky also departs from 60% for early starts with long follow-up, but less: 59.7 to 62.4. The independent calculation shows the same pattern. In both cases the two arms accumulate person-time differently as people are infected.
- **With waning,** cumulative-risk VE is 54.1 to 58.1 for AoN and 49.5 to 58.6 for leaky; incidence-rate VE is 56.5 to 62.0 and 56.7 to 58.8.
- **AoN vs leaky:** the largest gap in cumulative-risk VE is 5.4 points (-30%, 84 days, no waning). In the late-start rows where leaky comes out above AoN (+30%; with waning also +20%), the gap is under 0.7 points and the independent calculation has AoN higher, so the reversal is simulation error.
- **Precision:** cases, not incidence on the start day, drive the ranges. Starts -30% and +30% begin at similar incidence but have 282 and 17 placebo cases (28 days). AoN risk VE ranges at 28 days, no waning: 50.6 to 67.5 (-30%), 42.0 to 72.3 (peak), 2.4 to 83.4 (+30%). Follow-up beyond 56 days adds few cases.
- **No single trial clearly separates the vaccines:** in every scenario the two ranges overlap and each estimate lies inside the other's range (this is not a test).
- **Sparse rows (17 of 112):** all 16 rows at +30%, plus AoN without waning at +20% with 14 days (9.95 vaccine cases; leaky has 10.004).

## Independent check

`check.py` recomputes all 112 scenarios without epydemix: it solves the epidemic as differential equations (scipy), then applies a formula for each participant's chance of staying uninfected from entry to the end of follow-up, averaged over entry times. It uses the same parameters, peak and start days, so it tests the implementation, not the modeling assumptions. The sweep exits with an error, after writing `validation.csv`, if any row is outside tolerance.

| Starts | Allowed VE difference (both estimators) | Largest here (risk / rate) | Allowed placebo-risk difference | Largest here |
|---|---|---|---|---|
| -30% to +10% | 1.0 point | 0.48 / 0.51 | 3% | 2.1% |
| +20%, +30% | 2.0 points | 0.74 / 0.75 | 6% | 3.4% |

All 112 rows pass. The largest VE gaps are leaky with waning at late starts, where the simulation is higher than the check; the cause has not been investigated. Do not read VE differences below about 0.75 points as effects without comparing `validation.csv`.

## Problems in the original scripts

`AoNinfluenzaModel.py`, `LeakyInfluenzaModel.py` and `BaseInfluenzaModel.py` are **unchanged**. The code in `src/csci5897_finalproject/` uses repaired copies with the same compartment names.

| # | Problem (lines: AoN / leaky / base) | Repair |
|---|---|---|
| 1 | Both exits from `E` use full `sigma`, halving the latent period (100-147 / 93-136 / 58-59) | `0.5*sigma` on each of every `E→I` and `E→A` pair |
| 2 | `beta` 0.486 gives R0 1.10 (51-52 / 50-51 / 35-36) | `beta` computed from R0 |
| 3 | 1-day time step inflates spread (154 / 147 / 66) | `dt = 0.025` days |
| 4 | Recruitment rate enrolls about 80, fewer for later starts (71-91 / 67-84 / none) | epydemix `scheduled` transition, in people per day |
| 5 | Recruitment length hard-coded; a later end date errors, an earlier one errors (AoN) or is ignored (leaky) (71-81 / 67-75 / none) | Replaced by start day and length |
| 6 | Asymptomatic participants move to the general `A`, leaving their arm (117-147 / 109-136 / none) | Separate asymptomatic compartments per arm, all infectious |
| 7 | VE reads recovered symptomatic compartments on the last day, without denominators (169-174 / 162-167 / none) | Infections counted inside each follow-up window |

## Limitations

- No age structure, which likely explains part of the difference from the paper (not tested).
- Trial vaccination does not affect transmission. An earlier one-off test with the full trial (not part of this code) changed placebo cases by 2 to 4% and VE by at most 0.15 points.
- Asymptomatic infections are not cases but do end person-time; a real trial would not see them.
- Cases are dated by infection, about 1.5 days before symptom onset.
- The peak day, and so each start day, depends on the arbitrary 10 initial infections.
- Waning results differ from the paper's (AoN, trial at peak, 28 days: 56.9% here, their influenza 59.4%); their method is not published in enough detail to explain it.
- The 0.025-day time step leaves up to a few percent error in absolute risk; VE is much less affected.
- The incidence-rate range has not been checked by simulation. In an earlier one-off test, the cumulative-risk range captured 92 to 95% of simulated trials; it is least accurate for sparse scenarios.
- Do not compare against the paper's influenza labels in Figure 4 or the `q` rows of Table S3, which appear copied from the COVID-like results.
