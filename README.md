# Trial timing and vaccine efficacy: all-or-nothing vs leaky vaccines

CSCI 4897 final project by Kaya Pugh, Willie Chuter and Brendan McCall: *How Timing of Randomized Control Trials Relative to Epidemic Peak Affects Sample Sizes Needed to Achieve Statistically Significant Vaccine Efficacy*. Reference: Kim et al. (2025), doi:10.1080/21645515.2025.2467554.

This milestone fixes the trial at 4,000 participants and measures vaccine efficacy (VE) across trial start times and follow-up lengths for two vaccine types. **Sample size and power are not analysed yet.** Full design: `docs/superpowers/specs/2026-11-29-fixed-n-aon-leaky-ve-design.md`.

## Run it

Requires [uv](https://docs.astral.sh/uv/). `uv run` installs the locked dependencies itself.

```sh
uv run python -m csci5897_finalproject.sweep   # simulate and check; writes results/
uv run python -m csci5897_finalproject.plots   # draws figures/ from results/ (no simulation)
uv run python scripts/assumption_checks.py     # the two checks quoted under Limitations
uv run pytest                                  # tests
```

The sweep and the tests each took about 70 seconds on the machine that made these results; the sweep uses all cores. A second run there gave identical CSV files. Options: `sweep --out DIR --workers N --seed N`; `plots --results DIR --figures DIR`.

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

The table and the figures show one random seed. At +20% and +30%, a VE value moves by up to 1.2 points between six seeds, and the AoN-minus-leaky difference by up to 1.5 points; in this run that difference is under 1 point in every row at those starts. **AoN-vs-leaky differences at +20% and +30% are therefore not resolved**, and which late rows show leaky above AoN depends on the seed. At +10% the difference (under 1 point in this run) is also within the noise: one row there reverses in two of the six seeds. At the peak (0%), the two 14-day differences (1.0 points without waning, 0.8 with) are also smaller than that start's seed noise of 1.08 points (see [Seed noise](#seed-noise)).

- **Cumulative-risk VE:** AoN stays at about 60% (59.6 to 60.0). Leaky falls below 60% as exposure accumulates (54.5 to 60.1), most for early starts with long follow-up. In this run, values just above 60% occur only in sparse +30% rows; they are simulation noise: without waning, leaky VE cannot exceed 60% in this model.
- **Incidence-rate VE:** AoN rises with follow-up for starts -30% to +20%, up to 67.3%. At +30% it is 59.9 to 60.0% in this run with no steady rise; the independent calculation rises slightly there, from 60.2% at 14 days to 60.4% at 84, which is less than the seed noise. Leaky also departs from 60% for early starts with long follow-up, but less: 59.7 to 62.4. The independent calculation shows the same pattern. In both cases the two arms accumulate person-time differently as people are infected.
- **With waning,** cumulative-risk VE is 54.1 to 58.1 for AoN and 49.5 to 58.6 for leaky; incidence-rate VE is 56.5 to 62.0 and 56.7 to 58.8.
- **AoN vs leaky:** the largest gap in cumulative-risk VE is 5.4 points (-30%, 84 days, no waning). In this run, leaky comes out above AoN in 12 late-start rows (+30%; with waning also +20%), by under 0.7 points; the independent calculation has AoN higher in all of them, so the reversal is simulation error. Across the six seeds, 0 to 12 rows reverse, all at +10% or later (at +10% only the 14-day row with waning).
- **Precision:** cases, not incidence on the start day, drive the ranges. Starts -30% and +30% begin at similar incidence but have 282 and 17 placebo cases (28 days). AoN risk VE ranges at 28 days, no waning: 50.6 to 67.5 (-30%), 42.0 to 72.3 (peak), 2.4 to 83.4 (+30%). Follow-up beyond 56 days adds few cases.
- **No single trial clearly separates the vaccines:** in every scenario the two ranges overlap and each estimate lies inside the other's range (this is not a test).
- **Sparse rows (17 of 112):** all 16 rows at +30%, plus AoN without waning at +20% with 14 days. That last one is marginal (9.95 vaccine cases against a threshold of 10; leaky has 10.004): across the six seeds the row has 9.8 to 10.0 cases for AoN and 9.8 to 10.1 for leaky.

## Independent check

`check.py` recomputes all 112 scenarios without epydemix: it solves the epidemic as differential equations (scipy), then applies a formula for each participant's chance of staying uninfected from entry to the end of follow-up, averaged over entry times. It uses the same parameters, peak and start days, so it tests the implementation, not the modeling assumptions. The sweep exits with an error, after writing `validation.csv`, if any row is outside tolerance.

| Starts | Allowed VE difference (both estimators) | Largest here (risk / rate) | Allowed placebo-risk difference | Largest here |
|---|---|---|---|---|
| -30% to +10% | 1.0 point | 0.48 / 0.51 | 3% | 2.1% |
| +20%, +30% | 2.0 points | 0.74 / 0.75 | 6% | 3.4% |

All 112 rows pass. The largest VE gaps in this run are leaky with waning at starts +20% and +30%, where the simulation's cumulative-risk VE is 0.52 to 0.74 points above the check. This excess is consistent with seed noise: across the six seeds below, the cumulative-risk VE difference in those same rows runs from -0.53 to +0.74, so its size and sign change with the seed.

### Seed noise

Each cohort is one random run, so results move with the seed. The table gives the largest difference between any two of six runs, over all vaccines, waning rates and follow-ups: the default seed and seeds 0, 1, 3, 4 and 5. All six have peak day 76 and therefore the same start days. These are the largest values seen in six runs, not limits.

| Start | Risk VE (points) | Rate VE (points) | AoN minus leaky, risk VE (points) |
|---|---|---|---|
| -30% | 0.43 | 0.43 | 0.44 |
| -20% | 0.56 | 0.55 | 0.61 |
| -10% | 0.56 | 0.55 | 0.62 |
| 0% | 0.99 | 0.98 | 1.08 |
| +10% | 0.88 | 0.88 | 1.06 |
| +20% | 1.18 | 1.19 | 1.47 |
| +30% | 1.12 | 1.12 | 1.13 |

Do not read a difference smaller than the figure for its start as an effect without comparing `validation.csv`. All six runs passed all 112 rows; the closest to a limit was placebo risk, 2.8% against 3% (starts to +10%) and 4.0% against 6% (later).

To reproduce this section and the other six-seed figures (`results/` must hold the default-seed run):

```sh
for s in 0 1 3 4 5; do
  uv run python -m csci5897_finalproject.sweep --out /tmp/seeds/seed$s --seed $s
done
uv run python - <<'EOF'
import pandas as pd

dirs = ["results"] + [f"/tmp/seeds/seed{s}" for s in (0, 1, 3, 4, 5)]
runs, checks = (pd.concat(pd.read_csv(f"{d}/{name}.csv").assign(run=d.split("/")[-1]) for d in dirs)
                for name in ("fixed_n_results", "validation"))
keys = ["waning_rate", "start_offset_pct", "followup_days"]
ve = runs.pivot_table(index=keys + ["run"], columns="vaccine_model", values=["ve_risk_pct", "ve_rate_pct"])
ve["gap", ""] = ve["ve_risk_pct", "aon"] - ve["ve_risk_pct", "leaky"]
spread = (ve.groupby(keys).max() - ve.groupby(keys).min()).groupby("start_offset_pct").max()
print(pd.DataFrame({"risk": spread["ve_risk_pct"].max(axis=1), "rate": spread["ve_rate_pct"].max(axis=1),
                    "aon_minus_leaky": spread["gap", ""]}).round(2))
print("rows with leaky above AoN", (ve["gap", ""] < 0).groupby("run").sum(), sep="\n")
print("of those, at +10% or earlier", ve[ve["gap", ""] < 0].query("start_offset_pct <= 10").index.tolist())
late = checks.query("vaccine_model == 'leaky' and waning_rate > 0 and start_offset_pct >= 20")
print("leaky waning late rows, simulation - check", late.groupby("run").ve_risk_diff.agg(["min", "max"]).round(2), sep="\n")
checks["early"] = checks.start_offset_pct <= 10
print("all passed", checks.passed.all())
print(checks.assign(risk=checks.risk_diff_pct.abs()).groupby("early").risk.max().round(1))
marginal = runs.query("waning_rate == 0 and start_offset_pct == 20 and followup_days == 14")
print(marginal[["run", "vaccine_model", "cases_vaccine"]].round(2).to_string(index=False))
EOF
```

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
- Trial vaccination does not affect transmission. `scripts/assumption_checks.py` estimates what this leaves out in the differential equations, with the vaccine arm changing the susceptibles (AoN: the protected 60% of its 2,000 people leave them; leaky: all 2,000 are infected at 40% of the normal rate; no waning; starts -30% and peak; 28 and 84 days): expected placebo cases fall by 2.3 to 3.7%, cumulative-risk VE changes by at most 0.16 points and incidence-rate VE by at most 0.22.
- Asymptomatic infections are not cases but do end person-time; a real trial would not see them.
- Cases are dated by infection, about 1.5 days before symptom onset.
- The peak day, and so the start days, depend on the arbitrary 10 initial infections and on the random seed. The curve is flat at the top (days 75 to 77 are within about 0.2% in `results/epidemic_curve.csv`), so a seed can move the peak by a day: seed 2 gives day 75 and seed 8 day 77. Start days are computed from the peak, so most move with it (a peak of 75 puts every start except -10% one or two days earlier).
- Waning results differ from the paper's (AoN, trial at peak, 28 days: 56.9% here, their influenza 59.4%); their method is not published in enough detail to explain it.
- The 0.025-day time step leaves up to a few percent error in absolute risk; VE is much less affected.
- The incidence-rate range has not been checked by simulation. Assuming independent binomial case counts in the two arms, the cumulative-risk range captured 93.1 to 95.1% of simulated trials in the 95 `ok` rows (median 94.7%) and 91.0 to 93.3% in the 17 `sparse` rows (median 92.5%); trials with no placebo cases count as missed (`scripts/assumption_checks.py`).
- Do not compare against the paper's influenza labels in Figure 4 or the `q` rows of Table S3, which appear copied from the COVID-like results.
