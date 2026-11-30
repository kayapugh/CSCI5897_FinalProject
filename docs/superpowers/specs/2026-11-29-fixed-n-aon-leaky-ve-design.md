# Design: fixed-sample-size AoN vs leaky vaccine efficacy comparison

Date: 2026-11-29. Status: approved by delegation (2026-11-29: Willie asked the assistant to finish it, plan and implement without further input). Branch: `feature/comp-leaky-AoN`.
Items marked **(call)** were chosen by the assistant and can be overruled.

## 1. Intent

CSCI 4897 final project (Kaya Pugh, Willie Chuter, Brendan McCall): *How Timing of Randomized Control Trials Relative to Epidemic Peak Affects Sample Sizes Needed to Achieve Statistically Significant Vaccine Efficacy*. Reference: Kim et al. (2025), doi:10.1080/21645515.2025.2467554.

Research questions:

1. How does incidence at the time of the study affect the sample size needed for a desired power?
2. How does study length affect the efficacy estimate and its power?
3. How do these relationships differ between leaky and all-or-nothing (AoN) vaccines?

This milestone holds the sample size at 4,000 and measures vaccine efficacy (VE) across trial start times and follow-up lengths for both vaccines. It answers parts of 2 and 3, and saves what question 1 and the power analysis need. The code is a tool for a 5 to 7 page report.

## 2. Goals, non-goals, anti-goals

**Goals**
- AoN and leaky run under identical epidemic and trial settings.
- Start time and follow-up length vary systematically.
- Expected cases, VE (two estimators) and uncertainty ranges saved to CSV.
- Figures regenerate from the CSV without rerunning simulations.
- Another team member reproduces everything with documented commands.
- Results agree with an independent calculation.

**Non-goals**
- Sample-size and power analysis (next milestone).
- Sweeping recruitment length (kept as a parameter, fixed at 28 days).
- Age structure, non-pharmaceutical interventions, COVID-like scenario.
- Reproducing the paper's numbers.
- Estimating R0 from data.

**Anti-goals**
- Editing the team's existing model scripts.
- Building a second modeling framework instead of using the team's models and epydemix.
- Tuning anything so that an expected VE trend appears.

## 3. Approaches

| Approach | Trade-off | Decision |
|---|---|---|
| A. Repaired copies of the team's AoN, leaky and base models in new files, run with epydemix | Reuses team structure and engine; two versions of the models exist | **Picked** |
| B. Edit the original scripts | One version; changes teammates' files and figures | Rejected |
| C. Base epidemic only, trial computed by formula | Least code, fastest; little reuse | Used only as the independent check |
| D. Rewrite the trial compartments as differential equations | Exact; most work and no reuse of the engine | Rejected |

C was picked first, because individual follow-up was assumed impractical in the team's models. A test showed it is practical (one run per enrollment day), so A replaced it.

## 4. Scenarios

| Setting | Value |
|---|---|
| Vaccine | AoN, leaky; nominal VE 0.6 |
| Waning rate per day | 0 (primary), 0.0056 (secondary) |
| Trial start | -30, -20, -10, 0, +10, +20, +30% of peak day |
| Follow-up F (days) | 14, 28, 56, 84 |
| Recruitment | 28 consecutive days, equal daily numbers |
| Immunity delay | 14 days |
| Participants | 4,000, split 1:1 |

2 x 2 x 7 x 4 = 112 result rows.

**Peak day** is the day with the most new infections (`S_to_E` daily flow) in the repaired base model: day 76, counting 2024-01-01 as day 0. Trial start = `round(peak * (1 + offset))`, giving days 53, 61, 68, 76, 84, 91, 99.

## 5. Epidemic and model repairs

| Parameter | Value |
|---|---|
| Population N | 100,000 |
| Initial infectious (`I`) | 10 **(call: team's value)** |
| R0 | 1.46 |
| `beta` | `R0 * gamma / (0.5 + 0.5 * 0.5)` = 0.6424 |
| `beta_a` | `0.5 * beta` |
| `sigma` | 0.666 (latent 1.5 days) |
| `gamma` | 0.33 (infectious about 3 days) **(call: team's latest value; the paper's Figure 1 shows 5 days for mild cases)** |
| Asymptomatic share | 0.5 |

Repaired copies keep the team's compartment names and transitions, with these changes:

| # | Problem in the original (lines: AoN / leaky / base) | Repair |
|---|---|---|
| 1 | Both exits from `E` use full `sigma`, halving the latent period (100-147 / 93-136 / 58-59) | `0.5*sigma` on each of every `E→I` and `E→A` pair |
| 2 | `beta` 0.486 gives R0 1.10 (51-52 / 50-51 / 35-36) | `beta` from R0 as above |
| 3 | 1-day time step inflates spread (154 / 147 / 66) | `dt = 0.025` days |
| 4 | Recruitment rate enrolls about 80, fewer for later starts (71-91 / 67-84 / none) | epydemix `scheduled` transition, in people per day |
| 5 | Recruitment length hard-coded; a later end date errors, an earlier one errors (AoN) or is ignored (leaky) (71-81 / 67-75 / none) | Replaced by start day and length |
| 6 | Asymptomatic participants move to the general `A`, leaving their arm (117-147 / 109-136 / none) | Add `Ap`, `PA` and vaccine-arm `Av`, `Avf` (AoN only), `VA`; every susceptible group is infected by all of them with `beta_a` (times `1-VE` for leaky `V`) |
| 7 | VE reads recovered symptomatic compartments on the last day, without denominators (169-174 / 162-167 / none) | Count infection flows inside each follow-up window |

Fixes 1 to 3 belong together: with the old `beta`, the epidemic is unfinished at the end of the original simulation window.

Vaccine mechanics are the team's. AoN: on entry, a share `VE` of the vaccine arm goes to `V` (never infected) and the rest to `Svf`. Leaky: all go to `V`, infected at `(1-VE)` times the normal rate. In both, `V → Sv` at rate `w`, and `Sv` is fully susceptible.

A stash on the original author's machine (`stash@{0}`) holds a partial fix for problem 5. It is not used.

## 6. Trial and follow-up

**Cohorts.** For each enrollment day `e = start + k`, `k = 0..27`, run the model once with one cohort of 4000/28 people. Following Kim et al., the cohort moves from `S` into the arms on entry day `d0 = e + 14`, spread over that day. Only people still susceptible enter, so 4,000 is the number of **eligible** participants (about 1,995 to 2,002 per arm because of competing transitions). The vaccine acts and starts waning from entry.

**Scaling.** Multiply population, initial infectious and cohort size by `K = 1000`, so one stochastic epydemix run behaves like its expected value; divide all counts by `K`. Use a fixed seed derived from the scenario and record it.

**Trial effect on transmission.** Each run vaccinates only its own cohort, so the trial has effectively no effect on the epidemic.

**Follow-up.** Each person is counted from entry for F days. With `x[d]` the arm's new infections during day `d` and `s[d]` its uninfected count at the end of day `d`:

- infections = `sum(x[d0 : d0+F]) + 0.5 * x[d0+F]` (Python slice: end excluded)
- cases = `0.5 * infections` (symptomatic endpoint **(call)**, counted by infection date, not symptom onset)
- person-time = `0.5 * s[d0] + sum(s[d0+1 : d0+F]) + 0.5 * s[d0+F]` days, ending at **any** infection **(call)**

Uninfected compartments: `Sp`; AoN `Svf`, `V`, `Sv`; leaky `V`, `Sv`. Infection flows: `Sp_to_Ep`; AoN `Svf_to_Evf`, `Sv_to_Ev`; leaky `V_to_Ev`, `Sv_to_Ev`. A scenario is the sum over its 28 cohorts; one run per cohort covers all four F.

## 7. Estimators

`a`, `c`: vaccine and placebo cases. `n1`, `n0`: eligible participants. `T1`, `T0`: person-time. Values are expected counts and need not be whole numbers.

| Estimate | Formula | 95% range: `100 * (1 - RR * exp(±1.96 * se))` |
|---|---|---|
| Cumulative risk (primary) | `100 * (1 - (a/n1) / (c/n0))` | `se = sqrt(1/a - 1/n1 + 1/c - 1/n0)` |
| Incidence rate | `100 * (1 - (a/T1) / (c/T0))` | `se = sqrt(1/a + 1/c)` **(call)** |

The range approximates how much one real trial of this size would vary. It is not a significance test, and overlapping ranges do not test AoN against leaky.

- `c = 0`: VE and ranges blank, status `no_placebo_cases`.
- `a = 0` with `c > 0`: VE 100, ranges blank, status `no_vaccine_cases`.
- `a < 10` or `c < 10`: status `sparse` **(call)**.
- Otherwise `ok`. VE is never clipped.

## 8. Independent check

A separate calculation that shares no model code with epydemix.

1. Solve the base SEIAR as differential equations (scipy). `lambda(t) = beta * (I + 0.5*A) / N`, `L(t)` its integral.
2. For entry time `u` uniform over the 28 entry days, follow from `u` to `u+F`. Protected share `f`, hazard multiplier `m`: placebo `f=0, m=1`; AoN `f=0.6, m=0`; leaky `f=1, m=0.4`.
3. With `dL = L(t) - L(u)`: protected uninfected `P(t) = f * exp(-w*(t-u) - m*dL)`; unprotected uninfected `Q(t) = exp(-dL) * ((1-f) + integral_u^t w * P(s) * exp(L(s) - L(u)) ds)`. Risk = `1 - P(u+F) - Q(u+F)`; symptomatic risk is half. Person-time = integral of `P + Q`.
4. Average risk and person-time over entry times with equal weight, because the main run enters the same number of people on each entry day.

Use the same peak and start days as the main run.

**Pass thresholds**

| Starts | VE (both estimators) | Placebo risk |
|---|---|---|
| -30% to +10% | within 1.0 point | within 3% |
| +20%, +30% | within 2.0 points | within 6% |

Evidence from throwaway runs. At `dt = 0.05`, all 112 rows differed by at most 0.45 VE points and 4.2% in risk (starts to +10%), and 1.27 points and 7.2% (later starts). The risk gap is time-step error: at the peak and +20% starts it went from 1.9-5.7% at `dt = 0.05` to 0.7-2.8% at `dt = 0.025`. The full grid at 0.025 is first run by the implementation.

A failure makes the sweep exit with a message naming the scenarios, after writing `validation.csv`. Do not loosen thresholds without finding the cause.

## 9. Outputs

**`results/fixed_n_results.csv`**, one row per scenario, unrounded:
`vaccine_model, waning_rate, nominal_ve, start_offset_pct, peak_day, trial_start_day, recruitment_days, immunity_delay_days, followup_days, endpoint, incidence_at_start_per_100k, n_eligible_placebo, n_eligible_vaccine, cases_placebo, cases_vaccine, risk_placebo, risk_vaccine, persontime_placebo, persontime_vaccine, ve_risk_pct, ve_risk_lo, ve_risk_hi, ve_rate_pct, ve_rate_lo, ve_rate_hi, status, r0, scale, dt, seed`

`incidence_at_start_per_100k` is new infections per day on the trial start day in the base model.

**`results/epidemic_curve.csv`**: day, new infections per 100,000.
**`results/validation.csv`**: each scenario's main and check values, differences and pass/fail.

**Figures** (PNG, 300 dpi, matplotlib):

| File | Content | Use |
|---|---|---|
| `epidemic.png` | Daily incidence, peak and the seven recruitment windows | Report |
| `ve_grid_risk_nowaning.png` | One panel per start; x = follow-up; AoN and leaky bars with ranges; expected placebo cases under each x label | Report |
| `ve_grid_rate_nowaning.png` | Same, incidence rate | Report or appendix |
| `ve_grid_{risk,rate}_waning.png` | Same, with waning | Appendix |
| `ve_by_start_{nowaning,waning}.png` | Cumulative-risk VE by start, F = 28 | Extra |
| `ve_by_followup_{nowaning,waning}.png` | Cumulative-risk VE by follow-up, start at peak | Extra |

All VE panels share a y-axis from -20 to 100 **(call)**, mark nominal 60% with a line, and visibly mark `sparse` bars. Ranges that extend past the axis are cut off visibly.

The third report figure (required sample size) belongs to the next milestone.

## 10. Code and commands

In `src/csci5897_finalproject/`, small modules for: model builders, scenario runs, estimators, the independent check, and plotting. Plotting reads only the CSV files.

```
uv run python -m csci5897_finalproject.sweep      # simulate, check, write results/ (cohorts run in parallel processes)
uv run python -m csci5897_finalproject.plots      # figures/ from results/
uv run pytest                                     # fast tests
```

Declare `numpy`, `scipy`, `pandas` and `matplotlib` in `pyproject.toml` (already installed through epydemix). Add `pytest` as a development dependency. Document the commands and the definitions in `README.md`.

epydemix details that matter: set `model.population.Nk` to the scaled population; the `scheduled` transition takes one array entry per time step (not per day); daily output sums flows and keeps the last compartment value of each day.

## 11. Tests

Fast tests (single cohorts or small grids):

1. Each arm's compartments sum to the number that entered; nothing is negative.
2. Cases never decrease as F increases.
3. Window and person-time arithmetic on a hand-made series.
4. Estimator formulas on known counts, including unequal denominators, negative VE, zero cases and the sparse flag.
5. `beta = 0`: no trial cases, VE blank.
6. `nominal VE = 0`: both vaccines give VE within 2 points of zero.
7. AoN without waning: VE within 1 point of 60 at the peak start.
8. Same seed gives identical results.
9. Base model peak falls on day 75 to 77.
10. The independent check on a constant hazard matches hand formulas (AoN 60%; leaky 54.9% at cumulative hazard 0.42).

The full sweep additionally runs the section 8 comparison on all 112 rows.

## 12. Results of the full run (`results/`, not targets)

Without waning: AoN cumulative-risk VE is 59.6% to 60.0%; leaky is 54.5% to 60.1% (54.5% to 59.3% outside sparse rows), lowest for early starts with long follow-up; values above 60% are sparse +30% rows and are simulation noise. AoN incidence-rate VE rises with follow-up for starts -30% to +20%, to 67.3% for the earliest start (at +30% it is 59.9% to 60.0% with no steady rise, while the independent check rises from 60.2% to 60.4%); leaky incidence-rate VE is 59.7% to 62.4%. Results with fewer than 10 vaccine cases: AoN at +20% and 14 days (leaky has 10.004), and +30% at every follow-up; with waning, only +30%. Late starts have few cases. No single trial of 4,000 clearly separates the two vaccines. All 112 rows pass the section 8 check: largest VE differences 0.51 points (starts to +10%) and 0.75 (later); largest placebo-risk differences 2.1% and 3.4%.

## 13. Limitations for the report

- No age structure, which likely explains part of the difference from the paper (not tested).
- Trial vaccination does not affect transmission. `scripts/assumption_checks.py` (differential equations; AoN: the protected 60% of the 2,000 vaccinees leave the susceptibles; leaky: all 2,000 are infected at 40% of the normal rate; no waning; starts -30% and peak; F = 28 and 84): expected placebo cases fall by 2.3 to 3.7%, cumulative-risk VE changes by at most 0.16 points and incidence-rate VE by at most 0.22.
- Asymptomatic infections count as neither cases nor continuing person-time; a real trial would not see them.
- Cases are dated by infection, about 1.5 days before symptom onset.
- Peak day, and so the start days, depend on the arbitrary 10 initial infections and on the random seed (the curve is flat at the top, so a seed can move the peak by a day).
- Waning results differ from the paper's (AoN, trial at peak, F = 28: 56.9% here against their influenza 59.4%); their method is not published in enough detail to explain it.
- The `dt = 0.025` time step leaves up to a few percent error in absolute risk; VE is much less affected.
- The incidence-rate range has not been checked by simulation. With independent binomial case counts (`scripts/assumption_checks.py`), the cumulative-risk range captured 93.1 to 95.1% of simulated trials in `ok` rows (median 94.7%) and 91.0 to 93.3% in `sparse` rows (median 92.5%).
- Do not compare against the paper's influenza labels in Figure 4 or the `q` rows of Table S3, which appear copied from the COVID-like results.

## 14. Next milestone

Power and required sample size read only the results CSV (`risk_placebo`, `risk_vaccine`, eligible counts, status). Still to decide: formula or simulation, and whether significance means efficacy above zero or above a threshold. Required sizes will be numbers of eligible participants.

## 15. Left to the builder

Module and function names, how cohorts are cached or parallelized, plot styling and colors, test layout, whether results and figures are committed.

## Done when

The three commands work from a fresh clone, all 112 rows pass or are explained, the figures above exist, the original three scripts are unchanged, and the README lets a teammate reproduce the results.
