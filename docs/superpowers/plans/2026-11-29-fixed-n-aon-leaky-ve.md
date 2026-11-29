# Fixed-N AoN vs Leaky VE Comparison Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Reproducible commands that compare all-or-nothing (AoN) and leaky vaccine efficacy across trial start times and follow-up lengths with 4,000 participants, and save CSVs and figures.

**Architecture:** Repaired copies of the team's epydemix models are built by one function. Each enrollment-day cohort is one scaled-up epydemix run; a sweep sums 28 cohorts per scenario, applies two VE estimators, checks every row against an independent scipy calculation, and writes CSVs. Plotting reads only the CSVs.

**Tech Stack:** Python >=3.13, uv, epydemix 1.5.0, numpy, pandas, scipy, matplotlib, pytest.

**Spec:** `docs/superpowers/specs/2026-11-29-fixed-n-aon-leaky-ve-design.md` (read it with this plan).

## Global Constraints

- Never edit `AoNinfluenzaModel.py`, `LeakyInfluenzaModel.py`, `BaseInfluenzaModel.py`.
- Never push, open a PR, merge, or touch `git stash`. Commit locally on `feature/comp-leaky-AoN`.
- No new dependencies except `pytest` (dev). `numpy`, `scipy`, `pandas`, `matplotlib` are declared explicitly (already installed through epydemix).
- New code lives in `src/csci5897_finalproject/` and `tests/`.
- Defaults: N 100,000; initial `I` 10; R0 1.46; `beta = r0*gamma/((1-p)+p*q)` (= 0.6424); `sigma` 0.666; `gamma` 0.33; p = q = 0.5; nominal VE 0.6; 4,000 participants over 28 days; delay 14; follow-up 14, 28, 56, 84; offsets -30..30 by 10; waning 0 and 0.0056; scale 1000; dt 0.025; seed 20261129.
- Never tune a value or loosen a threshold to make a result or check pass. If a check fails, stop and report the numbers.
- Commands that must work: `uv run python -m csci5897_finalproject.sweep`, `uv run python -m csci5897_finalproject.plots`, `uv run pytest`.
- Keep modules small and plain: no class hierarchies, no options nobody asked for.

## Review Focus

1. `plots` run before `sweep` (or on the wrong folder): exits with a message naming the missing file and the sweep command. (Task 6)
2. A scenario with zero placebo cases (blank VE): CSVs and figures still produce, bar shown as "n/a". (Tasks 2, 6)
3. A follow-up window running past the simulated days: raises, never silently counts a shorter window. (Task 2)
4. Output folder does not exist yet: created. (Task 5)
5. A validation failure: `validation.csv` is still written and the command exits non-zero naming the scenarios. (Task 5)

## File Structure

| File | Responsibility |
|---|---|
| `config.py` | All parameters |
| `models.py` | Repaired epydemix models, cohort recruitment, arm definitions |
| `estimators.py` | Follow-up window counts and VE formulas |
| `simulate.py` | Run epydemix: base epidemic, one cohort |
| `check.py` | Independent calculation and comparison (no epydemix) |
| `sweep.py` | All scenarios, CSVs, exit status |
| `plots.py` | Figures from CSVs |

---

### Task 1: Configuration and repaired models

**Files:**
- Create: `src/csci5897_finalproject/config.py`, `src/csci5897_finalproject/models.py`, `tests/test_models.py`
- Modify: `pyproject.toml`, `uv.lock` (via `uv add`), `.gitignore` (add `__pycache__/`, `.pytest_cache/`)

**Interfaces:**
- Produces:
  - `config.Config` (frozen dataclass): `population=100_000, initial_infectious=10, r0=1.46, sigma=0.666, gamma=0.33, asymptomatic_share=0.5, asymptomatic_infectivity=0.5, nominal_ve=0.6, n_total=4000, recruitment_days=28, immunity_delay_days=14, followups=(14, 28, 56, 84), start_offsets_pct=(-30, -20, -10, 0, 10, 20, 30), waning_rates=(0.0, 0.0056), scale=1000, dt=0.025, seed=20261129, base_days=250, start_date="2024-01-01"`; properties `beta`, `beta_a`.
  - `config.VACCINES = ("aon", "leaky")`
  - `models.ArmSpec(entry, infections, uninfected, compartments)` (NamedTuple of tuples of str) and `models.ARMS[vaccine]["placebo" | "vaccine"]`
  - `models.build_model(kind: str, config: Config, waning: float = 0.0) -> EpiModel`, kind in `"base" | "aon" | "leaky"`
  - `models.add_cohort(model, kind: str, people_per_day: np.ndarray) -> None` — array has one entry per time step, both arms together

- [ ] **Step 1: Declare dependencies**

Run: `uv add numpy scipy pandas matplotlib && uv add --dev pytest`
Expected: both succeed; `pyproject.toml` lists them. Append `__pycache__/` and `.pytest_cache/` to `.gitignore`.

- [ ] **Step 2: Write the failing tests** (`tests/test_models.py`)

```python
import numpy as np
import pytest

from csci5897_finalproject.config import Config
from csci5897_finalproject.models import ARMS, add_cohort, build_model


def test_beta_gives_r0_146():
    c = Config()
    assert c.beta == pytest.approx(0.6424, abs=1e-4)
    assert c.beta_a == pytest.approx(c.beta / 2)


@pytest.mark.parametrize("kind", ["aon", "leaky"])
def test_every_susceptible_group_is_infected_by_every_infectious_compartment(kind):
    m = build_model(kind, Config())
    infectious = {c for c in m.compartments if c.startswith(("I", "A"))}
    susceptible = {"S", "Sp", "Sv"} | ({"Svf"} if kind == "aon" else {"V"})
    got = {(t.source, t.params[1]) for t in m.transitions_list if t.kind == "mediated"}
    assert got == {(s, i) for s in susceptible for i in infectious}


@pytest.mark.parametrize("kind", ["base", "aon", "leaky"])
def test_latent_exits_split_sigma(kind):
    m = build_model(kind, Config())
    exits = {}
    for t in m.transitions_list:
        if t.source.startswith("E"):
            exits.setdefault(t.source, []).append(t.params)
    assert exits
    for params in exits.values():
        assert sorted(params) == ["(1-p_asym)*sigma", "p_asym*sigma"]


def test_infected_trial_participants_stay_in_their_arm():
    for kind, arms in ARMS.items():
        m = build_model(kind, Config())
        add_cohort(m, kind, np.zeros(1))
        for arm in arms.values():
            for t in m.transitions_list:
                if t.source in arm.compartments:
                    assert t.target in arm.compartments, (kind, t.source, t.target)
```

- [ ] **Step 3: Run tests, expect failure**

Run: `uv run pytest tests/test_models.py -q`
Expected: FAIL (module not found).

- [ ] **Step 4: Write `config.py` and `models.py`**

`beta = r0 * gamma / ((1 - p) + p * q)`. The model definitions are the team's, repaired:

```python
SYMPTOMATIC = {"base": ["I"], "aon": ["I", "Ip", "Ivf", "Iv"], "leaky": ["I", "Ip", "Iv"]}
ASYMPTOMATIC = {"base": ["A"], "aon": ["A", "Ap", "Avf", "Av"], "leaky": ["A", "Ap", "Av"]}
# susceptible, exposed, suffix on beta
INFECTION = {
    "base": [("S", "E", "")],
    "aon": [("S", "E", ""), ("Sp", "Ep", ""), ("Svf", "Evf", ""), ("Sv", "Ev", "")],
    "leaky": [("S", "E", ""), ("Sp", "Ep", ""), ("Sv", "Ev", ""), ("V", "Ev", "*(1-VE)")],
}
# exposed, symptomatic, symptomatic recovered, asymptomatic, asymptomatic recovered
COURSE = {
    "base": [("E", "I", "R", "A", "R")],
    "aon": [("E", "I", "R", "A", "R"), ("Ep", "Ip", "PI", "Ap", "PA"),
            ("Evf", "Ivf", "VI", "Avf", "VA"), ("Ev", "Iv", "VI", "Av", "VA")],
    "leaky": [("E", "I", "R", "A", "R"), ("Ep", "Ip", "PI", "Ap", "PA"), ("Ev", "Iv", "VI", "Av", "VA")],
}
COMPARTMENTS = {
    "base": ["S", "E", "I", "A", "R"],
    "aon": ["S", "E", "I", "A", "R", "Sp", "Ep", "Ip", "PI", "Ap", "PA",
            "Svf", "Evf", "Ivf", "Avf", "V", "Sv", "Ev", "Iv", "Av", "VI", "VA"],
    "leaky": ["S", "E", "I", "A", "R", "Sp", "Ep", "Ip", "PI", "Ap", "PA",
              "V", "Sv", "Ev", "Iv", "Av", "VI", "VA"],
}
```

`build_model`: `EpiModel(name=..., compartments=..., parameters={"beta", "beta_a", "gamma", "sigma", "p_asym", "VE", "w"})`; set `model.population.Nk = np.array([config.population * config.scale])`. For each `INFECTION` row add mediated transitions with `params=("beta"+suffix, i)` for symptomatic `i` and `("beta_a"+suffix, a)` for asymptomatic `a`. For each `COURSE` row: `E→I` spontaneous `"(1-p_asym)*sigma"`, `E→A` `"p_asym*sigma"`, `I→rec` and `A→rec` `"gamma"`. For aon and leaky add `V→Sv` spontaneous `"w"`.

`add_cohort`: `kind="scheduled"` transitions from `S`, `params=(share * people_per_day,)`. Shares: both kinds `Sp` 0.5; aon `Svf` `0.5*(1-VE)`, `V` `0.5*VE` (VE read from `model.parameters["VE"]`); leaky `V` 0.5.

`ARMS`: placebo (both kinds): entry `S_to_Sp`; infections `Sp_to_Ep`; uninfected `Sp`; compartments `Sp, Ep, Ip, Ap, PI, PA`. AoN vaccine: entry `S_to_Svf, S_to_V`; infections `Svf_to_Evf, Sv_to_Ev`; uninfected `Svf, V, Sv`; compartments `Svf, Evf, Ivf, Avf, V, Sv, Ev, Iv, Av, VI, VA`. Leaky vaccine: entry `S_to_V`; infections `V_to_Ev, Sv_to_Ev`; uninfected `V, Sv`; compartments `V, Sv, Ev, Iv, Av, VI, VA`.

- [ ] **Step 5: Run tests, expect pass**

Run: `uv run pytest tests/test_models.py -q`
Expected: all pass.

- [ ] **Step 6: Commit** — `git add pyproject.toml uv.lock src tests && git commit -m "feat: add config and repaired trial models"`

---

### Task 2: Follow-up windows and VE estimators

**Files:**
- Create: `src/csci5897_finalproject/estimators.py`, `tests/test_estimators.py`

**Interfaces:**
- Produces:
  - `window_counts(infections: np.ndarray, uninfected: np.ndarray, entry_day: int, followup: int) -> tuple[float, float]` → `(infections, person_time)`
  - `estimate_ve(cases_vaccine, cases_placebo, n_vaccine, n_placebo, pt_vaccine, pt_placebo) -> dict` with keys `risk_vaccine, risk_placebo, ve_risk_pct, ve_risk_lo, ve_risk_hi, ve_rate_pct, ve_rate_lo, ve_rate_hi, status`
  - `SPARSE_CASES = 10`

- [ ] **Step 1: Write the failing tests**

```python
import math

import numpy as np
import pytest

from csci5897_finalproject.estimators import estimate_ve, window_counts


def test_window_counts_by_hand():
    x = np.array([0, 0, 2, 4, 6, 8, 10.0])
    s = np.array([10, 9, 8, 7, 6, 5, 4.0])
    assert window_counts(x, s, entry_day=2, followup=3) == (16.0, 19.5)


def test_window_past_end_of_series_raises():
    with pytest.raises(ValueError):
        window_counts(np.zeros(5), np.zeros(5), entry_day=2, followup=3)


def test_known_counts_and_ranges():
    r = estimate_ve(40, 100, 1000, 1000, 1000, 1000)
    assert r["status"] == "ok"
    assert (r["risk_vaccine"], r["risk_placebo"]) == (0.04, 0.1)
    assert r["ve_risk_pct"] == pytest.approx(60)
    assert (r["ve_risk_lo"], r["ve_risk_hi"]) == pytest.approx((42.89, 71.98), abs=0.01)
    assert r["ve_rate_pct"] == pytest.approx(60)
    assert (r["ve_rate_lo"], r["ve_rate_hi"]) == pytest.approx((42.28, 72.28), abs=0.01)


def test_unequal_denominators_and_negative_ve():
    assert estimate_ve(30, 100, 500, 1000, 1, 1)["ve_risk_pct"] == pytest.approx(40)
    assert estimate_ve(150, 100, 1000, 1000, 1, 1)["ve_risk_pct"] == pytest.approx(-50)


def test_rate_uses_person_time():
    assert estimate_ve(40, 100, 1000, 1000, 2000, 1000)["ve_rate_pct"] == pytest.approx(80)


def test_no_placebo_cases_is_blank():
    r = estimate_ve(0, 0, 1000, 1000, 1000, 1000)
    assert r["status"] == "no_placebo_cases"
    for k in ("ve_risk_pct", "ve_risk_lo", "ve_risk_hi", "ve_rate_pct", "ve_rate_lo", "ve_rate_hi"):
        assert math.isnan(r[k])


def test_no_vaccine_cases():
    r = estimate_ve(0, 50, 1000, 1000, 1000, 1000)
    assert r["status"] == "no_vaccine_cases"
    assert r["ve_risk_pct"] == 100 and r["ve_rate_pct"] == 100
    assert math.isnan(r["ve_risk_lo"]) and math.isnan(r["ve_rate_hi"])


@pytest.mark.parametrize("a,c", [(9.9, 100), (40, 9.9)])
def test_sparse_flag_keeps_estimate(a, c):
    r = estimate_ve(a, c, 1000, 1000, 1000, 1000)
    assert r["status"] == "sparse" and not math.isnan(r["ve_risk_pct"])
```

- [ ] **Step 2: Run, expect failure** — `uv run pytest tests/test_estimators.py -q`
- [ ] **Step 3: Implement `estimators.py`**

`window_counts`: with `d0 = entry_day`, `F = followup`; require `len >= d0 + F + 1`; infections `x[d0:d0+F].sum() + 0.5*x[d0+F]`; person-time `0.5*s[d0] + s[d0+1:d0+F].sum() + 0.5*s[d0+F]`. Formulas for `estimate_ve` are spec section 7; `status` precedence: `no_placebo_cases`, `no_vaccine_cases`, `sparse`, `ok`.

- [ ] **Step 4: Run, expect pass** — `uv run pytest tests/test_estimators.py -q`
- [ ] **Step 5: Commit** — `git commit -m "feat: add follow-up windows and VE estimators"`

---

### Task 3: Epidemic and cohort simulation

**Files:**
- Create: `src/csci5897_finalproject/simulate.py`, `tests/test_simulate.py`

**Interfaces:**
- Consumes: Task 1 (`Config`, `VACCINES`, `ARMS`, `build_model`, `add_cohort`), Task 2 (`window_counts`, `estimate_ve`).
- Produces:
  - `run_model(model, config, days: int, seed) -> tuple[dict, dict]` → `(compartments, flows)`, name → daily array of length `days + 1`, `_total` suffix removed, divided by `config.scale`
  - `base_epidemic(config) -> np.ndarray` — daily new infections (`S_to_E`), days 0..`config.base_days`
  - `peak_day(incidence) -> int`
  - `trial_start_day(peak: int, offset_pct: int) -> int` = `round(peak * (1 + offset_pct / 100))`
  - `ArmSeries(NamedTuple)`: `entered: float`, `infections: np.ndarray`, `uninfected: np.ndarray`
  - `run_cohort(vaccine: str, waning: float, entry_day: int, config) -> dict[str, ArmSeries]` keys `"placebo"`, `"vaccine"`

- [ ] **Step 1: Write the failing tests**

```python
from dataclasses import replace

import numpy as np
import pytest

from csci5897_finalproject.config import Config, VACCINES
from csci5897_finalproject.estimators import estimate_ve, window_counts
from csci5897_finalproject.models import ARMS, add_cohort, build_model
from csci5897_finalproject.simulate import (base_epidemic, peak_day, run_cohort, run_model,
                                            trial_start_day)

FAST = Config(dt=0.1)
ARMS_ = ("placebo", "vaccine")


def pooled(vaccine, config, start, followup, waning=0.0):
    """VE estimates for one full 28-cohort scenario."""
    tot = {a: np.zeros(3) for a in ARMS_}  # entered, cases, person-time
    for k in range(config.recruitment_days):
        d0 = start + k + config.immunity_delay_days
        arms = run_cohort(vaccine, waning, d0, config)
        for a in ARMS_:
            x, pt = window_counts(arms[a].infections, arms[a].uninfected, d0, followup)
            tot[a] += (arms[a].entered, 0.5 * x, pt)
    p, v = tot["placebo"], tot["vaccine"]
    return estimate_ve(v[1], p[1], v[0], p[0], v[2], p[2]), p, v


def test_base_peak_day():
    assert 75 <= peak_day(base_epidemic(Config())) <= 77


def test_start_days():
    assert [trial_start_day(76, o) for o in Config().start_offsets_pct] == [53, 61, 68, 76, 84, 91, 99]


@pytest.mark.parametrize("vaccine", VACCINES)
def test_arms_conserve_participants_and_stay_nonnegative(vaccine):
    c = FAST
    m = build_model(vaccine, c, waning=0.0056)
    days, d0 = 150, 60
    from epydemix.utils import compute_simulation_dates
    end = str(np.datetime64(c.start_date) + np.timedelta64(days, "D"))
    dates = compute_simulation_dates(c.start_date, end, dt=c.dt)
    day = ((dates - dates[0]) // np.timedelta64(1, "D")).astype(int)
    add_cohort(m, vaccine, np.where(day == d0, 1000.0 * c.scale, 0.0))
    comps, flows = run_model(m, c, days, seed=1)
    assert min(v.min() for v in comps.values()) >= 0
    for arm in ARMS[vaccine].values():
        inside = sum(comps[k] for k in arm.compartments)
        entered = np.cumsum(sum(flows[k] for k in arm.entry))
        np.testing.assert_allclose(inside, entered, atol=1e-6)
        assert 450 < entered[-1] < 505


def test_cohort_enters_only_on_entry_day_and_cases_accumulate():
    arms = run_cohort("leaky", 0.0, 80, FAST)
    for a in arms.values():
        assert a.entered == pytest.approx(4000 / 28 / 2, rel=0.01)
        assert a.infections[:80].sum() == 0 and a.uninfected[:80].sum() == 0
        counts = [window_counts(a.infections, a.uninfected, 80, f)[0] for f in FAST.followups]
        assert counts == sorted(counts) and counts[0] > 0


def test_same_seed_same_result():
    a, b = (run_cohort("aon", 0.0, 80, FAST) for _ in range(2))
    np.testing.assert_array_equal(a["vaccine"].infections, b["vaccine"].infections)


def test_no_transmission_gives_no_cases_and_blank_ve():
    result, placebo, vaccine = pooled("aon", replace(FAST, r0=0.0), start=20, followup=14)
    assert placebo[1] == 0 and vaccine[1] == 0
    assert result["status"] == "no_placebo_cases"


@pytest.mark.parametrize("vaccine", VACCINES)
def test_zero_efficacy_vaccine_matches_placebo(vaccine):
    result, *_ = pooled(vaccine, replace(FAST, nominal_ve=0.0), start=76, followup=28)
    assert abs(result["ve_risk_pct"]) < 2 and abs(result["ve_rate_pct"]) < 2


def test_aon_without_waning_is_nominal():
    result, *_ = pooled("aon", FAST, start=76, followup=28)
    assert result["ve_risk_pct"] == pytest.approx(60, abs=1)
```

- [ ] **Step 2: Run, expect failure** — `uv run pytest tests/test_simulate.py -q`
- [ ] **Step 3: Implement `simulate.py`**

- `run_model`: initial conditions `S = (population - initial_infectious) * scale`, `I = initial_infectious * scale`; `end_date = str(np.datetime64(start_date) + np.timedelta64(days, "D"))`; `model.run_simulations(..., Nsim=1, dt=config.dt, rng=np.random.default_rng(seed))`; use `get_stacked_compartments()` and `get_stacked_transitions()`, row 0. Keys come suffixed `_total`; keep only those. epydemix sums flows and keeps the last compartment value of each day.
- `base_epidemic` uses seed `[config.seed]`. It runs `config.base_days + 1` days and drops the last bin: the final output day holds only one time step.
- `run_cohort`: build model with waning; per-step day index as in the conservation test; dose = `config.n_total / config.recruitment_days * config.scale` on `entry_day`, else 0; run `entry_day + max(followups) + 1` days; seed `[config.seed, VACCINES.index(vaccine), round(waning * 1_000_000), entry_day]`. `entered` = sum of the arm's entry flows; `infections` = summed infection flows; `uninfected` = summed uninfected compartments. A flow name absent from the results is an error, not zero.

- [ ] **Step 4: Run, expect pass** — `uv run pytest tests/test_simulate.py -q` (under 2 minutes)
- [ ] **Step 5: Commit** — `git commit -m "feat: simulate base epidemic and enrollment cohorts"`

---

### Task 4: Independent check

**Files:**
- Create: `src/csci5897_finalproject/check.py`, `tests/test_check.py`

**Interfaces:**
- Consumes: `Config` only. Must not import epydemix, `models` or `simulate`.
- Produces:
  - `Curve(NamedTuple)`: `t: np.ndarray`, `cumulative_hazard: np.ndarray`
  - `solve_epidemic(config, days: float) -> Curve`
  - `expected(curve, vaccine, waning, start_day, followup, config) -> dict` with `risk_placebo, risk_vaccine, persontime_placebo, persontime_vaccine, ve_risk_pct, ve_rate_pct` (risks are symptomatic, per participant)
  - `validate(results: pd.DataFrame, config, curve: Curve | None = None) -> pd.DataFrame` with columns `vaccine_model, waning_rate, start_offset_pct, followup_days, ve_risk_main, ve_risk_check, ve_risk_diff, ve_rate_main, ve_rate_check, ve_rate_diff, risk_placebo_main, risk_placebo_check, risk_diff_pct, ve_tolerance, risk_tolerance_pct, passed`. Reads from `results`: `vaccine_model, waning_rate, start_offset_pct, trial_start_day, followup_days, ve_risk_pct, ve_rate_pct, risk_placebo`.

- [ ] **Step 1: Write the failing tests**

```python
import numpy as np
import pandas as pd
import pytest

from csci5897_finalproject import check
from csci5897_finalproject.config import Config

C = Config()
T = np.arange(0, 300.0001, 0.05)
FLAT = check.Curve(T, 0.005 * T)  # constant daily hazard


@pytest.mark.parametrize("vaccine,risk_ve,rate_ve", [("aon", 60.00, 64.75), ("leaky", 54.91, 60.00)])
def test_constant_hazard_matches_hand_formulas(vaccine, risk_ve, rate_ve):
    r = check.expected(FLAT, vaccine, 0.0, 30, 84, C)
    assert r["ve_risk_pct"] == pytest.approx(risk_ve, abs=0.02)
    assert r["ve_rate_pct"] == pytest.approx(rate_ve, abs=0.02)
    assert r["risk_placebo"] == pytest.approx(0.5 * (1 - np.exp(-0.42)), rel=1e-4)


@pytest.mark.parametrize("vaccine", ["aon", "leaky"])
def test_waning_lowers_ve(vaccine):
    a, b = (check.expected(FLAT, vaccine, w, 30, 84, C)["ve_risk_pct"] for w in (0.0, 0.0056))
    assert b < a


@pytest.mark.parametrize("start,followup,waning,risk,persontime,ve", [
    (76, 28, 0.0, 0.04860, 26.19, {"aon": (60.00, 61.60), "leaky": (58.38, 60.01)}),
    (53, 84, 0.0056, 0.16685, 61.16, {"aon": (54.15, 61.98), "leaky": (49.41, 57.50)}),
])
def test_solved_epidemic_matches_reference_values(start, followup, waning, risk, persontime, ve):
    curve = check.solve_epidemic(C, 250)
    for vaccine, (risk_ve, rate_ve) in ve.items():
        r = check.expected(curve, vaccine, waning, start, followup, C)
        assert r["risk_placebo"] == pytest.approx(risk, rel=0.003)
        assert r["persontime_placebo"] == pytest.approx(persontime, rel=0.003)
        assert r["ve_risk_pct"] == pytest.approx(risk_ve, abs=0.05)
        assert r["ve_rate_pct"] == pytest.approx(rate_ve, abs=0.05)


def rows(offset, ve_shift=0.0, risk_factor=1.0):
    r = check.expected(FLAT, "aon", 0.0, 30, 84, C)
    return pd.DataFrame([dict(vaccine_model="aon", waning_rate=0.0, start_offset_pct=offset,
                              trial_start_day=30, followup_days=84,
                              ve_risk_pct=r["ve_risk_pct"] + ve_shift, ve_rate_pct=r["ve_rate_pct"],
                              risk_placebo=r["risk_placebo"] * risk_factor)])


@pytest.mark.parametrize("offset,ve_shift,risk_factor,passed", [
    (0, 0.0, 1.0, True), (0, 0.9, 1.0, True), (0, 1.5, 1.0, False), (20, 1.5, 1.0, True),
    (20, 2.5, 1.0, False), (10, 0.0, 1.04, False), (20, 0.0, 1.05, True), (30, 0.0, 0.93, False),
    (0, np.nan, 1.0, False),
])
def test_thresholds(offset, ve_shift, risk_factor, passed):
    assert bool(check.validate(rows(offset, ve_shift, risk_factor), C, FLAT)["passed"].iloc[0]) is passed
```

- [ ] **Step 2: Run, expect failure** — `uv run pytest tests/test_check.py -q`
- [ ] **Step 3: Implement `check.py`**

Spec section 8. `solve_epidemic`: `solve_ivp` of S, E, I, A and the hazard integral, `rtol=atol=1e-8`, output every 0.05 day. `expected`: entry times `start_day + immunity_delay_days + (np.arange(280) + 0.5) * recruitment_days / 280`; for each, a grid of step 0.05 over `[u, u+followup]`; `(f, m)` = placebo `(0, 1)`, aon `(nominal_ve, 0)`, leaky `(1, 1 - nominal_ve)`; `P` and `Q` as in the spec (`Q` by cumulative trapezoid); risk `(1 - asymptomatic_share) * (1 - P - Q)` at the end; person-time trapezoid of `P + Q`; average with equal weights; `ValueError` if the curve ends before the last window. Thresholds: `start_offset_pct <= 10` → VE 1.0 point, risk 3%; else VE 2.0, risk 6%. `risk_diff_pct = 100 * (main / check - 1)`. A row passes only if all three differences are finite and within tolerance. When `curve` is None, solve far enough for the latest window.

The reference values come from a separate throwaway calculation. If a correct implementation of the spec disagrees with them, report both sets of numbers; do not change formulas or tolerances to fit.

- [ ] **Step 4: Run, expect pass** — `uv run pytest tests/test_check.py -q`
- [ ] **Step 5: Commit** — `git commit -m "feat: add independent check calculation"`

---

### Task 5: Sweep command

**Files:**
- Create: `src/csci5897_finalproject/sweep.py`, `tests/test_sweep.py`

**Interfaces:**
- Consumes: Tasks 1-4 interfaces.
- Produces:
  - `COLUMNS: list[str]` — spec section 9 order
  - `run_sweep(config, workers: int | None = None) -> tuple[pd.DataFrame, pd.DataFrame]` → results and curve (`day, new_infections_per_100k`); `workers=1` runs in-process
  - `main(argv: list[str] | None = None, config: Config = Config()) -> int`; options `--out` (default `results`), `--workers`
  - Files `fixed_n_results.csv`, `epidemic_curve.csv`, `validation.csv`

- [ ] **Step 1: Write the failing tests**

```python
from dataclasses import replace

import pandas as pd

from csci5897_finalproject import check, sweep
from csci5897_finalproject.config import Config

SMALL = Config(dt=0.1, start_offsets_pct=(0,), waning_rates=(0.0,), followups=(14, 28))


def test_results_table():
    results, curve = sweep.run_sweep(SMALL, workers=1)
    assert list(results.columns) == sweep.COLUMNS
    assert len(results) == 4  # 2 vaccines x 2 follow-ups
    assert (results.status == "ok").all()
    for col in ("n_eligible_placebo", "n_eligible_vaccine"):
        assert results[col].between(1980, 2010).all()
    peak = results.peak_day.iloc[0]
    assert (results.trial_start_day == peak).all()
    assert list(curve.columns) == ["day", "new_infections_per_100k"]
    at_start = curve.new_infections_per_100k[peak]
    assert (results.incidence_at_start_per_100k == at_start).all()
    for _, g in results.groupby("vaccine_model"):
        assert g.sort_values("followup_days").cases_placebo.is_monotonic_increasing


def test_parallel_matches_serial():
    one = sweep.run_sweep(replace(SMALL, followups=(14,)), workers=1)[0]
    two = sweep.run_sweep(replace(SMALL, followups=(14,)), workers=2)[0]
    pd.testing.assert_frame_equal(one, two)


def test_main_writes_files_into_new_folder(tmp_path, monkeypatch):
    monkeypatch.setattr(check, "validate", lambda r, c: pd.DataFrame({"passed": [True]}))
    out = tmp_path / "new" / "results"
    assert sweep.main(["--out", str(out), "--workers", "1"], SMALL) == 0
    for name in ("fixed_n_results.csv", "epidemic_curve.csv", "validation.csv"):
        assert (out / name).stat().st_size > 0


def test_main_fails_loudly_and_still_writes_validation(tmp_path, monkeypatch, capsys):
    bad = pd.DataFrame([dict(vaccine_model="aon", waning_rate=0.0, start_offset_pct=0,
                             followup_days=14, passed=False)])
    monkeypatch.setattr(check, "validate", lambda r, c: bad)
    assert sweep.main(["--out", str(tmp_path), "--workers", "1"], SMALL) == 1
    assert (tmp_path / "validation.csv").exists()
    assert "aon" in capsys.readouterr().err
```

- [ ] **Step 2: Run, expect failure** — `uv run pytest tests/test_sweep.py -q`
- [ ] **Step 3: Implement `sweep.py`**

- Compute the peak from `base_epidemic`, then the start days. Cohorts are identified by `(vaccine, waning, entry_day)`; starts share entry days, so run each unique one once (`concurrent.futures.ProcessPoolExecutor`, top-level picklable worker, `if __name__ == "__main__": sys.exit(main())`).
- One row per vaccine, waning, offset, follow-up: sum `entered`, cases `(1 - asymptomatic_share) * infections`, and person-time over the scenario's 28 cohorts, then `estimate_ve`. `endpoint` is `"symptomatic"`; `incidence_at_start_per_100k = incidence[start] * 1e5 / population`.
- `main`: create the folder, run, write the two CSVs, call `check.validate(results, config)` as a module attribute, write `validation.csv`, print counts; on any failed row print those rows to stderr and return 1.

- [ ] **Step 4: Run, expect pass** — `uv run pytest tests/test_sweep.py -q`
- [ ] **Step 5: Commit** — `git commit -m "feat: add scenario sweep command"`

---

### Task 6: Figures

**Files:**
- Create: `src/csci5897_finalproject/plots.py`, `tests/test_plots.py`

**Interfaces:**
- Consumes: only the CSV files (`fixed_n_results.csv` with `sweep.COLUMNS`, `epidemic_curve.csv`). Must not import `simulate`, `models` or epydemix.
- Produces: `make_figures(results_dir: Path, figures_dir: Path) -> list[Path]`; `main(argv=None) -> int` with `--results` (default `results`) and `--figures` (default `figures`).

- [ ] **Step 1: Write the failing tests**

```python
import numpy as np
import pandas as pd

from csci5897_finalproject import plots

NAMES = {"epidemic.png"} | {f"ve_grid_{e}_{w}.png" for e in ("risk", "rate") for w in ("nowaning", "waning")} \
    | {f"ve_by_{x}_{w}.png" for x in ("start", "followup") for w in ("nowaning", "waning")}


def fake_results(folder):
    rows = []
    for vaccine in ("aon", "leaky"):
        for waning in (0.0, 0.0056):
            for off in (-30, -20, -10, 0, 10, 20, 30):
                for f in (14, 28, 56, 84):
                    status = "sparse" if off >= 20 else "ok"
                    ve, lo, hi = (55.0, -40.0, 85.0) if off >= 20 else (58.0, 45.0, 68.0)
                    if off == 30 and f == 14:
                        status, ve, lo, hi = "no_placebo_cases", np.nan, np.nan, np.nan
                    rows.append(dict(vaccine_model=vaccine, waning_rate=waning, nominal_ve=0.6,
                                     start_offset_pct=off, peak_day=76, trial_start_day=76 + off // 2,
                                     recruitment_days=28, immunity_delay_days=14, followup_days=f,
                                     cases_placebo=50.0, ve_risk_pct=ve, ve_risk_lo=lo, ve_risk_hi=hi,
                                     ve_rate_pct=ve, ve_rate_lo=lo, ve_rate_hi=hi, status=status))
    folder.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(folder / "fixed_n_results.csv", index=False)
    pd.DataFrame({"day": range(250), "new_infections_per_100k": np.exp(-((np.arange(250) - 76) / 25) ** 2)}
                 ).to_csv(folder / "epidemic_curve.csv", index=False)


def test_all_figures_from_csv(tmp_path):
    fake_results(tmp_path / "r")
    made = plots.make_figures(tmp_path / "r", tmp_path / "deep" / "figs")
    assert {p.name for p in made} == NAMES
    assert all(p.stat().st_size > 10_000 for p in made)


def test_missing_results_message(tmp_path, capsys):
    assert plots.main(["--results", str(tmp_path), "--figures", str(tmp_path / "f")]) == 1
    err = capsys.readouterr().err
    assert "fixed_n_results.csv" in err and "csci5897_finalproject.sweep" in err
```

- [ ] **Step 2: Run, expect failure** — `uv run pytest tests/test_plots.py -q`
- [ ] **Step 3: Implement `plots.py`**

`matplotlib.use("Agg")`; PNG at 300 dpi; close each figure.

- Colors: AoN `#2a78d6`, leaky `#eb6834` (fixed, validated pair); background `#fcfcfb`; text `#0b0b0b` / `#52514e`; axis labels `#898781`; hairline y grid `#e1e0d9`; no top or right spines.
- VE figures: grouped bars (AoN left, leaky right, small gap), range whiskers in secondary ink, dashed line at `100 * nominal_ve` labelled "nominal 60%", y-axis fixed at -20 to 100, legend always shown. `sparse` bars: hatched with reduced opacity and a footnote "hatched: fewer than 10 expected cases in an arm". A range beyond the axis gets a small downward (or upward) triangle at the edge. Blank VE: text "n/a" at the bar position.
- Grid files: 7 panels (2 rows x 4, last cell holds legend and notes), titles like "Start -30% of peak (day 53)", x ticks "2 wk\n227 cases" (weeks, rounded expected placebo cases), shared y.
- `ve_by_start_*`: follow-up 28; x = start offset and day. `ve_by_followup_*`: offset 0; x = follow-up weeks with case counts. Risk estimator only.
- Every title states the estimator ("cumulative risk" or "incidence rate"), waning setting, and N = 4,000 eligible. Footnote: "Whiskers: approximate 95% range for a single trial; overlap is not a test of difference."
- `epidemic.png`: daily new infections per 100,000, dashed vertical line at the peak, and seven recruitment windows `[start, start + recruitment_days)` as separate labelled horizontal bars below the curve (a second small panel sharing x), not overlapping shading.

- [ ] **Step 4: Run, expect pass** — `uv run pytest tests/test_plots.py -q`
- [ ] **Step 5: Look at the images.** Generate from the fake data into a temp folder, open each PNG with the Read tool, and fix overlapping or clipped text.
- [ ] **Step 6: Commit** — `git commit -m "feat: add figures from saved results"`

---

### Task 7: Full run, outputs and documentation

**Files:**
- Modify: `README.md`
- Create: `results/*.csv`, `figures/*.png` (committed, so teammates can use them without running)

- [ ] **Step 1: All tests** — `uv run pytest -q` → all pass.
- [ ] **Step 2: Full sweep** — `uv run python -m csci5897_finalproject.sweep` → exit 0, 112 result rows, 112 validation rows passed. If any fail, stop and report the failing rows and differences; do not edit thresholds.
- [ ] **Step 3: Figures** — `uv run python -m csci5897_finalproject.plots` → 9 PNGs. Open each with the Read tool; fix layout problems in `plots.py`.
- [ ] **Step 4: Compare with spec section 12.** Report: AoN no-waning risk VE min and max; leaky min and max; highest AoN rate VE; list of sparse scenarios; largest validation differences for starts <= +10% and later. Flag anything that disagrees.
- [ ] **Step 5: Write `README.md`**: project title and team; the three commands; what each output file holds; definitions (cohorts, immunity delay, follow-up window, endpoint, both estimators, ranges, statuses); how the independent check works; the table of original-script problems (spec section 5) with a note that originals are unchanged; limitations (spec section 13). Every number in it must come from the spec or from this run.
- [ ] **Step 6: Reproducibility** — run the sweep again into a temp folder with `--out` and confirm `fixed_n_results.csv` is identical (`cmp`).
- [ ] **Step 7: Confirm originals untouched** — `git diff 3ffac49 -- AoNinfluenzaModel.py LeakyInfluenzaModel.py BaseInfluenzaModel.py` prints nothing.
- [ ] **Step 8: Commit** — `git add README.md results figures src && git commit -m "docs: add results, figures and usage notes"`
