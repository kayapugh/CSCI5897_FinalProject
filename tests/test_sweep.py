from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from csci5897_finalproject import check, sweep
from csci5897_finalproject.config import Config
from csci5897_finalproject.simulate import ArmSeries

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


def test_each_row_sums_its_own_cohorts(monkeypatch):
    def code(vaccine, waning, day, arm):  # differs for every cohort and arm
        return (day + 1_000 * (vaccine == "leaky") + 10_000 * (waning == 0.0056)
                + 100_000 * (arm == "vaccine"))

    calls = []

    def fake_cohort(vaccine, waning, entry_day, config):
        calls.append((vaccine, waning, entry_day))
        return {
            arm: ArmSeries(
                entered=code(vaccine, waning, entry_day, arm),
                # /128 is exact in binary and keeps cases below the number entered
                infections=np.full(300, code(vaccine, waning, entry_day, arm) / 128),
                uninfected=np.ones(300),
            )
            for arm in ("placebo", "vaccine")
        }

    monkeypatch.setattr(sweep, "base_epidemic", lambda config: 300 - np.abs(np.arange(251) - 76.0))
    monkeypatch.setattr(sweep, "run_cohort", fake_cohort)
    results, _ = sweep.run_sweep(Config(), workers=1)

    assert len(results) == 112
    assert len(calls) == len(set(calls)) == 296
    starts = {-30: 53, -20: 61, -10: 68, 0: 76, 10: 84, 20: 91, 30: 99}
    for r in results.itertuples():
        assert r.trial_start_day == starts[r.start_offset_pct]
        for arm in ("placebo", "vaccine"):
            codes = [code(r.vaccine_model, r.waning_rate, r.trial_start_day + 14 + k, arm)
                     for k in range(28)]
            assert getattr(r, f"n_eligible_{arm}") == sum(codes)
            # constant daily infections c give c * (F + 0.5) per window; half are symptomatic
            assert getattr(r, f"cases_{arm}") == sum(0.5 * c / 128 * (r.followup_days + 0.5) for c in codes)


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


@pytest.mark.parametrize("argv, seed", [([], SMALL.seed), (["--seed", "0"], 0), (["--seed", "7"], 7)])
def test_seed_option(tmp_path, monkeypatch, argv, seed):
    seen = []

    def fake_sweep(config, workers):
        seen.append(config)
        return pd.DataFrame(), pd.DataFrame()

    monkeypatch.setattr(sweep, "run_sweep", fake_sweep)
    monkeypatch.setattr(check, "validate", lambda r, c: pd.DataFrame({"passed": [True]}))
    assert sweep.main(["--out", str(tmp_path), *argv], SMALL) == 0
    assert seen == [replace(SMALL, seed=seed)]


def test_crashed_check_leaves_no_old_validation(tmp_path, monkeypatch):
    def crash(results, config):
        raise RuntimeError("check crashed")

    monkeypatch.setattr(sweep, "run_sweep", lambda c, w: (pd.DataFrame(), pd.DataFrame()))
    monkeypatch.setattr(check, "validate", crash)
    (tmp_path / "validation.csv").write_text("old")
    with pytest.raises(RuntimeError):
        sweep.main(["--out", str(tmp_path)], SMALL)
    assert not (tmp_path / "validation.csv").exists()
