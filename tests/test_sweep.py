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
