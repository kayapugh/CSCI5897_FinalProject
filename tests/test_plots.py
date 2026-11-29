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
