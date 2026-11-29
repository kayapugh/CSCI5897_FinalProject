"""Report figures drawn only from the saved result CSVs (spec sections 7 and 9)."""

import argparse
import sys
import textwrap
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from csci5897_finalproject.config import VACCINES, Config

INPUTS = ("fixed_n_results.csv", "epidemic_curve.csv")
COLORS = {"aon": "#2a78d6", "leaky": "#eb6834"}
LABELS = {"aon": "All-or-nothing (AoN)", "leaky": "Leaky"}
SURFACE, INK, INK_2, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9"
ESTIMATORS = {"risk": "cumulative risk", "rate": "incidence rate"}
Y_MIN, Y_MAX = -20, 100
WIDTH = 6.5  # inches, the report column, so font sizes print as set
RANGE_NOTE = "Whiskers: approximate 95% range for a single trial; overlap is not a test of difference."
SPARSE_NOTE = "hatched: fewer than 10 expected cases in an arm"
EDGE_NOTE = "triangle: range extends past the axis"
STYLE = {
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "font.size": 8, "axes.titlesize": 8, "figure.titlesize": 10,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "figure.labelsize": 8,
    "text.color": INK, "axes.titlecolor": INK, "axes.labelcolor": MUTED,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.major.size": 0, "ytick.major.size": 0,
    "axes.edgecolor": GRID, "axes.spines.top": False, "axes.spines.right": False,
    "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": 0.5,
    "hatch.linewidth": 0.8, "legend.frameon": False,
}


def _signed(offset: int) -> str:
    return f"{offset:+d}%" if offset else "0%"


def _followup_ticks(rows: pd.DataFrame) -> list[str]:
    # the two vaccines' placebo arms differ by about a case, so the label shows their mean
    cases = rows.groupby("followup_days")["cases_placebo"].mean()
    return [f"{days / 7:g} wk\n{count:.0f} cases" for days, count in cases.items()]


def _draw_bars(ax, rows: pd.DataFrame, x_column: str, estimator: str) -> None:
    """Paired AoN and leaky VE bars with ranges, one pair per value of x_column."""
    for vaccine, shift in zip(VACCINES, (-0.21, 0.21)):
        arm = rows[rows["vaccine_model"] == vaccine].sort_values(x_column)
        x = np.arange(len(arm)) + shift
        ve, lo, hi = (arm[f"ve_{estimator}_{part}"].to_numpy() for part in ("pct", "lo", "hi"))
        color = COLORS[vaccine]
        weak = (arm["status"] != "ok").to_numpy()
        ax.bar(x, ve, 0.38, linewidth=0, zorder=2,
               color=[to_rgba(color, 0.3) if w else color for w in weak],
               edgecolor=[color if w else "none" for w in weak],
               hatch=["/////" if w else "" for w in weak])
        ax.errorbar(x, ve, yerr=[ve - lo, hi - ve], fmt="none", ecolor=INK_2,
                    elinewidth=0.9, capsize=2, capthick=0.9, zorder=4)
        for beyond, marker, edge in ((lo < Y_MIN, "v", Y_MIN + 2.5), (hi > Y_MAX, "^", Y_MAX - 2.5)):
            ax.plot(x[beyond], np.full(beyond.sum(), edge), marker, color=INK_2, markersize=4.5, zorder=5)
        for position in x[np.isnan(ve)]:
            ax.text(position, 2, "n/a", rotation=90, ha="center", va="bottom", fontsize=7, color=INK_2)
    ax.axhline(0, color=MUTED, linewidth=0.6, zorder=3)
    ax.axhline(100 * rows["nominal_ve"].iloc[0], color=INK, linestyle="--", linewidth=0.8, zorder=3)
    ax.set_ylim(Y_MIN, Y_MAX)
    ax.set_yticks(range(Y_MIN, Y_MAX + 1, 20))
    ax.set_xlim(-0.55, rows[x_column].nunique() - 0.45)
    ax.grid(axis="y")


def _legend_handles(rows: pd.DataFrame) -> list:
    nominal = rows["nominal_ve"].iloc[0]
    return [Patch(color=COLORS[v], label=LABELS[v]) for v in VACCINES] + [
        Line2D([], [], color=INK, linestyle="--", linewidth=0.8, label=f"nominal {nominal:.0%}")]


def _notes(rows: pd.DataFrame, estimator: str) -> list[str]:
    notes = [RANGE_NOTE]
    if (rows["status"] != "ok").any():
        notes.append(SPARSE_NOTE)
    if (rows[f"ve_{estimator}_lo"] < Y_MIN).any() or (rows[f"ve_{estimator}_hi"] > Y_MAX).any():
        notes.append(EDGE_NOTE)
    return notes


def _setting(estimator: str, waning: float) -> str:
    waning_text = f"waning {waning:g} per day" if waning else "no waning"
    return f"{ESTIMATORS[estimator]}, {waning_text}, N = {Config().n_total:,} eligible"


def _save(fig, path: Path) -> Path:
    fig.savefig(path, dpi=300)
    plt.close(fig)
    return path


def _grid(rows: pd.DataFrame, estimator: str, waning: float, path: Path) -> Path:
    fig, axes = plt.subplots(2, 4, figsize=(WIDTH, 6.2), sharey=True, layout="constrained")
    *panels, key = axes.flat
    for ax, (offset, panel) in zip(panels, rows.groupby("start_offset_pct"), strict=True):
        _draw_bars(ax, panel, "followup_days", estimator)
        ax.set_title(f"Start {_signed(offset)} of peak\n(day {panel['trial_start_day'].iloc[0]})")
        ax.set_xticks(range(panel["followup_days"].nunique()), _followup_ticks(panel), rotation=90)
    key.axis("off")
    key.legend(handles=_legend_handles(rows), loc="upper left", borderaxespad=0, handlelength=1.6)
    notes = ["Under each bar pair: follow-up and expected placebo cases.", *_notes(rows, estimator)]
    key.text(0, 0.68, "\n\n".join(textwrap.fill(note, 25) for note in notes),
             transform=key.transAxes, va="top", fontsize=7, color=INK_2)
    fig.suptitle(f"Vaccine efficacy by {_setting(estimator, waning)}")
    fig.supylabel("Vaccine efficacy (%)", color=MUTED)
    return _save(fig, path)


def _single(rows: pd.DataFrame, x_column: str, ticks: list[str], xlabel: str, title: str, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(WIDTH, 3.8), layout="constrained")
    _draw_bars(ax, rows, x_column, "risk")
    ax.set_xticks(range(len(ticks)), ticks)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Vaccine efficacy (%)")
    fig.suptitle(title)
    ax.legend(handles=_legend_handles(rows), loc="lower center", bbox_to_anchor=(0.5, 1), ncols=3)
    fig.supxlabel("\n".join(_notes(rows, "risk")), fontsize=7, color=INK_2)
    return _save(fig, path)


def _epidemic(results: pd.DataFrame, curve: pd.DataFrame, path: Path) -> Path:
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(WIDTH, 4.2), sharex=True, height_ratios=(3, 2), layout="constrained")
    top.plot(curve["day"], curve["new_infections_per_100k"], color=INK_2, linewidth=1.5)
    top.set_ylabel("New infections per day\nper 100,000")
    top.set_ylim(0, 1.18 * curve["new_infections_per_100k"].max())  # headroom for the peak label
    top.grid(axis="y")
    peak = results["peak_day"].iloc[0]
    for ax in (top, bottom):
        ax.axvline(peak, color=INK, linestyle="--", linewidth=0.8)
    top.annotate(f"peak (day {peak})", (peak, 0.98), xycoords=("data", "axes fraction"),
                 xytext=(4, 0), textcoords="offset points", va="top", fontsize=7)

    windows = results.drop_duplicates("start_offset_pct").sort_values("start_offset_pct")
    start, length = windows["trial_start_day"], windows["recruitment_days"]
    labels = [f"{_signed(o)}: days {s}–{s + n - 1}"
              for o, s, n in zip(windows["start_offset_pct"], start, length)]
    bottom.barh(range(len(windows)), length, left=start, height=0.6, color=MUTED, zorder=2)
    bottom.set_yticks(range(len(windows)), labels)
    bottom.invert_yaxis()
    delay = results["immunity_delay_days"].iloc[0]
    bottom.set_title(f"Recruitment windows, by trial start relative to peak\n"
                     f"(each participant enters an arm {delay} days after enrollment)")
    bottom.set_xlabel("Day of simulation")
    bottom.set_xlim(0, curve["day"].max())
    fig.suptitle("Base epidemic and trial recruitment windows")
    return _save(fig, path)


def make_figures(results_dir: Path, figures_dir: Path) -> list[Path]:
    """Draw every figure from the CSVs in results_dir; returns the PNG paths."""
    results, curve = (pd.read_csv(results_dir / name) for name in INPUTS)
    figures_dir.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(STYLE):
        made = [_epidemic(results, curve, figures_dir / "epidemic.png")]
        for waning, rows in results.groupby("waning_rate"):
            suffix = "waning" if waning else "nowaning"
            made += [_grid(rows, e, waning, figures_dir / f"ve_grid_{e}_{suffix}.png") for e in ESTIMATORS]

            by_start = rows[rows["followup_days"] == 28]
            starts = by_start.drop_duplicates("start_offset_pct").sort_values("start_offset_pct")
            ticks = [f"{_signed(o)}\nday {d}"
                     for o, d in zip(starts["start_offset_pct"], starts["trial_start_day"])]
            made.append(_single(
                by_start, "start_offset_pct", ticks, "Trial start relative to peak",
                f"Vaccine efficacy by trial start, 4 wk follow-up\n{_setting('risk', waning)}",
                figures_dir / f"ve_by_start_{suffix}.png"))

            at_peak = rows[rows["start_offset_pct"] == 0]
            made.append(_single(
                at_peak, "followup_days", _followup_ticks(at_peak), "Follow-up and expected placebo cases",
                f"Vaccine efficacy by follow-up, start at peak (day {at_peak['trial_start_day'].iloc[0]})\n"
                f"{_setting('risk', waning)}",
                figures_dir / f"ve_by_followup_{suffix}.png"))
    return made


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Draw the report figures from saved results.")
    parser.add_argument("--results", type=Path, default=Path("results"), help="folder with the CSVs")
    parser.add_argument("--figures", type=Path, default=Path("figures"), help="output folder")
    args = parser.parse_args(argv)

    missing = [name for name in INPUTS if not (args.results / name).is_file()]
    if missing:
        print(f"Missing {', '.join(missing)} in {args.results}. First run: "
              f"uv run python -m csci5897_finalproject.sweep --out {args.results}", file=sys.stderr)
        return 1
    made = make_figures(args.results, args.figures)
    print(f"{len(made)} figures written to {args.figures}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
