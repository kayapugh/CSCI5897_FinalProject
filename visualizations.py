"""Bar charts of the sweep results: AoN and leaky side by side, one panel per trial start.

    uv run python visualizations.py      # reads results/sweep.csv, writes figures/
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).parent
MODELS = {"aon": ("All-or-nothing (AoN)", "#2a78d6"), "leaky": ("Leaky", "#eb6834")}
NOMINAL_VE = 60  # percent, VE in the model scripts
SURFACE, INK, INK_2, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9"
STYLE = {
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "font.size": 8, "axes.titlesize": 8, "figure.titlesize": 10,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "figure.labelsize": 8,
    "text.color": INK, "axes.titlecolor": INK, "axes.labelcolor": MUTED,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.major.size": 0, "ytick.major.size": 0,
    "axes.edgecolor": GRID, "axes.spines.top": False, "axes.spines.right": False,
    "axes.axisbelow": True, "grid.color": GRID, "grid.linewidth": 0.5, "legend.frameon": False,
}
# file prefix: (column, multiplier, y label, title, reference line, y-axis top or None to fit the data)
CHARTS = {
    "ve": ("ve_est", 100, "Estimated vaccine efficacy (%)", "Vaccine efficacy estimate", NOMINAL_VE, 100),
    "n_required": ("n_req_total", 1, "Required total sample size", "Sample size for 90% power", None, None),
}


def bar_chart(rows: pd.DataFrame, column: str, scale: float, ylabel: str, title: str,
              reference: float | None, ylim: tuple[float, float], rec_days: int, path: Path) -> None:
    fig, axes = plt.subplots(2, 4, figsize=(6.5, 4.6), sharey=True, layout="constrained")
    *panels, key = axes.flat
    for ax, (offset, panel) in zip(panels, rows.groupby("start_offset_pct"), strict=True):
        days = []
        for (model, (label, color)), shift in zip(MODELS.items(), (-0.21, 0.21)):
            arm = panel[panel["model"] == model].sort_values("followup_weeks")
            ax.bar(np.arange(len(arm)) + shift, scale * arm[column], 0.38, color=color,
                   linewidth=0, label=label)
            days.append(str(arm["trial_start_day"].iloc[0]))
        if reference is not None:
            ax.axhline(reference, color=INK, linestyle="--", linewidth=0.8,
                       label=f"nominal {reference}%")
        ax.set_title(f"Start {offset:+d}% of peak\n(day {' / '.join(days)})")
        weeks = sorted(panel["followup_weeks"].unique())
        ax.set_xticks(range(len(weeks)), weeks)
        ax.set_ylim(ylim)
        ax.grid(axis="y")
    key.axis("off")
    key.legend(*panels[0].get_legend_handles_labels(), loc="upper left", borderaxespad=0)
    key.text(0, 0.55, f"Start days:\nAoN / leaky\n\nRecruitment:\n{rec_days} days\n\n"
             "No error bars:\nthe model scripts\ngive none.",
             transform=key.transAxes, va="top", fontsize=7, color=INK_2)
    fig.suptitle(title)
    fig.supylabel(ylabel, color=MUTED)
    fig.supxlabel("Follow-up (weeks)", color=MUTED)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main() -> None:
    results = pd.read_csv(ROOT / "results" / "sweep.csv")
    # an infinite or missing value would draw as a silently empty bar
    bad = ~np.isfinite(results[[chart[0] for chart in CHARTS.values()]]).all(axis=1)
    if bad.any():
        raise SystemExit(f"Cannot plot non-finite results:\n{results[bad].to_string(index=False)}")
    rec_days, = results["rec_period"].unique()  # fails if the CSV mixes recruitment lengths
    figures = ROOT / "figures"
    figures.mkdir(exist_ok=True)
    with plt.rc_context(STYLE):
        for waning, rows in results.groupby("waning_rate"):
            setting = f"waning {waning:g} per day" if waning else "no waning"
            for prefix, (column, scale, ylabel, title, reference, top) in CHARTS.items():
                # limits come from all results, so the waning and no-waning charts share a scale
                values = scale * results[column]
                ylim = (min(0, values.min()), top or 1.05 * values.max())
                path = figures / f"{prefix}_{'waning' if waning else 'nowaning'}.png"
                bar_chart(rows, column, scale, ylabel, f"{title}, {setting}", reference, ylim, rec_days, path)
                print(path)


if __name__ == "__main__":
    main()
