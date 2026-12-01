"""Run the team's model scripts over trial timings and save one row per run.

The model scripts are the only place the models live. They are not edited: a few
hard-coded lines are replaced in memory before each run.

    uv run python sweep.py [--out DIR] [--workers N] [--seed N]
"""

import argparse
import contextlib
import io
import re
import warnings
from concurrent.futures import ProcessPoolExecutor
from itertools import product, repeat
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).parent
MODELS = {"aon": "AoNinfluenzaModel.py", "leaky": "LeakyInfluenzaModel.py"}
OFFSETS = range(-30, 31, 10)  # trial start relative to the peak, percent
WEEKS = (2, 4, 8, 12)  # follow-up after recruitment ends
WANING = (0.0, 0.0056)  # per day
OUTPUTS = ("peak_day", "trial_start_day", "rec_period", "ve_est", "p0", "p1", "n0", "n1", "n_req_total")


def swap(source: str, pattern: str, new: str) -> str:
    """Replace the one match of pattern; fail if a script no longer has exactly one."""
    source, found = re.subn(pattern, new, source, flags=re.M)
    if found != 1:
        raise ValueError(f"expected exactly one match for {pattern!r} in the model script, found {found}")
    return source


def run_one(model: str, offset: int, weeks: int, waning: float, seed: int) -> dict:
    source = (ROOT / MODELS[model]).read_text()
    source = swap(source, r"^timing_shift = .*$", f"timing_shift = {offset / 100}")
    source = swap(source, r"^follow_up_weeks = .*$", f"follow_up_weeks = {weeks}")
    source = swap(source, r'"w":\s*[\d.]+', f'"w": {waning}')

    # epydemix asks numpy for an unseeded generator; hand it a seeded one instead.
    # The same seed on every call: library imports also call this, so a counter would drift.
    # Both models get it too, so their identical no-recruitment passes find the same peak.
    real_rng = np.random.default_rng
    np.random.default_rng = lambda s=None: real_rng(seed if s is None else s)
    script = {"__name__": "__main__"}
    try:
        with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=".*non-interactive")  # plt.show() under Agg
            exec(compile(source, MODELS[model], "exec"), script)
    finally:
        np.random.default_rng = real_rng
        plt.close("all")

    return {
        "model": model, "start_offset_pct": offset, "followup_weeks": weeks,
        "waning_rate": waning, "seed": seed,
        **{name: script[name] for name in OUTPUTS},
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Sweep the model scripts over trial timings.")
    parser.add_argument("--out", type=Path, default=ROOT / "results", help="output folder")
    parser.add_argument("--workers", type=int, default=4, help="parallel processes (default: 4)")
    parser.add_argument("--seed", type=int, default=20261129, help="random seed")
    args = parser.parse_args()

    runs = list(product(MODELS, OFFSETS, WEEKS, WANING))
    with ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(run_one, *zip(*runs), repeat(args.seed)))

    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out / "sweep.csv", index=False)
    print(f"{len(rows)} runs written to {args.out / 'sweep.csv'}")


if __name__ == "__main__":
    main()
