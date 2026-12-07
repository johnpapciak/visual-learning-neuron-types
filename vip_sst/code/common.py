"""Shared paths, constants, slot selection and the across-mouse test used by every analysis script.

Data layout. `build_data.py` writes the derived tables to allen_visual_learning_data/derived/ (set the
environment variable VL_DERIVED to read them from somewhere else). The analyses read the slot tables in
derived/flashes/: one row per 0.75 s image slot, with each cell type's population mean in six 0.125 s bins.

Stages (from the session's training stage and how often the mouse has seen the image set):
  imagesA_early   first sessions with image set A (TRAINING_3)
  imagesA_late    later training on A, after the learning criterion (TRAINING_4-5)
  familiar_A      imaging session with the familiar set A (OPHYS_1)
  novel_B_first   first session with the new image set B (OPHYS_4, first exposure)
  novel_B_repeat  later B sessions (the second OPHYS_4 and the OPHYS_6 sessions)

Statistics. The mouse is the unit: values are averaged within a mouse, then tested across mice with a
one-sample t-test against zero (uncorrected). n_pos counts the mice above zero.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PACKAGE = Path(__file__).resolve().parents[1]                      # vip_sst/
REPO = PACKAGE.parent
DERIVED = Path(os.environ.get("VL_DERIVED", REPO / "allen_visual_learning_data" / "derived"))
FLASHES = DERIVED / "flashes"
RESULTS = PACKAGE / "results"
FIGURES = PACKAGE / "figures"
N_MICE = 6                                  # the six HCR-typed mice of the Visual Learning dataset

if (FLASHES / "neurons.csv").exists():      # catch an older build silently being analyzed
    _mice = pd.read_csv(FLASHES / "neurons.csv", usecols=["session_id"])["session_id"].str.split("_").str[1].nunique()
    if _mice < N_MICE:
        print(f"WARNING: {FLASHES} holds {_mice} mice, not {N_MICE}; set VL_DERIVED to the six-mouse build.",
              file=sys.stderr)

SUBCLASSES = ["Vip", "Sst", "Pvalb", "Lamp5"]
STAGES = ["imagesA_early", "imagesA_late", "familiar_A", "novel_B_first", "novel_B_repeat"]

STEP, NBINS = 0.125, 6                      # six 0.125 s bins per slot
CYCLE = STEP * NBINS                        # 0.75 s: 0.25 s image + 0.5 s gray
BEFORE, AFTER = 2, 2                        # slots kept before / after the slot of interest
T = np.arange(-BEFORE * NBINS, (AFTER + 1) * NBINS) * STEP   # bin starts around an onset, -1.5 .. +2.125 s
MIN_EVENTS = 10                             # fewest slots of a kind for a session to count


def as_bool(s: pd.Series) -> np.ndarray:
    return s.astype("boolean").fillna(False).to_numpy(bool)


class Binner:
    """Mean of x (frames x cells) over [onset + a, onset + b) for many onsets, via cumulative sums."""

    def __init__(self, t: np.ndarray, x: np.ndarray):
        self.t = t
        ok = np.isfinite(x)
        self.csum = np.vstack([np.zeros((1, x.shape[1])), np.cumsum(np.where(ok, x, 0.0), axis=0)])
        self.cnt = np.vstack([np.zeros((1, x.shape[1])), np.cumsum(ok, axis=0)])

    def __call__(self, onsets: np.ndarray, a: float, b: float) -> np.ndarray:
        i0 = np.searchsorted(self.t, onsets + a)
        i1 = np.searchsorted(self.t, onsets + b)
        n = self.cnt[i1] - self.cnt[i0]
        with np.errstate(invalid="ignore", divide="ignore"):
            out = (self.csum[i1] - self.csum[i0]) / n
        out[n == 0] = np.nan
        out[(onsets + a < self.t[0]) | (onsets + b > self.t[-1])] = np.nan
        return out


def window(a: float, b: float) -> np.ndarray:
    """Mask over T selecting the bins inside [a, b) seconds from onset."""
    return (T >= a - 1e-9) & (T + STEP <= b + 1e-9)


def event_masks(s: pd.DataFrame) -> dict[str, np.ndarray]:
    """Slots of one session (in slot order) that count as a clean shown, skipped or changed image.

    shown:   an ordinary repeat; skipped: an omitted image; change: a missed image change (no lick, so no
    lick or reward response). Each needs ordinary repeats two slots either side, no licks or rewards in the
    slot and its neighbours, and contiguous 0.75 s slots over the whole window around it.
    """
    def shift(x: np.ndarray, k: int, fill) -> np.ndarray:        # value at slot i + k
        out = np.full(len(x), fill, dtype=x.dtype)
        if k > 0:
            out[:-k] = x[k:]
        elif k < 0:
            out[-k:] = x[:k]
        else:
            out[:] = x
        return out
    om, ch = s["omitted"].to_numpy(bool), s["is_change"].to_numpy(bool)
    quiet = ~om & ~ch
    nolick = ((s["n_licks"] == 0) & ~s["reward"].astype(bool)).to_numpy()
    contiguous = (np.abs(s["gap_before"].to_numpy(float) - NBINS * STEP) < 0.05)
    cont = np.all([shift(contiguous, k, False) for k in range(-BEFORE + 1, AFTER + 1)], axis=0)
    nbr_quiet = np.all([shift(quiet, k, False) for k in (-2, -1, 1, 2)], axis=0)
    quiet_lick = np.all([shift(nolick, k, False) for k in (-1, 0, 1)], axis=0)
    miss = (s["trial_miss"] == True).to_numpy()  # noqa: E712 (nullable column)
    return {"shown": quiet & nbr_quiet & quiet_lick & cont,
            "skipped": om & nbr_quiet & quiet_lick & cont,
            "change": ch & miss & nbr_quiet & quiet_lick & shift(nolick, 2, False) & cont}


def across_mice(values) -> dict:
    """One-sample t-test of per-mouse values against zero, with the mean and how many mice are above zero."""
    v = pd.Series(values, dtype=float).dropna()
    p = stats.ttest_1samp(v, 0.0).pvalue if len(v) >= 3 else np.nan
    return {"n_mice": len(v), "mean": v.mean(), "n_pos": int((v > 0).sum()), "p": p}


def save(df: pd.DataFrame, name: str) -> Path:
    """Write a results table to vip_sst/results/<name>.csv."""
    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / f"{name}.csv"
    df.to_csv(path, index=False)
    return path
