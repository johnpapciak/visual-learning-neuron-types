#!/usr/bin/env python
"""Causal activity estimate, to check results that the deconvolved events could bias.

The dataset's deconvolved events are not causal: the response to an upcoming stimulus leaks back about two
0.125 s bins (verification, 2026-12-10). A causal estimate from dF/F uses only the present and the previous frame:
    a_t = F_t - exp(-dt / TAU) * F_(t-1)        (dt = one imaging frame, about 0.105 s)
which is proportional to the activity in frame t if a transient decays exponentially with time constant TAU. It
is noisier than the events and its scale depends on TAU, so it is used for signs and shapes, at several TAU.

build(tau) writes population slot tables (same columns as derived/flashes/population_events.csv) for the 65
image sessions and the flashed-grating sessions to output/causal/tau<tau>.csv; load(tau) returns the merged slot
table in the format of q1_gratings.load.
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/causal.py [tau ...]
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "vip_sst" / "code"))
sys.path.insert(0, str(HERE))
from common import DERIVED, FLASHES, NBINS, STEP, SUBCLASSES, Binner  # noqa: E402
import build_data as bd  # noqa: E402
import q1_gratings as q1  # noqa: E402

OUT = HERE / "output" / "causal"
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)


def causal_trace(t: np.ndarray, f: np.ndarray, tau: float) -> np.ndarray:
    dt = np.median(np.diff(t))
    a = np.full_like(f, np.nan, dtype=np.float64)
    a[1:] = f[1:] - np.exp(-dt / tau) * f[:-1]
    return a


def session_population(sid: str, g: pd.DataFrame, onsets: np.ndarray, gap: np.ndarray, tau: float) -> pd.DataFrame:
    tr = np.load(DERIVED / "condensed" / sid / "traces.npz")
    plane = g["roi_uid"].str[len(sid) + 1:].str.rsplit("_", n=1).str[0].to_numpy()
    col = g["roi_uid"].str.rsplit("_", n=1).str[1].astype(int).to_numpy()
    arr = np.full((len(onsets), len(g), NBINS), np.nan, np.float32)
    for p in np.unique(plane):
        sel = plane == p
        t = tr[f"{p}__t"]
        b = Binner(t, causal_trace(t, tr[f"{p}__dff"][:, col[sel]].astype(np.float64), tau))
        for i in range(NBINS):
            arr[:, sel, i] = b(onsets, i * STEP, (i + 1) * STEP)
    return pd.DataFrame(bd.population(arr, g["hcr_subclass"].to_numpy(), gap))


def build(tau: float) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"tau{tau:g}.csv"
    if path.exists():
        return path
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", usecols=["session_id", "slot", "start_time", "gap_before"], low_memory=False)
    parts = []
    for sid, s in fl.groupby("session_id", sort=False):
        g = neurons[neurons["session_id"] == sid].sort_values("neuron").reset_index(drop=True)
        s = s.sort_values("slot")
        parts.append(session_population(sid, g, s["start_time"].to_numpy(float), s["gap_before"].to_numpy(float), tau)
                     .assign(session_id=sid, slot=s["slot"].to_numpy()))
    typed = pd.read_csv(DERIVED / "typed_cells.csv", dtype={"cell_uid": str})
    cs = pd.read_csv(DERIVED / "cell_sessions.csv", low_memory=False, usecols=["session_id", "roi_uid", "cell_uid", "stage"], dtype={"cell_uid": str})
    cs = cs[cs["cell_uid"].isin(typed["cell_uid"]) & (cs["stage"] == "TRAINING_2")].merge(typed[["cell_uid", "hcr_subclass"]], on="cell_uid")
    for sid, g in cs.groupby("session_id"):
        g = g.sort_values("roi_uid").reset_index(drop=True)
        s = pd.read_csv(q1.SLOTS / f"{sid}__events.csv", usecols=["slot", "start_time", "gap_before"]).sort_values("slot")
        parts.append(session_population(sid, g, s["start_time"].to_numpy(float), s["gap_before"].to_numpy(float), tau)
                     .assign(session_id=sid, slot=s["slot"].to_numpy()))
    pd.concat(parts, ignore_index=True).to_csv(path, index=False)
    return path


def load(tau: float = 0.3) -> pd.DataFrame:
    """Slot table like q1_gratings.load, with the causal estimate in the population columns."""
    ev = q1.load("events")
    keep = [c for c in ev.columns if not any(c.startswith(f"{s}_b") for s in SUBCLASSES)]
    c = pd.read_csv(build(tau), usecols=lambda x: x in {"session_id", "slot"} or any(x.startswith(f"{s}_b") for s in SUBCLASSES))
    return ev[keep].merge(c, on=["session_id", "slot"], how="inner", validate="one_to_one").sort_values(["session_id", "slot"])


if __name__ == "__main__":
    for tau in [float(x) for x in sys.argv[1:]] or [0.15, 0.3, 0.6]:
        print("built", build(tau), flush=True)
