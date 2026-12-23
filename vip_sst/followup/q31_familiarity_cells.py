#!/usr/bin/env python
"""Result 25 cell by cell: do the fast types' image responses fall in most cells, and is Sst's spared in most cells?

Typed cells are tracked across sessions (cell_uid). For each cell seen both in the first session with an image set
and in later sessions with the same set (set A: A1 against late training and familiar A; set B: B1 against later B),
its image response is computed as in q30_familiarity_components.py: causal estimate of neuropil-corrected raw
fluorescence divided by the cell's median over the whole recording ("raw_all"; the dataset's dF/F as a second
signal), first half of each session's clean shown slots, mean over [0.02, 0.25) s minus mean over [-0.1, 0) s
after image onset. A cell's familiar response is its mean over its later sessions. Per mouse and type: the median
over cells of familiar minus new, and the fraction of cells whose response fell. Mice are the unit. To keep
regression to the mean out of the fraction, cells are also split by their response in the first session measured
on odd onsets, and the change is measured on even onsets.

Outputs: vip_sst/followup/output/q31_cells.csv, q31_tests.csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q31_familiarity_cells.py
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
from common import DERIVED, FLASHES, REPO, Binner, across_mice, event_masks  # noqa: E402
import causal  # noqa: E402
import q1_gratings as q1  # noqa: E402
from q30_familiarity_components import GROUPS, TAU, TYPES  # noqa: E402

OUT = HERE / "output"
PRE, RESP = (-0.1, 0.0), (0.02, 0.25)
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
warnings.filterwarnings("ignore", "invalid value encountered", RuntimeWarning)


def cell_responses(sid: str, s: pd.DataFrame, g: pd.DataFrame) -> pd.DataFrame:
    """Per typed cell: response on all, odd and even onsets of the first half of the clean shown slots."""
    k = np.flatnonzero(event_masks(s)["shown"])
    on = s["start_time"].to_numpy(float)[k[: len(k) // 2]]
    cell_of = dict(zip(g["roi_uid"], zip(g["cell_uid"], g["hcr_subclass"])))
    z = np.load(REPO / "allen_visual_learning_data" / "raw_neuropil" / f"{sid}.npz")
    tr = np.load(DERIVED / "condensed" / sid / "traces.npz")
    rows = []
    for p in sorted({key.split("__")[0] for key in z.files}):
        cols = np.array([int(c) for c in z[f"{p}__cols"]])
        info = [cell_of.get(f"{sid}_{p}_{c:04d}") for c in cols]
        typed = np.array([i is not None and i[1] in TYPES for i in info])
        if not typed.any():
            continue
        C = z[f"{p}__F"].astype(float) - z[f"{p}__r"].astype(float)[None, :] * z[f"{p}__N"].astype(float)
        C = C[:, typed]
        med = np.nanmedian(C, axis=0)
        t = z[f"{p}__t"]
        sigs = {"raw_all": (t, causal.causal_trace(t, np.where(med > 0, C / med - 1, np.nan), TAU)),
                "dff": (tr[f"{p}__t"], causal.causal_trace(tr[f"{p}__t"], tr[f"{p}__dff"][:, cols[typed]].astype(np.float64), TAU))}
        uids = [i for i, ok in zip(info, typed) if ok]
        for name, (tt, X) in sigs.items():
            b = Binner(tt, X)
            r = b(on, *RESP) - b(on, *PRE)                                  # onsets x cells
            # "odd" = 1st, 3rd, ... presentation (r[0::2]); "even" = 2nd, 4th, ...
            for j, (cell, sub) in enumerate(uids):
                rows.append({"session_id": sid, "signal": name, "cell_uid": cell, "subclass": sub,
                             "all": np.nanmean(r[:, j]), "odd": np.nanmean(r[0::2, j]), "even": np.nanmean(r[1::2, j])})
    return pd.DataFrame(rows)


def main() -> None:
    lab = q1.labels().set_index("session_id")["label"]
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
    parts = []
    for path in sorted((REPO / "allen_visual_learning_data" / "raw_neuropil").glob("*.npz")):
        sid = path.stem
        if lab.get(sid) not in GROUPS:
            continue
        s = fl[fl["session_id"] == sid].sort_values("slot").reset_index(drop=True)
        if not len(s):
            continue
        c = cell_responses(sid, s, neurons[neurons["session_id"] == sid])
        c["mouse"], c["set"], c["group"] = str(s["subject_id"].iloc[0]), GROUPS[lab[sid]][0], GROUPS[lab[sid]][1]
        parts.append(c)
    d = pd.concat(parts, ignore_index=True)
    d.to_csv(OUT / "q31_cells.csv", index=False)
    per = d.groupby(["signal", "set", "mouse", "subclass", "cell_uid", "group"])[["all", "odd", "even"]].mean().unstack("group")
    per.columns = [f"{a}_{b}" for a, b in per.columns]
    per = per.dropna(subset=["all_novel", "all_familiar"])
    per["change"] = per["all_familiar"] - per["all_novel"]
    per["fell"] = (per["change"] < 0).astype(float)
    per["change_even"] = per["even_familiar"] - per["even_novel"]
    per["responsive_odd"] = per["odd_novel"] > 0
    tests = []
    for (sig, st, ty), x in per.groupby(level=["signal", "set", "subclass"]):
        m = x.groupby(level="mouse")
        med = m["change"].median()
        frac = m["fell"].mean()
        resp = x[x["responsive_odd"]]
        frac_r = resp.groupby(level="mouse")["change_even"].apply(lambda v: (v < 0).mean())
        rel = m.apply(lambda v: v["change"].median() / v["all_novel"].mean() if v["all_novel"].mean() > 0 else np.nan)
        a, b, c = across_mice(med), across_mice(frac - 0.5), across_mice(frac_r - 0.5)
        tests.append({"signal": sig, "set": st, "subclass": ty, "cells": len(x), "median_change_x1e3": a["mean"] * 1e3,
                      "mice_up": a["n_pos"], "n_mice": a["n_mice"], "p_change": a["p"],
                      "frac_cells_fell": frac.mean(), "p_frac": b["p"],
                      "frac_fell_responsive_split": frac_r.mean(), "p_frac_split": c["p"],
                      "median_change_rel_to_new_mean": rel.mean()})
    T = pd.DataFrame(tests)
    T.to_csv(OUT / "q31_tests.csv", index=False)
    pd.set_option("display.width", 250)
    print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
