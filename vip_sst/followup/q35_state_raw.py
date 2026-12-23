#!/usr/bin/env python
"""Does the state before detected changes (results 24 and 26) hold on raw fluorescence with a fixed divisor?

The dataset's dF/F divides by a moving baseline that follows Sst's task-driven fluorescence (result 12), and hits
come earlier in the session than misses. q29 adjusts for time in session; here the problem is removed instead:
neuropil-corrected raw fluorescence C = F - r N divided by one number per cell, its median over the whole
recording (raw_all) or over the gray before the task (raw_pre), as in q30_familiarity_components.py. Population mean
per type over the window before each change, regressed per session on the outcome, running and its square and
time in session, exactly as q29_state_running.py. Windows: [-0.5, 0) s (q29) and [-3, 0) s (the last four image
cycles, q33). Trials as q29 (any lick latency); sessions with raw files and at least MIN_EACH hits and misses.
Unlike q33, the 3 s window does not require the slots before slot -1 to be ordinary repeats (no trial has a lick or
reward inside it, per the third review).

Outputs: vip_sst/followup/output/q35_state_raw.csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q35_state_raw.py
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
from common import DERIVED, FLASHES, REPO, Binner, across_mice  # noqa: E402
import q1_gratings as q1  # noqa: E402
from q24_latency import FAMILIAR, TYPES  # noqa: E402
from q28_hit_miss_timing import change_sets  # noqa: E402
from q29_state_running import MIN_EACH, zscore  # noqa: E402

OUT = HERE / "output"
WINDOWS = {"0.5 s": (-0.5, 0.0), "3 s": (-3.0, 0.0)}
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
warnings.filterwarnings("ignore", "invalid value encountered", RuntimeWarning)


def raw_planes(sid: str, g: pd.DataFrame, first: float) -> dict:
    """Per signal: list of (t, f frames x cells, subclass per cell) for the typed cells of each plane."""
    sub_of = dict(zip(g["roi_uid"], g["hcr_subclass"]))
    z = np.load(REPO / "allen_visual_learning_data" / "raw_neuropil" / f"{sid}.npz")
    out = {"raw_all": [], "raw_pre": []}
    for p in sorted({key.split("__")[0] for key in z.files}):
        subs = np.array([sub_of.get(f"{sid}_{p}_{int(c):04d}") for c in z[f"{p}__cols"]], dtype=object)
        typed = np.isin(subs, TYPES)
        if not typed.any():
            continue
        t = z[f"{p}__t"]
        C = (z[f"{p}__F"].astype(float) - z[f"{p}__r"].astype(float)[None, :] * z[f"{p}__N"].astype(float))[:, typed]
        pre = t < first - 1.0
        for name, med in (("raw_all", np.nanmedian(C, axis=0)),
                          ("raw_pre", np.nanmedian(C[pre], axis=0) if pre.sum() > 100 else np.full(C.shape[1], np.nan))):
            ok = med > 0
            if ok.any():
                out[name].append((t, C[:, ok] / med[ok] - 1, subs[typed][ok]))
    return out


def main() -> None:
    lab = q1.labels().set_index("session_id")["label"]
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
    rows = []
    for path in sorted((REPO / "allen_visual_learning_data" / "raw_neuropil").glob("*.npz")):
        sid = path.stem
        label = lab.get(sid)
        if label is None or label.startswith("G"):
            continue
        s = fl[fl["session_id"] == sid].sort_values("slot").reset_index(drop=True)
        if not len(s):
            continue
        ev = pd.read_csv(DERIVED / "condensed" / sid / "behavior_events.csv")
        licks = np.sort(ev.loc[ev["event_type"] == "lick", "timestamp"].to_numpy(float))
        hit, miss, _ = change_sets(s, licks, lick_min=0.0)
        if hit.sum() < MIN_EACH or miss.sum() < MIN_EACH:
            continue
        k = np.flatnonzero(hit | miss)
        on = s["start_time"].to_numpy(float)[k]
        y = hit[k].astype(float)
        minutes = s["time_in_session"].to_numpy(float)[k] / 60
        tr = np.load(DERIVED / "condensed" / sid / "traces.npz")
        planes = raw_planes(sid, neurons[neurons["session_id"] == sid], s["start_time"].min())
        for wname, win in WINDOWS.items():
            run = Binner(tr["running__t"], tr["running__speed"].astype(np.float64)[:, None])(on, *win)[:, 0]
            X = np.column_stack([np.ones(len(k)), y, zscore(run), zscore(run) ** 2, zscore(minutes)])
            for sig, pl in planes.items():
                acc = {ty: [] for ty in TYPES}
                for t, f, subs in pl:
                    v = Binner(t, f)(on, *win)
                    for ty in TYPES:
                        if (subs == ty).any():
                            acc[ty].append(v[:, subs == ty])
                pop = {ty: np.nanmean(np.hstack(a), axis=1) for ty, a in acc.items() if a}
                if "Vip" in pop and "Sst" in pop:
                    pop["Vip-Sst"] = pop["Vip"] - pop["Sst"]
                for meas, v in pop.items():
                    ok = np.isfinite(v) & np.isfinite(run)
                    if ok.sum() < 2 * MIN_EACH or y[ok].min() == y[ok].max():
                        continue
                    coef = np.linalg.lstsq(X[ok], v[ok], rcond=None)[0]
                    rows.append({"session_id": sid, "mouse": str(s["subject_id"].iloc[0]), "label": label, "window": wname,
                                 "signal": sig, "measure": meas, "raw": v[ok & (y == 1)].mean() - v[ok & (y == 0)].mean(),
                                 "adjusted": coef[1]})
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "q35_state_raw.csv", index=False)
    print(f"sessions {d.session_id.nunique()}, mice {d.mouse.nunique()}")
    out = []
    for group, sel in (("all", d.label.notna()), ("familiar", d.label.isin(FAMILIAR))):
        for (w, sig, meas), g in d[sel].groupby(["window", "signal", "measure"], sort=False):
            for kind in ("raw", "adjusted"):
                a = across_mice(g.groupby("mouse")[kind].mean())
                out.append({"group": group, "window": w, "signal": sig, "measure": meas, "kind": kind,
                            "mean_pct": a["mean"] * 100, "n_pos": a["n_pos"], "n_mice": a["n_mice"], "p": a["p"]})
    o = pd.DataFrame(out)
    o.to_csv(OUT / "q35_state_raw_tests.csv", index=False)
    pd.set_option("display.width", 250)
    print("values in % of the cell's median fluorescence")
    print(o[o.kind == "adjusted"].round({"mean_pct": 3, "p": 4}).to_string(index=False))


if __name__ == "__main__":
    main()
