#!/usr/bin/env python
"""Is the state before a detected change (slide 2) explained by running or by time in session?

Slide 2 (analysis/hit_miss.py) compares activity before detected (hit) and missed changes without adjusting for
running, which modulates all four types. The two outcomes are not matched in running before the change
(analysis/output/hit_miss.md: hits run more in some mice and stages, less in others) or in time in session (misses
come about 4 minutes later, result 10; Sst's dF/F scale drifts over the first 10-20 minutes, result 12).

Per session and type, the population activity over [-0.5, 0) s before the change (the slide's window) is regressed
on the outcome (hit = 1), running speed over the same window and its square, and time in session (each
standardized within session); the outcome coefficient is the hit-minus-miss difference adjusted for running and
time. The raw difference is reported alongside, and "Vip-Sst" (the Vip population minus the Sst population, the
slide's contrast) is treated as a fifth measure. Trials: q28_hit_miss_timing.change_sets (engaged, not
auto-rewarded, ordinary repeats two slots either side, contiguous slots, no lick or reward in the slot before;
hits whatever their lick latency, since the window ends at the change). Signals: dF/F (the slide's) and the causal
estimate (TAU). Sessions: every image session (labels other than the flashed gratings) with at least MIN_EACH hits
and misses; session values averaged within mouse; mice are the unit. "familiar" restricts to late training,
familiar A and later B.

Outputs: vip_sst/followup/output/q29_state_running.csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q29_state_running.py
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
from common import DERIVED, FLASHES, Binner, across_mice  # noqa: E402
import causal  # noqa: E402
import q1_gratings as q1  # noqa: E402
from q24_latency import FAMILIAR, TYPES  # noqa: E402
from q28_hit_miss_timing import change_sets  # noqa: E402

OUT = HERE / "output"
TAU, MIN_EACH, WIN = 0.3, 8, (-0.5, 0.0)
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)


def window_means(sid: str, g: pd.DataFrame, on: np.ndarray, win: tuple = WIN) -> dict:
    """Population mean per type over win (default WIN) around each onset, for dF/F and the causal estimate; and
    running."""
    tr = np.load(DERIVED / "condensed" / sid / "traces.npz")
    plane = g["roi_uid"].str[len(sid) + 1:].str.rsplit("_", n=1).str[0].to_numpy()
    col = g["roi_uid"].str.rsplit("_", n=1).str[1].astype(int).to_numpy()
    sub = g["hcr_subclass"].to_numpy()
    acc = {(sig, ty): [] for sig in ("dff", "causal") for ty in TYPES}
    for p in np.unique(plane):
        sel = plane == p
        t = tr[f"{p}__t"]
        f = tr[f"{p}__dff"][:, col[sel]].astype(np.float64)
        for sig, x in (("dff", f), ("causal", causal.causal_trace(t, f, TAU))):
            v = Binner(t, x)(on, *win)
            for ty in TYPES:
                if (sub[sel] == ty).any():
                    acc[(sig, ty)].append(v[:, sub[sel] == ty])
    out = {k: np.nanmean(np.hstack(v), axis=1) if v else np.full(len(on), np.nan) for k, v in acc.items()}
    out["run"] = Binner(tr["running__t"], tr["running__speed"].astype(np.float64)[:, None])(on, *win)[:, 0]
    return out


def zscore(x: np.ndarray) -> np.ndarray:
    sd = np.nanstd(x)
    return (x - np.nanmean(x)) / sd if sd > 0 else np.zeros_like(x)


def main() -> None:
    lab = q1.labels().set_index("session_id")["label"]
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
    rows = []
    for sid, s in fl.groupby("session_id", sort=False):
        label = lab.get(sid)
        if label is None or label.startswith("G"):
            continue
        s = s.sort_values("slot").reset_index(drop=True)
        ev = pd.read_csv(DERIVED / "condensed" / sid / "behavior_events.csv")
        licks = np.sort(ev.loc[ev["event_type"] == "lick", "timestamp"].to_numpy(float))
        hit, miss, _ = change_sets(s, licks, lick_min=0.0)
        if hit.sum() < MIN_EACH or miss.sum() < MIN_EACH:
            continue
        k = np.flatnonzero(hit | miss)
        on = s["start_time"].to_numpy(float)[k]
        y = hit[k].astype(float)
        wm = window_means(sid, neurons[neurons["session_id"] == sid], on)
        run, minutes = wm["run"], s["time_in_session"].to_numpy(float)[k] / 60
        X = np.column_stack([np.ones(len(k)), y, zscore(run), zscore(run) ** 2, zscore(minutes)])
        base = {"session_id": sid, "mouse": str(s["subject_id"].iloc[0]), "label": label,
                "n_hit": int(hit.sum()), "n_miss": int(miss.sum()),
                "run_diff": np.nanmean(run[y == 1]) - np.nanmean(run[y == 0]),
                "minutes_diff": minutes[y == 1].mean() - minutes[y == 0].mean()}
        for sig in ("dff", "causal"):
            measures = {ty: wm[(sig, ty)] for ty in TYPES}
            measures["Vip-Sst"] = wm[(sig, "Vip")] - wm[(sig, "Sst")]
            for name, v in measures.items():
                ok = np.isfinite(v) & np.isfinite(run)
                if ok.sum() < 2 * MIN_EACH or y[ok].min() == y[ok].max():
                    continue
                coef = np.linalg.lstsq(X[ok], v[ok], rcond=None)[0]
                rows.append({**base, "signal": sig, "measure": name,
                             "raw": v[ok & (y == 1)].mean() - v[ok & (y == 0)].mean(), "adjusted": coef[1]})
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "q29_state_running.csv", index=False)
    pd.set_option("display.width", 250)
    s1 = d.drop_duplicates("session_id")
    print(f"sessions {s1.session_id.nunique()}, mice {s1.mouse.nunique()}, hits {s1.n_hit.sum()}, misses {s1.n_miss.sum()}")
    for name, sub in (("all image sessions", s1), ("familiar", s1[s1.label.isin(FAMILIAR)])):
        for c, unit in (("run_diff", "cm/s"), ("minutes_diff", "min")):
            a = across_mice(sub.groupby("mouse")[c].mean())
            print(f"{name}: hit minus miss {c[:-5]} before the change {a['mean']:+.2f} {unit} ({a['n_pos']}/{a['n_mice']}, p = {a['p']:.3f})")
    out = []
    for group, sel in (("all", d.label.notna()), ("familiar", d.label.isin(FAMILIAR))):
        for (sig, meas), g in d[sel].groupby(["signal", "measure"], sort=False):
            for kind in ("raw", "adjusted"):
                a = across_mice(g.groupby("mouse")[kind].mean())
                out.append({"group": group, "signal": sig, "measure": meas, "kind": kind, "mean_x1e3": a["mean"] * 1e3,
                            "n_pos": a["n_pos"], "n_mice": a["n_mice"], "p": a["p"]})
    o = pd.DataFrame(out)
    o.to_csv(OUT / "q29_state_running_tests.csv", index=False)
    print(o.round({"mean_x1e3": 2, "p": 4}).to_string(index=False))


if __name__ == "__main__":
    main()
