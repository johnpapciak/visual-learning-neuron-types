#!/usr/bin/env python
"""Does Vip's suppression after an image start before or after Sst's excitation?

If Sst inhibition causes Vip's suppression by familiar images, the suppression should start after Sst's rise.
Imaging is at 9.5 Hz per plane, but image onsets are not locked to the frames (0.75 s cycle, 0.1055 s frame), so
across thousands of onsets each frame samples a different latency: pooling them gives the population time course
at a resolution set by the number of onsets, not by the frame rate (equivalent-time sampling). Four plane pairs
are additionally staggered by 26 ms.

Activity: causal estimate from the dataset's dF/F, a_t = F_t - exp(-dt / TAU) F_(t-1) (causal.py), per typed
cell, averaged per type within each plane. Familiar sessions (late training, familiar A, later B), clean shown
slots (common.event_masks). For every frame within [-0.3, +0.45) s of an onset: latency = frame time - onset time,
value = the plane's type mean, weight = the plane's number of cells of that type. Binned at BIN s, per session,
then averaged over sessions within mouse.
Per mouse and type, with the level just before onset (mean over [-0.06, 0) s) as reference and the extreme within
[0, 0.35) s (Sst, Pvalb: maximum; Vip: minimum) as the full change:
  t25, t50   first latency at which a smoothed curve (3-bin running mean) has covered 25% / 50% of that change
Vip's pre-image rise means its curve turns at onset; t50 measures how fast it falls from that turning level.
Frame timestamps refer to the frame and not to each cell's scan line, and any display delay is shared by all
types, so only differences between types are interpreted. TAU changes shapes; run at 0.15, 0.3 and 0.6.

Second argument: "familiar" (default) or "novel" (the first session with image set B, first half of its clean shown
slots, where new images still excite Vip). For novel images Vip's extreme is taken as its maximum.

Outputs: vip_sst/followup/output/q24_curves_tau<TAU>[_novel].csv, q24_latency_tau<TAU>[_novel].csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q24_latency.py [TAU] [familiar|novel]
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
from common import DERIVED, FLASHES, across_mice, event_masks  # noqa: E402
import causal  # noqa: E402
import q1_gratings as q1  # noqa: E402

OUT = HERE / "output"
BIN = 0.01
LO, HI = -0.3, 0.45
EDGES = np.arange(LO, HI + 1e-9, BIN)
TYPES = ("Vip", "Sst", "Pvalb", "Lamp5")
FAMILIAR = {"late", "famA", "Bn"}
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)


def session_curves(sid: str, onsets: np.ndarray, neurons: pd.DataFrame, tau: float) -> dict:
    tr = np.load(DERIVED / "condensed" / sid / "traces.npz")
    g = neurons[neurons["session_id"] == sid]
    plane = g["roi_uid"].str[len(sid) + 1:].str.rsplit("_", n=1).str[0].to_numpy()
    col = g["roi_uid"].str.rsplit("_", n=1).str[1].astype(int).to_numpy()
    sub = g["hcr_subclass"].to_numpy()
    sums = {t: np.zeros(len(EDGES) - 1) for t in TYPES}
    wts = {t: np.zeros(len(EDGES) - 1) for t in TYPES}
    for p in np.unique(plane):
        t = tr[f"{p}__t"]
        sel = plane == p
        a = causal.causal_trace(t, tr[f"{p}__dff"][:, col[sel]].astype(np.float64), tau)
        i0 = np.searchsorted(t, onsets + LO)
        span = int(np.ceil((HI - LO) / np.median(np.diff(t)))) + 2
        idx = i0[:, None] + np.arange(span)[None, :]
        idx = np.clip(idx, 0, len(t) - 1)
        lat = t[idx] - onsets[:, None]
        ok = (lat >= LO) & (lat < HI)
        b = np.floor((lat[ok] - LO) / BIN).astype(int)
        for ty in TYPES:
            m = sub[sel] == ty
            if not m.any():
                continue
            v = np.nanmean(a[:, m], axis=1)[idx][ok]
            fin = np.isfinite(v)
            sums[ty] += np.bincount(b[fin], weights=v[fin] * m.sum(), minlength=len(EDGES) - 1)[: len(EDGES) - 1]
            wts[ty] += np.bincount(b[fin], weights=np.full(fin.sum(), float(m.sum())), minlength=len(EDGES) - 1)[: len(EDGES) - 1]
    return {ty: np.where(wts[ty] > 0, sums[ty] / np.maximum(wts[ty], 1e-12), np.nan) for ty in TYPES}


def latency(curve: np.ndarray, kind: str) -> dict:
    c = pd.Series(curve).rolling(3, center=True, min_periods=1).mean().to_numpy()
    centers = EDGES[:-1] + BIN / 2
    ref = np.nanmean(c[(centers >= -0.06) & (centers < 0)])
    win = (centers >= 0) & (centers < 0.35)
    ext_i = np.nanargmax(c[win]) if kind == "max" else np.nanargmin(c[win])
    ext = c[win][ext_i]
    full = ext - ref
    out = {"ref": ref, "extreme": ext, "t_extreme": centers[win][ext_i]}
    for q in (0.25, 0.5):
        thr = ref + q * full
        after = np.flatnonzero(win & ((c >= thr) if kind == "max" else (c <= thr)))
        out[f"t{int(q * 100)}"] = centers[after[0]] if len(after) else np.nan
    return out


def main() -> None:
    tau = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3
    group = sys.argv[2] if len(sys.argv) > 2 else "familiar"
    labels = FAMILIAR if group == "familiar" else {"B1"}
    suffix = "" if group == "familiar" else "_novel"
    lab = q1.labels().set_index("session_id")["label"]
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
    rows = []
    for sid, s in fl.groupby("session_id", sort=False):
        if lab.get(sid) not in labels:
            continue
        s = s.sort_values("slot").reset_index(drop=True)
        k = np.flatnonzero(event_masks(s)["shown"])
        if group == "novel":
            k = k[: len(k) // 2]
        onsets = s["start_time"].to_numpy(float)[k]
        cur = session_curves(sid, onsets, neurons, tau)
        for ty, c in cur.items():
            rows.append({"session_id": sid, "mouse": str(s["subject_id"].iloc[0]), "subclass": ty, **{f"{e:.3f}": v for e, v in zip(EDGES[:-1] + BIN / 2, c)}})
    d = pd.DataFrame(rows)
    d.to_csv(OUT / f"q24_curves_tau{tau:g}{suffix}.csv", index=False)
    cols = [c for c in d.columns if c[0] in "-0123456789"]
    m = d.groupby(["subclass", "mouse"])[cols].mean()
    lat = []
    for (ty, mouse), c in m.iterrows():
        lat.append({"subclass": ty, "mouse": mouse, **latency(c.to_numpy(float), "min" if (ty == "Vip" and group == "familiar") else "max")})
    L = pd.DataFrame(lat)
    L.to_csv(OUT / f"q24_latency_tau{tau:g}{suffix}.csv", index=False)
    pd.set_option("display.width", 250)
    print(f"tau {tau}; {group}; sessions {d.session_id.nunique()}")
    print((L.groupby("subclass")[["t25", "t50", "t_extreme"]].mean() * 1000).round(1).to_string())
    w = L.pivot(index="mouse", columns="subclass", values=["t25", "t50"])
    for q in ("t25", "t50"):
        for other in ("Sst", "Pvalb"):
            a = across_mice((w[(q, "Vip")] - w[(q, other)]).dropna())
            print(f"{q}: Vip fall minus {other} rise = {a['mean'] * 1000:+.1f} ms ({a['n_pos']}/{a['n_mice']} mice later, p = {a['p']:.3f})"
                  f" | per mouse: {' '.join(f'{v * 1000:+.0f}' for v in (w[(q, 'Vip')] - w[(q, other)]).dropna())}")
    mm = m.groupby(level="subclass").mean()
    show = [c for c in cols if -0.1 <= float(c) <= 0.3][::2]
    print("mean curves (x1e3), every 20 ms:")
    print((mm[show] * 1e3).round(2).to_string())


if __name__ == "__main__":
    main()
