#!/usr/bin/env python
"""When does each type's response to an image change part from its response to a repeat?

A changed image excites Vip more than a repeat does. The timing separates two accounts:
- release from adaptation of the feedforward input predicts a difference from the first visual responses on,
  at the latency at which Pvalb and Lamp5 start (about 20-30 ms after onset, q24_latency.py), in all types;
- a signal comparing the image with the expected one, computed elsewhere and fed back, predicts a difference that
  starts after the first visual responses.
Same method as q24/q26 (causal estimate from dF/F, equivalent-time sampling, 10 ms bins from -0.3 to +0.45 s) on
clean missed changes (common.event_masks "change": no lick in or around the slot, so no lick or reward response)
and clean repeats ("shown") of the same sessions, aligned to image onset. Difference = change minus repeat, per
session, averaged within mouse; sessions need at least MIN_CHANGES clean changes. Divergence onset as in q26
(sensitive to each type's noise, so not used to rank types). Ranking: per mouse and type, the first time the
difference covers 25% / 50% of its rise from the level before onset to its maximum within [0, 0.3) s
(diff_latency), compared between types within mouse.
Groups: familiar (late training, familiar A, later B; default) or novel (first B session, whole session).

Outputs: vip_sst/followup/output/q27_change_timing_tau<TAU>_<group>.csv, q27_latency_tau<TAU>_<group>.csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q27_change_timing.py [TAU] [familiar|novel] [reuse]
("reuse" reads the curves saved by an earlier run instead of recomputing them)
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
from common import FLASHES, across_mice, event_masks  # noqa: E402
import q1_gratings as q1  # noqa: E402
import q24_latency as q24  # noqa: E402
from q26_skip_timing import CENTERS, divergence_onset  # noqa: E402

OUT = HERE / "output"
MIN_CHANGES = 15
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)


def diff_latency(diff: np.ndarray) -> dict:
    """First time the 3-bin running mean of a difference curve covers 25% / 50% of its rise from the level before
    onset (mean over [-0.1, 0) s) to its maximum within [0, 0.3) s; also the size and time of that maximum."""
    c = pd.Series(diff).rolling(3, center=True, min_periods=1).mean().to_numpy()
    ref = np.nanmean(c[(CENTERS >= -0.1) & (CENTERS < 0)])
    win = (CENTERS >= 0) & (CENTERS < 0.3)
    i_peak = np.nanargmax(c[win])
    out = {"rise": c[win][i_peak] - ref, "t_peak": CENTERS[win][i_peak]}
    for q in (0.25, 0.5):
        i = np.flatnonzero(win & (c >= ref + q * out["rise"]))
        out[f"t{int(q * 100)}"] = CENTERS[i[0]] if len(i) and out["rise"] > 0 else np.nan
    return out


def main() -> None:
    tau = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3
    group = sys.argv[2] if len(sys.argv) > 2 else "familiar"
    labels = q24.FAMILIAR if group == "familiar" else {"B1"}
    path = OUT / f"q27_change_timing_tau{tau:g}_{group}.csv"
    if "reuse" in sys.argv[3:] and path.exists():
        d = pd.read_csv(path, dtype={"mouse": str})
        d.columns = [float(c) if c[0] in "-0123456789" else c for c in d.columns]
    else:
        lab = q1.labels().set_index("session_id")["label"]
        neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
        fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
        rows = []
        for sid, s in fl.groupby("session_id", sort=False):
            if lab.get(sid) not in labels:
                continue
            s = s.sort_values("slot").reset_index(drop=True)
            m = event_masks(s)
            if m["change"].sum() < MIN_CHANGES:
                continue
            on = s["start_time"].to_numpy(float)
            cur = {k: q24.session_curves(sid, on[m[k]], neurons, tau) for k in ("shown", "change")}
            for ty in q24.TYPES:
                for k in ("shown", "change"):
                    rows.append({"session_id": sid, "mouse": str(s["subject_id"].iloc[0]), "subclass": ty, "kind": k,
                                 "n": int(m[k].sum()), **dict(zip(CENTERS.round(3), cur[k][ty]))})
        d = pd.DataFrame(rows)
        d.to_csv(path, index=False)
    cols = [c for c in d.columns if isinstance(c, float)]
    w = d.groupby(["subclass", "kind", "mouse"])[cols].mean()
    nm = w.loc[("Vip", "change")].shape[0]
    pd.set_option("display.width", 250)
    print(f"tau {tau}; {group}; sessions {d.session_id.nunique()}; mice {nm}; "
          f"clean missed changes {d[(d.kind == 'change') & (d.subclass == 'Vip')].n.sum()}")
    show = [c for c in cols if -0.1 <= c <= 0.4][::2]
    sel = [cols.index(c) for c in show]
    for ty in q24.TYPES:
        diff = w.loc[(ty, "change")] - w.loc[(ty, "shown")]
        mean, se = diff.mean().to_numpy(), (diff.std(ddof=1) / np.sqrt(len(diff))).to_numpy()
        up, down = divergence_onset(mean, se, +1), divergence_onset(mean, se, -1)
        print(f"\n{ty}: change minus repeat (x1e3), every 20 ms; first sustained rise above zero at "
              f"{up * 1000:.0f} ms, fall below zero at {down * 1000:.0f} ms")
        print(pd.DataFrame([mean[sel] * 1e3, (diff > 0).sum().to_numpy()[sel]], index=["diff", "n_pos"],
                           columns=[f"{c * 1000:.0f}" for c in show]).round(1).to_string())
    for ty in ("Vip", "Sst"):
        print(f"\n{ty} repeat and change curves (x1e3):")
        print((w.loc[ty].groupby(level="kind").mean()[show] * 1e3).round(1).rename(columns=lambda c: f"{c * 1000:.0f}").to_string())
    lat = []
    for ty in q24.TYPES:
        diff = w.loc[(ty, "change")] - w.loc[(ty, "shown")]
        for mouse, row in diff.iterrows():
            lat.append({"subclass": ty, "mouse": mouse, **diff_latency(row.to_numpy(float))})
    L = pd.DataFrame(lat)
    L.to_csv(OUT / f"q27_latency_tau{tau:g}_{group}.csv", index=False)
    print("\nper-mouse latency of the change-minus-repeat difference (ms), mean over mice:")
    print((L.groupby("subclass")[["t25", "t50", "t_peak"]].mean() * 1000).round(1).to_string())
    p = L.pivot(index="mouse", columns="subclass", values=["t25", "t50"])
    for q in ("t25", "t50"):
        for a, b in (("Vip", "Pvalb"), ("Vip", "Lamp5"), ("Vip", "Sst"), ("Sst", "Pvalb")):
            r = across_mice((p[(q, a)] - p[(q, b)]).dropna())
            print(f"{q}: {a} minus {b} = {r['mean'] * 1000:+.1f} ms ({r['n_pos']}/{r['n_mice']} later, p = {r['p']:.3f})")


if __name__ == "__main__":
    main()
