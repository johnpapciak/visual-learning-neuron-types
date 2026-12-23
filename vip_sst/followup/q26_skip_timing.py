#!/usr/bin/env python
"""When, to 10 ms, does Vip after a skipped image part from Vip after a shown image?

If a skip is just the image's effects going missing, the two traces should match until the image would have acted,
then part in the image's order of events: Vip first lower after a skip (the image's brief early excitation of Vip,
0-65 ms in q24_latency.py, is missing), then higher from the moment the image's suppression would have started
(Vip's turning point, about 65 ms, when Sst comes up). A signal that reports the missing image as a violated
expectation predicts no early dip and has no reason to start at exactly that time. Before the expected onset the
two traces must match, since nothing tells the mouse in advance that the image will be skipped: any earlier
difference means a selection bias.

Same method as q24 (causal estimate from dF/F, equivalent-time sampling, 10 ms bins from -0.3 to +0.45 s), on clean
shown and clean skipped slots (common.event_masks) of familiar sessions, aligned to the time the image appeared or
was due (the slot's start time). Difference = skipped minus shown, per session, averaged within mouse. Per bin:
mean over mice and the number of mice above zero. Onsets of divergence: first bin from which the 3-bin running
mean of the across-mouse difference stays beyond 2 standard errors (across mice) for at least 3 bins.

Outputs: vip_sst/followup/output/q26_skip_timing_tau<TAU>.csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q26_skip_timing.py [TAU]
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
from common import FLASHES, event_masks  # noqa: E402
import q1_gratings as q1  # noqa: E402
import q24_latency as q24  # noqa: E402

OUT = HERE / "output"
CENTERS = q24.EDGES[:-1] + q24.BIN / 2
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)


def divergence_onset(mean: np.ndarray, se: np.ndarray, sign: int) -> float:
    m = pd.Series(mean).rolling(3, center=True, min_periods=1).mean().to_numpy()
    beyond = (sign * m > 2 * se) & (CENTERS >= -0.1)
    for i in range(len(beyond) - 2):
        if beyond[i] and beyond[i + 1] and beyond[i + 2]:
            return CENTERS[i]
    return np.nan


def main() -> None:
    tau = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3
    lab = q1.labels().set_index("session_id")["label"]
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
    rows = []
    for sid, s in fl.groupby("session_id", sort=False):
        if lab.get(sid) not in q24.FAMILIAR:
            continue
        s = s.sort_values("slot").reset_index(drop=True)
        m = event_masks(s)
        on = s["start_time"].to_numpy(float)
        if m["skipped"].sum() < 20:
            continue
        shown = q24.session_curves(sid, on[m["shown"]], neurons, tau)
        skipped = q24.session_curves(sid, on[m["skipped"]], neurons, tau)
        for ty in q24.TYPES:
            for kind, c in (("shown", shown[ty]), ("skipped", skipped[ty])):
                rows.append({"session_id": sid, "mouse": str(s["subject_id"].iloc[0]), "subclass": ty, "kind": kind,
                             "n": int(m[kind].sum()), **dict(zip(CENTERS.round(3), c))})
    d = pd.DataFrame(rows)
    d.to_csv(OUT / f"q26_skip_timing_tau{tau:g}.csv", index=False)
    cols = [c for c in d.columns if isinstance(c, float)]
    w = d.groupby(["subclass", "kind", "mouse"])[cols].mean()
    pd.set_option("display.width", 250)
    print(f"tau {tau}; sessions {d.session_id.nunique()}; skipped slots {d[(d.kind == 'skipped') & (d.subclass == 'Vip')].n.sum()}")
    show = [c for c in cols if -0.1 <= c <= 0.4][::2]
    for ty in ("Vip", "Sst", "Pvalb", "Lamp5"):
        diff = w.loc[(ty, "skipped")] - w.loc[(ty, "shown")]
        mean, se = diff.mean().to_numpy(), (diff.std(ddof=1) / np.sqrt(len(diff))).to_numpy()
        npos = (diff > 0).sum().to_numpy()
        up, down = divergence_onset(mean, se, +1), divergence_onset(mean, se, -1)
        print(f"\n{ty}: skipped minus shown (x1e3), every 20 ms; mice above zero below. First sustained rise above zero at "
              f"{up * 1000 if np.isfinite(up) else float('nan'):.0f} ms, below zero at {down * 1000 if np.isfinite(down) else float('nan'):.0f} ms")
        sel = [cols.index(c) for c in show]
        print(pd.DataFrame([mean[sel] * 1e3, npos[sel]], index=["diff", "n_pos"], columns=[f"{c * 1000:.0f}" for c in show]).round(1).to_string())
    print("\nVip shown and skipped curves (x1e3):")
    print((w.loc["Vip"].groupby(level="kind").mean()[show] * 1e3).round(1).rename(columns=lambda c: f"{c * 1000:.0f}").to_string())


if __name__ == "__main__":
    main()
