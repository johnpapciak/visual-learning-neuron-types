#!/usr/bin/env python
"""What does familiarity change: the fast excitation shared by Pvalb, Lamp5 and Vip, or Sst's response?

In q24_latency.py's curves new images (first B session) drove Pvalb and Lamp5 about twice as strongly as familiar
images, and Vip's early peak four times as strongly, while Sst's response looked the same size. If that holds,
familiar images suppress Vip because its excitation weakens while Sst's inhibition stays, not because Sst's grows.
Comparisons across days are exposed to differences in each session's fluorescence scale, and Sst's dF/F scale
drifts within a session (result 12), so this checks the pattern within each image set and on three signals:
  dff      the dataset's dF/F
  raw_pre  neuropil-corrected raw fluorescence C = F - r N, divided by each cell's median over the gray before the
           task (frames up to 1 s before the first image), minus 1
  raw_all  the same divided by the median over the whole recording (as in q22_buildup_raw.py)
each turned into the causal activity estimate (causal.causal_trace, TAU). Groups (first half of each session's clean
shown slots, so a within-session drift affects all groups alike): novel A = first image-A session, familiar A =
late training and familiar A, novel B = first B session, familiar B = later B sessions; sessions with raw files only.
Per onset, the population mean over the typed cells of each type, averaged over frames in each window (relative
to image onset; frames are not locked to onsets, so the windows are covered evenly across onsets):
  pre [-0.1, 0), early [0.02, 0.12), late [0.12, 0.3), resp [0.02, 0.25) s
Components: resp - pre for every type; for Vip also early - pre (its brief excitation) and late - pre (its
suppression). Session means averaged within mouse and group; mice are the unit. Per image set: familiar minus
novel per type and component; and the ratio familiar / novel of each type's response, compared between Sst and
the other types within mouse (log ratios, only where both responses are positive).

Outputs: vip_sst/followup/output/q30_sessions.csv, q30_tests.csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q30_familiarity_components.py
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

OUT = HERE / "output"
TAU = 0.3
TYPES = ("Vip", "Sst", "Pvalb", "Lamp5")
GROUPS = {"A1": ("A", "novel"), "late": ("A", "familiar"), "famA": ("A", "familiar"), "B1": ("B", "novel"), "Bn": ("B", "familiar")}
WINDOWS = {"pre": (-0.1, 0.0), "early": (0.02, 0.12), "late": (0.12, 0.3), "resp": (0.02, 0.25)}
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
warnings.filterwarnings("ignore", "invalid value encountered", RuntimeWarning)


def window_values(planes: list, on: np.ndarray) -> dict:
    """planes: (t, X frames x cells, subclass per cell). Mean over onsets of the per-onset population mean."""
    out = {}
    for w, (a, b) in WINDOWS.items():
        acc = {ty: [] for ty in TYPES}
        for t, X, subs in planes:
            v = Binner(t, X)(on, a, b)
            for ty in TYPES:
                if (subs == ty).any():
                    acc[ty].append(v[:, subs == ty])
        for ty in TYPES:
            if acc[ty]:
                out[(ty, w)] = np.nanmean(np.nanmean(np.hstack(acc[ty]), axis=1))
    return out


def main() -> None:
    lab = q1.labels().set_index("session_id")["label"]
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
    rows = []
    for path in sorted((REPO / "allen_visual_learning_data" / "raw_neuropil").glob("*.npz")):
        sid = path.stem
        label = lab.get(sid)
        if label not in GROUPS:
            continue
        s = fl[fl["session_id"] == sid].sort_values("slot").reset_index(drop=True)
        if not len(s):
            continue
        k = np.flatnonzero(event_masks(s)["shown"])
        k = k[: len(k) // 2]
        on = s["start_time"].to_numpy(float)[k]
        first = s["start_time"].min()
        g = neurons[neurons["session_id"] == sid]
        sub_of = dict(zip(g["roi_uid"], g["hcr_subclass"]))
        tr = np.load(DERIVED / "condensed" / sid / "traces.npz")
        z = np.load(path)
        sig = {"dff": [], "raw_pre": [], "raw_all": []}
        for p in sorted({key.split("__")[0] for key in z.files}):
            t = z[f"{p}__t"]
            subs = np.array([sub_of.get(f"{sid}_{p}_{c:04d}") for c in z[f"{p}__cols"]], dtype=object)
            typed = np.isin(subs, TYPES)
            if not typed.any():
                continue
            C = z[f"{p}__F"].astype(float) - z[f"{p}__r"].astype(float)[None, :] * z[f"{p}__N"].astype(float)
            C, subs_t = C[:, typed], subs[typed]
            pre = t < first - 1.0
            for name, med in (("raw_pre", np.nanmedian(C[pre], axis=0) if pre.sum() > 100 else np.full(C.shape[1], np.nan)),
                              ("raw_all", np.nanmedian(C, axis=0))):
                ok = med > 0
                if ok.any():
                    sig[name].append((t, causal.causal_trace(t, C[:, ok] / med[ok] - 1, TAU), subs_t[ok]))
            cols = np.array([int(c) for c in z[f"{p}__cols"]])[typed]
            td = tr[f"{p}__t"]
            sig["dff"].append((td, causal.causal_trace(td, tr[f"{p}__dff"][:, cols].astype(np.float64), TAU), subs_t))
        base = {"session_id": sid, "mouse": str(s["subject_id"].iloc[0]), "label": label, "set": GROUPS[label][0],
                "group": GROUPS[label][1], "n_onsets": len(on), "run": np.nanmean(s["run_speed"].to_numpy(float)[k])}
        for name, planes in sig.items():
            if not planes:
                continue
            v = window_values(planes, on)
            for ty in TYPES:
                if (ty, "pre") not in v:
                    continue
                comp = {"resp": v[(ty, "resp")] - v[(ty, "pre")]}
                if ty == "Vip":
                    comp.update({"early": v[(ty, "early")] - v[(ty, "pre")], "late": v[(ty, "late")] - v[(ty, "pre")]})
                for c, val in comp.items():
                    rows.append({**base, "signal": name, "subclass": ty, "component": c, "value": val})
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "q30_sessions.csv", index=False)
    m = d.groupby(["signal", "set", "group", "subclass", "component", "mouse"])["value"].mean()
    pd.set_option("display.width", 250)
    print("sessions per group:", d.drop_duplicates("session_id").groupby(["set", "group"]).size().to_dict())
    runs = d.drop_duplicates("session_id").groupby(["set", "group", "mouse"])["run"].mean().groupby(["set", "group"]).mean()
    print("mean running speed (cm/s):", runs.round(1).to_dict())
    tests = []
    for (sig, st), x in m.groupby(level=["signal", "set"]):
        x = x.droplevel(["signal", "set"])
        for (ty, c) in sorted({(a, b) for a, b in zip(x.index.get_level_values("subclass"), x.index.get_level_values("component"))}):
            nov, fam = x.loc[("novel", ty, c)], x.loc[("familiar", ty, c)]
            mice = nov.index.intersection(fam.index)
            a = across_mice(fam[mice] - nov[mice])
            tests.append({"signal": sig, "set": st, "subclass": ty, "component": c, "novel": nov[mice].mean() * 1e3,
                          "familiar": fam[mice].mean() * 1e3, "fam_minus_novel": a["mean"] * 1e3, "n_pos": a["n_pos"],
                          "n_mice": a["n_mice"], "p": a["p"], "ratio_of_means": fam[mice].mean() / nov[mice].mean()})
        for other in ("Pvalb", "Lamp5", "Vip"):
            comp = "early" if other == "Vip" else "resp"
            r_sst = np.log(x.loc[("familiar", "Sst", "resp")] / x.loc[("novel", "Sst", "resp")])
            r_oth = np.log(x.loc[("familiar", other, comp)] / x.loc[("novel", other, comp)])
            diff = (r_sst - r_oth).replace([np.inf, -np.inf], np.nan).dropna()
            a = across_mice(diff)
            tests.append({"signal": sig, "set": st, "subclass": f"log ratio Sst minus {other} ({comp})", "component": "",
                          "fam_minus_novel": a["mean"], "n_pos": a["n_pos"], "n_mice": a["n_mice"], "p": a["p"]})
    T = pd.DataFrame(tests)
    T.to_csv(OUT / "q30_tests.csv", index=False)
    print("values x1e3 (log ratios unscaled); fam_minus_novel tested across mice")
    print(T.round({"novel": 1, "familiar": 1, "fam_minus_novel": 2, "p": 4, "ratio_of_means": 2}).to_string(index=False))


if __name__ == "__main__":
    main()
