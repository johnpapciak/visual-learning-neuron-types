#!/usr/bin/env python
"""Is Vip's rise before an image tied to the flash rhythm or to the stimuli?

Before images, each mouse was trained on gratings: static gratings with no flash rhythm (TRAINING_0-1), then 1-2
sessions of the same gratings flashed in exactly the image rhythm (TRAINING_2: 0.25 s on, 0.5 s gray), then the
first session with image set A (TRAINING_3). No earlier analysis used the grating sessions. The flashed-grating
sessions have familiar stimuli in a new rhythm; the first image session has new stimuli in a rhythm known for
1-2 days. A rise that follows the rhythm should be present by the last grating session and carry over to the
first image session; a rise tied to the stimuli should fall at the switch, as it does from image set A to B.

Slot tables for the TRAINING_2 sessions are built with build_data's own functions (slot_table, session_arrays,
population) and written to vip_sst/followup/output/q1_slots/, so the package's derived tables are untouched.
Image sessions are read from derived/flashes/. Measures per session and cell type, on the clean `shown` slots of
common.event_masks (ordinary repeats, lick- and reward-free, contiguous), exactly as responses.py:
  ramp        [-0.125, 0) minus [-0.375, -0.25)
  image_resp  [0.125, 0.375) minus [-0.375, -0.25)
from the session's mean baseline-subtracted trace (sessions with at least MIN_EVENTS such slots). Also per session
quarter (the session's clean slots split in four by order), to see change within a session.

Session labels (per mouse, in date order): G1, G2 = flashed-grating sessions; A1, A2, ... = TRAINING_3 sessions in
order (A1 is the first day of images); late = TRAINING_4-5; famA = OPHYS_1; B1 = first session with set B;
Bn = later B sessions. Contrasts across mice (one-sample t on within-mouse differences):
  G_last > 0; G_last - G_first; A1 - G_last (switch to new stimuli); A_last3 (last TRAINING_3) - A1;
  late - A1; B1 - famA (the known novelty drop, for scale).
Running differs between stages, so the mean running speed on the clean slots is reported with each session.

Outputs: vip_sst/followup/output/q1_sessions.csv, q1_quarters.csv, q1_tests.csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q1_gratings.py
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "vip_sst" / "code"))
from common import (AFTER, BEFORE, DERIVED, FLASHES, MIN_EVENTS, NBINS, SUBCLASSES, T, across_mice,  # noqa: E402
                    event_masks, window)
import build_data as bd  # noqa: E402

OUT = HERE / "output"
SLOTS = OUT / "q1_slots"
W = {"pre": window(-0.125, 0), "trough": window(-0.375, -0.25), "peak": window(0.125, 0.375)}


def build_grating_slots() -> None:
    """Population slot tables (dF/F and events) for the typed TRAINING_2 sessions."""
    warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
    SLOTS.mkdir(parents=True, exist_ok=True)
    typed = pd.read_csv(DERIVED / "typed_cells.csv", dtype={"subject_id": str, "cell_uid": str})
    cs = pd.read_csv(DERIVED / "cell_sessions.csv", low_memory=False,
                     usecols=["session_id", "roi_uid", "cell_uid", "stage", "subject_id"],
                     dtype={"subject_id": str, "cell_uid": str})
    cs = cs[cs["cell_uid"].isin(typed["cell_uid"]) & (cs["stage"] == "TRAINING_2")]
    cs = cs.merge(typed[["cell_uid", "hcr_subclass"]], on="cell_uid", how="left", validate="many_to_one")
    for sid, g in cs.groupby("session_id"):
        if (SLOTS / f"{sid}__events.csv").exists():
            continue
        g = g.sort_values("roi_uid").reset_index(drop=True)
        src = DERIVED / "condensed" / sid
        t = bd.slot_table(sid, src).assign(subject_id=g["subject_id"].iloc[0], stage_group="gratings_flashed")
        on, gap, sub = t["start_time"].to_numpy(float), t["gap_before"].to_numpy(float), g["hcr_subclass"].to_numpy()
        for kind in ("dff", "events"):
            arr = bd.session_arrays(sid, src, g, on, kind=kind)
            pd.concat([t, pd.DataFrame(bd.population(arr, sub, gap), index=t.index)], axis=1).to_csv(
                SLOTS / f"{sid}__{kind}.csv", index=False)
        print(f"built {sid}: {len(t)} slots, {len(g)} typed neurons", flush=True)


def load(signal: str) -> pd.DataFrame:
    beh = pd.read_csv(FLASHES / "flashes.csv", dtype={"subject_id": str}, low_memory=False,
                      usecols=["session_id", "subject_id", "stage_group", "slot", "gap_before", "is_change", "omitted",
                               "trial_miss", "n_licks", "reward", "run_speed"])
    name = "population.csv" if signal == "dff" else "population_events.csv"
    tr = pd.read_csv(FLASHES / name, usecols=lambda c: c in {"session_id", "slot"} or
                     any(c.startswith(f"{s}_b") for s in SUBCLASSES))
    df = beh.merge(tr, on=["session_id", "slot"], how="inner", validate="one_to_one")
    g = [pd.read_csv(p, dtype={"subject_id": str}, low_memory=False) for p in sorted(SLOTS.glob(f"*__{signal}.csv"))]
    return pd.concat([df] + [x[df.columns] for x in g], ignore_index=True).sort_values(["session_id", "slot"])


def labels() -> pd.DataFrame:
    s = pd.read_csv(DERIVED / "sessions.csv", dtype={"subject_id": str}, low_memory=False).sort_values(
        ["subject_id", "session_start_time"])
    rows = []
    for m, g in s.groupby("subject_id"):
        nG = nA = nB = 0
        for r in g.itertuples():
            if r.stage == "TRAINING_2":
                nG += 1; lab = f"G{nG}"
            elif r.stage == "TRAINING_3":
                nA += 1; lab = f"A{nA}"
            elif r.stage in ("TRAINING_4", "TRAINING_5"):
                lab = "late"
            elif r.stage == "OPHYS_1":
                lab = "famA"
            elif r.stage in ("OPHYS_4", "OPHYS_6"):
                nB += 1; lab = "B1" if nB == 1 else "Bn"
            else:
                continue
            rows.append({"session_id": r.session_id, "label": lab, "stage": r.stage, "date": r.date})
    return pd.DataFrame(rows)


def measures(win: np.ndarray) -> dict:
    x = (win - win[:, : BEFORE * NBINS].mean(axis=1, keepdims=True)).mean(axis=0)
    return {"ramp": x[W["pre"]].mean() - x[W["trough"]].mean(), "image_resp": x[W["peak"]].mean() - x[W["trough"]].mean()}


def analyze(df: pd.DataFrame, signal: str) -> tuple[list, list]:
    sess, quart = [], []
    for sid, s in df.groupby("session_id", sort=False):
        mask = event_masks(s)["shown"]
        run = s["run_speed"].to_numpy(float)
        for sub in SUBCLASSES:
            m = s[[f"{sub}_b{b}" for b in range(NBINS)]].to_numpy(float)
            if np.isnan(m).all():
                continue
            pad = np.vstack([np.full((BEFORE, NBINS), np.nan), m, np.full((AFTER, NBINS), np.nan)])
            win = np.lib.stride_tricks.sliding_window_view(pad, (BEFORE + AFTER + 1, NBINS))[:, 0].reshape(len(m), -1)
            ok = np.flatnonzero(mask & ~np.isnan(win).any(axis=1))
            if len(ok) < MIN_EVENTS:
                continue
            key = {"signal": signal, "session_id": sid, "mouse": s["subject_id"].iloc[0], "subclass": sub}
            sess.append({**key, "n_slots": len(ok), "run": np.nanmean(run[ok]), **measures(win[ok])})
            for q, part in enumerate(np.array_split(ok, 4)):
                if len(part) >= MIN_EVENTS:
                    quart.append({**key, "quarter": q + 1, "n_slots": len(part), **measures(win[part])})
    return sess, quart


def pick(g: pd.DataFrame, lab) -> float:
    v = g.loc[g["label"].isin(lab if isinstance(lab, list) else [lab]), "value"]
    return v.mean() if len(v) else np.nan


def main() -> None:
    build_grating_slots()
    lab = labels()
    sess, quart = [], []
    for signal in ("events", "dff"):
        a, b = analyze(load(signal), signal)
        sess += a; quart += b
    sess = pd.DataFrame(sess).merge(lab, on="session_id", how="left")
    quart = pd.DataFrame(quart).merge(lab, on="session_id", how="left")
    sess.to_csv(OUT / "q1_sessions.csv", index=False)
    quart.to_csv(OUT / "q1_quarters.csv", index=False)
    rows = []
    for meas in ("ramp", "image_resp"):
        for (signal, sub), d in sess.groupby(["signal", "subclass"]):
            per = {}
            for m, g in d.groupby("mouse"):
                g = g.sort_values("date").assign(value=lambda x: x[meas])
                gl = sorted(l for l in g["label"] if l.startswith("G"))
                al = sorted((l for l in g["label"] if l.startswith("A")), key=lambda l: int(l[1:]))
                v = {"G_first": pick(g, gl[0]) if gl else np.nan, "G_last": pick(g, gl[-1]) if gl else np.nan,
                     "A1": pick(g, "A1"), "A_last3": pick(g, al[-1]) if al and al[-1] != "A1" else np.nan,
                     "late": pick(g, "late"), "famA": pick(g, "famA"), "B1": pick(g, "B1"), "Bn": pick(g, "Bn")}
                per[m] = v
            p = pd.DataFrame(per).T
            tests = {"G_last": p["G_last"], "A1": p["A1"], "late": p["late"], "famA": p["famA"], "B1": p["B1"],
                     "G_last - G_first (mice with two)": (p["G_last"] - p["G_first"]).where(p["G_last"] != p["G_first"]),
                     "A1 - G_last": p["A1"] - p["G_last"], "A_last3 - A1": p["A_last3"] - p["A1"],
                     "late - A1": p["late"] - p["A1"], "late - G_last": p["late"] - p["G_last"], "B1 - famA": p["B1"] - p["famA"],
                     "B1 - late": p["B1"] - p["late"]}
            for name, v in tests.items():
                v = v.dropna()
                rows.append({"measure": meas, "signal": signal, "subclass": sub, "test": name, **across_mice(v),
                             "mouse_values": ", ".join(f"{m}:{x:+.4f}" for m, x in v.items())})
    tests = pd.DataFrame(rows)
    tests.to_csv(OUT / "q1_tests.csv", index=False)
    pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 130); pd.set_option("display.max_rows", 500)
    v = sess[(sess["signal"] == "events") & (sess["subclass"] == "Vip")].sort_values(["mouse", "date"])
    print(v[["mouse", "date", "label", "n_slots", "run", "ramp", "image_resp"]].round(4).to_string(index=False))
    print(tests[(tests["measure"] == "ramp") & tests["subclass"].isin(["Vip", "Sst"])].round(5).to_string(index=False))
    q = quart[(quart["signal"] == "events") & (quart["subclass"] == "Vip") & quart["label"].isin(["G1", "G2", "A1"])]
    print(q.pivot_table(index=["mouse", "label"], columns="quarter", values="ramp").round(4).to_string())


if __name__ == "__main__":
    main()
