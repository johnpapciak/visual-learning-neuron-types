#!/usr/bin/env python
"""How do Vip and Sst respond around shown, skipped and changed images, and how does that change with
learning and with new images?

For each session and cell type, the population trace (mean over the session's typed cells of that type) is
cut out around three kinds of slot, from two slots before to two slots after (-1.5 to +2.25 s):
  shown    an ordinary repeated image
  skipped  an omitted image (the gray screen continues)
  change   an image change the mouse missed (so no lick or reward response)
The slot selection is common.event_masks. Each cut-out trace is baseline-subtracted by its own mean over
[-1.5, 0) s (two full image cycles), so traces show deviations from the ongoing image cycle. Sessions need
at least MIN_EVENTS such slots; session traces are averaged within mouse. A fourth trace, skip_minus_shown,
is the raw skipped trace minus the raw shown trace of the same session, with no baseline subtraction
(sessions with MIN_EVENTS of both).

Measures, from each mouse's mean traces (seconds from image onset):
  ramp             shown: [-0.125, 0) minus [-0.375, -0.25)    rise in the gray period before an expected image
  image_resp       shown: [0.125, 0.375) minus [-0.375, -0.25) response to the image, against the pre-image trough
  change_vs_shown  change minus shown, over [0, 0.5)            extra response to a changed image
  skip_excess      raw level over [0.375, 0.75) of skipped minus shown slots, per session (sessions with
                   MIN_EVENTS of both), averaged within mouse: activity late in a skipped slot against the
                   same moment after a shown image. No baseline is used because the slot before a skip is
                   distorted on events: the deconvolution uses later fluorescence, so it already "knows"
                   that no image follows.
Everything is computed on dF/F and on the dataset's deconvolved events. Events lack the slow calcium decay,
so they show timing better.

Tests across mice (one-sample t, uncorrected): each measure at each stage ("level"), Vip minus Sst within
mouse, and the change between stages within mouse ("contrast", mice with both stages).

Inputs: derived/flashes/flashes.csv, population.csv (dF/F), population_events.csv (events).
Outputs (vip_sst/results/):
  responses_traces.csv    signal, subclass, stage, event, mouse, t_start (bin start, s), value
  responses_measures.csv  signal, subclass, stage, measure, mouse, value
  responses_tests.csv     signal, test, stage, measure, subclass, n_mice, mean, n_pos, p
Usage: python vip_sst/code/responses.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (AFTER, BEFORE, FLASHES, MIN_EVENTS, NBINS, STAGES, SUBCLASSES, T,  # noqa: E402
                    across_mice, event_masks, save, window)

EVENTS = ["shown", "skipped", "change"]
CONTRASTS = [("imagesA_early", "imagesA_late"),      # learning
             ("imagesA_late", "novel_B_first"),      # trained A -> new images
             ("familiar_A", "novel_B_first"),        # familiar A -> new images (both imaging sessions)
             ("novel_B_first", "novel_B_repeat")]    # new images -> seen again


def load(signal: str) -> pd.DataFrame:
    """Slot table merged with each cell type's population trace (six bins per slot)."""
    beh = pd.read_csv(FLASHES / "flashes.csv", dtype={"subject_id": str}, low_memory=False,
                      usecols=["session_id", "subject_id", "stage_group", "slot", "gap_before", "is_change",
                               "omitted", "trial_miss", "n_licks", "reward"])
    if signal == "dff":
        traces = pd.read_csv(FLASHES / "population.csv", usecols=lambda c: c in {"session_id", "slot"} or
                             any(c.startswith(f"{s}_b") for s in SUBCLASSES))
    else:
        traces = pd.read_csv(FLASHES / "population_events.csv")
    df = beh.merge(traces, on=["session_id", "slot"], how="inner", validate="one_to_one")
    return df[df["stage_group"].isin(STAGES)].sort_values(["session_id", "slot"]).reset_index(drop=True)


def session_traces(df: pd.DataFrame) -> pd.DataFrame:
    """Mean trace per (session, cell type, event); bin columns 0 .. len(T) - 1. shown, skipped and change are
    baseline-subtracted; skip_minus_shown is raw skipped minus raw shown."""
    rows = []
    for sid, s in df.groupby("session_id", sort=False):
        masks = event_masks(s)
        for sub in SUBCLASSES:
            m = s[[f"{sub}_b{b}" for b in range(NBINS)]].to_numpy(float)
            if np.isnan(m).all():
                continue
            # each slot's window: BEFORE slots, the slot itself and AFTER slots, flattened to bins
            pad = np.vstack([np.full((BEFORE, NBINS), np.nan), m, np.full((AFTER, NBINS), np.nan)])
            win = np.lib.stride_tricks.sliding_window_view(pad, (BEFORE + AFTER + 1, NBINS))[:, 0].reshape(len(m), -1)
            base = win[:, : BEFORE * NBINS].mean(axis=1, keepdims=True)
            key = {"session_id": sid, "subject_id": s["subject_id"].iloc[0],
                   "stage_group": s["stage_group"].iloc[0], "subclass": sub}
            raw = {}
            for ev, mask in masks.items():
                ok = mask & ~np.isnan(win).any(axis=1)
                if ok.sum() >= MIN_EVENTS:
                    rows.append({**key, "event": ev, **dict(enumerate((win[ok] - base[ok]).mean(axis=0)))})
                    raw[ev] = win[ok].mean(axis=0)
            if {"shown", "skipped"} <= set(raw):
                rows.append({**key, "event": "skip_minus_shown",
                             **dict(enumerate(raw["skipped"] - raw["shown"]))})
    return pd.DataFrame(rows)


def skip_excess(df: pd.DataFrame) -> pd.DataFrame:
    """Per (cell type, stage, mouse): raw level over [0.375, 0.75) of skipped minus shown slots, no baseline."""
    rows = []
    for sid, s in df.groupby("session_id", sort=False):
        masks = event_masks(s)
        for sub in SUBCLASSES:
            x = s[[f"{sub}_b{b}" for b in range(3, NBINS)]].to_numpy(float).mean(axis=1)   # bins 3-5 of the slot
            lv = {}
            for ev in ("shown", "skipped"):
                v = x[masks[ev]]
                v = v[~np.isnan(v)]
                lv[ev] = v.mean() if len(v) >= MIN_EVENTS else np.nan
            rows.append({"subject_id": s["subject_id"].iloc[0], "stage_group": s["stage_group"].iloc[0],
                         "subclass": sub, "value": lv["skipped"] - lv["shown"]})
    d = pd.DataFrame(rows).dropna()
    return d.groupby(["subclass", "stage_group", "subject_id"])["value"].mean().reset_index().assign(
        measure="skip_excess")


def measures(mt: pd.DataFrame) -> pd.DataFrame:
    """Per (cell type, stage, mouse) measures from the mouse-mean traces."""
    w = {k: window(*v) for k, v in {"pre": (-0.125, 0), "trough": (-0.375, -0.25), "peak": (0.125, 0.375),
                                     "chg": (0, 0.5)}.items()}
    out = []
    for (sub, stage), g in mt.groupby(level=["subclass", "stage_group"]):
        ev = {e: g.xs(e, level="event").droplevel(["subclass", "stage_group"]) for e in EVENTS
              if e in g.index.get_level_values("event")}
        res = {}
        if "shown" in ev:
            x = ev["shown"].to_numpy()
            res["ramp"] = pd.Series(x[:, w["pre"]].mean(1) - x[:, w["trough"]].mean(1), ev["shown"].index)
            res["image_resp"] = pd.Series(x[:, w["peak"]].mean(1) - x[:, w["trough"]].mean(1), ev["shown"].index)
            if "change" in ev:
                d = (ev["change"] - ev["shown"]).dropna()
                res["change_vs_shown"] = pd.Series(d.to_numpy()[:, w["chg"]].mean(1), d.index)
        for name, v in res.items():
            out.append(v.rename("value").to_frame().assign(subclass=sub, stage_group=stage, measure=name))
    return pd.concat(out).reset_index()


def tests(meas: pd.DataFrame, signal: str) -> pd.DataFrame:
    wide = meas.pivot_table(index=["measure", "stage_group", "subject_id"], columns="subclass", values="value")
    rows = []
    for (measure, stage), g in wide.groupby(level=["measure", "stage_group"]):
        for sub in SUBCLASSES:
            if sub in g:
                rows.append({"test": "level", "stage": stage, "measure": measure, "subclass": sub,
                             **across_mice(g[sub])})
        if {"Vip", "Sst"} <= set(g.columns):
            rows.append({"test": "Vip - Sst", "stage": stage, "measure": measure, "subclass": "Vip - Sst",
                         **across_mice(g["Vip"] - g["Sst"])})
    for a, b in CONTRASTS:
        for measure in meas["measure"].unique():
            for sub in SUBCLASSES:
                try:
                    d = (wide.loc[(measure, b), sub] - wide.loc[(measure, a), sub]).dropna()
                except KeyError:
                    continue
                if len(d):
                    rows.append({"test": "contrast", "stage": f"{a} -> {b}", "measure": measure, "subclass": sub,
                                 **across_mice(d)})
    return pd.DataFrame(rows).assign(signal=signal)


def main() -> None:
    traces, meas, res = [], [], []
    for signal in ("events", "dff"):
        df = load(signal)
        sess = session_traces(df)
        bins = list(range(len(T)))
        mt = sess.groupby(["subclass", "stage_group", "event", "subject_id"])[bins].mean()
        long = mt.reset_index().melt(id_vars=["subclass", "stage_group", "event", "subject_id"], var_name="bin")
        traces.append(long.assign(signal=signal, t_start=np.round(T[long["bin"].astype(int)], 3)))
        m = pd.concat([measures(mt), skip_excess(df)], ignore_index=True)
        meas.append(m.assign(signal=signal))
        res.append(tests(m, signal))
    ren = {"stage_group": "stage", "subject_id": "mouse"}
    save(pd.concat(traces, ignore_index=True).rename(columns=ren)
         [["signal", "subclass", "stage", "event", "mouse", "t_start", "value"]], "responses_traces")
    save(pd.concat(meas, ignore_index=True).rename(columns=ren)
         [["signal", "subclass", "stage", "measure", "mouse", "value"]], "responses_measures")
    res = pd.concat(res, ignore_index=True)
    save(res[["signal", "test", "stage", "measure", "subclass", "n_mice", "mean", "n_pos", "p"]], "responses_tests")
    print(res[(res["signal"] == "events") & (res["subclass"].isin(["Vip", "Sst"]))].to_string(index=False))


if __name__ == "__main__":
    main()
