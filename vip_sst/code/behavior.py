#!/usr/bin/env python
"""Before an image change the mouse detects (hit) rather than misses, is Sst lower and Vip higher, as
disinhibition predicts?

Trials: go trials on engaged stretches (auto-rewarded and aborted trials excluded) whose two images before
the change are ordinary repeats, free of licks and rewards, in contiguous 0.75 s slots. Hits and misses only.
Measure: each cell type's mean dF/F over the 1.5 s before the change (the two slots before it).
Per session (at least MIN_TRIALS hits and MIN_TRIALS misses), a least-squares fit of the measure on hit (0/1)
plus covariates (standardized): running speed over the two slots and its change between them, time in
session, slots since the trial started (the change becomes more likely through a trial) and the trial's
reward rate (engagement). The hit coefficient divided by the measure's SD over the session's trials is the
adjusted hit - miss difference in SD units. Vip - Sst is that difference taken within session.
Session values are averaged within mouse, then tested across mice.

dF/F only: the deconvolved events use later fluorescence, so they pull the post-change slowdown of hits
backward into the pre-change window.

Inputs: derived/flashes/flashes.csv, population.csv.
Outputs (vip_sst/results/):
  behavior_mice.csv   cell_type (Vip, Sst, Pvalb, Lamp5, Vip - Sst), mouse, n_sessions, value (SD units)
  behavior_tests.csv  cell_type, n_mice, mean, n_pos, p
Usage: python vip_sst/code/behavior.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CYCLE, FLASHES, NBINS, STAGES, SUBCLASSES, across_mice, save  # noqa: E402

MIN_TRIALS = 5
COVARIATES = ["run", "drun", "time_in_session", "trial_slot", "trial_reward_rate"]
COLUMNS = ["session_id", "subject_id", "stage_group", "slot", "is_change", "omitted", "gap_before", "n_licks",
           "reward", "run_speed", "time_in_session", "trial_slot", "trial_reward_rate", "trial_go", "trial_hit",
           "trial_miss", "trial_engaged", "trial_auto_rewarded", "trial_aborted"]


def truthy(s: pd.Series) -> np.ndarray:
    return (s == True).to_numpy()  # noqa: E712 (object columns holding True/False/NaN)


def load() -> pd.DataFrame:
    beh = pd.read_csv(FLASHES / "flashes.csv", dtype={"subject_id": str}, low_memory=False, usecols=COLUMNS)
    tr = pd.read_csv(FLASHES / "population.csv", usecols=lambda c: c in {"session_id", "slot"} or
                     any(c.startswith(f"{s}_b") for s in SUBCLASSES))
    df = beh.merge(tr, on=["session_id", "slot"], how="inner", validate="one_to_one")
    return df[df["stage_group"].isin(STAGES)].sort_values(["session_id", "slot"]).reset_index(drop=True)


def change_trials(s: pd.DataFrame) -> pd.DataFrame:
    """One row per usable engaged go-trial change in one session, with the covariates and pre-change levels."""
    k = np.flatnonzero(s["is_change"].to_numpy(bool) & ~s["omitted"].to_numpy(bool) & truthy(s["trial_go"])
                       & ~truthy(s["trial_auto_rewarded"]) & ~truthy(s["trial_aborted"]))
    k = k[k >= 2]
    om, ch = s["omitted"].to_numpy(bool), s["is_change"].to_numpy(bool)
    quiet_img = ~om & ~ch
    no_lick = (s["n_licks"].to_numpy() == 0) & ~s["reward"].to_numpy(bool)
    contiguous = np.abs(s["gap_before"].to_numpy(float) - CYCLE) < 0.05
    ok = quiet_img[k - 1] & quiet_img[k - 2] & no_lick[k - 1] & no_lick[k - 2] & contiguous[k] & contiguous[k - 1]
    k = k[ok]
    run = s["run_speed"].to_numpy(float)
    out = pd.DataFrame({
        "hit": truthy(s["trial_hit"])[k], "miss": truthy(s["trial_miss"])[k],
        "engaged": truthy(s["trial_engaged"])[k],
        "run": (run[k - 1] + run[k - 2]) / 2, "drun": run[k - 1] - run[k - 2],
        "time_in_session": s["time_in_session"].to_numpy(float)[k],
        "trial_slot": s["trial_slot"].to_numpy(float)[k],
        "trial_reward_rate": s["trial_reward_rate"].to_numpy(float)[k]})
    for sub in SUBCLASSES:
        b = s[[f"{sub}_b{i}" for i in range(NBINS)]].to_numpy(float)
        out[sub] = np.hstack([b[k - 2], b[k - 1]]).mean(axis=1)
    out = out[(out["hit"] | out["miss"]) & out["engaged"]]
    return out


def adjusted_hit_effect(t: pd.DataFrame, col: str) -> float:
    """Hit coefficient of the measure on hit + standardized covariates, in units of the measure's SD."""
    cov = t[COVARIATES].to_numpy(float)
    y = t[col].to_numpy(float)
    ok = np.isfinite(y) & np.isfinite(cov).all(axis=1)
    h = t["hit"].to_numpy(bool)[ok]
    if h.sum() < MIN_TRIALS or (~h).sum() < MIN_TRIALS:
        return np.nan
    X = np.column_stack([np.ones(ok.sum()), h.astype(float), cov[ok]])
    X[:, 2:] = (X[:, 2:] - X[:, 2:].mean(0)) / np.where(X[:, 2:].std(0) > 0, X[:, 2:].std(0), 1.0)
    beta = np.linalg.lstsq(X, y[ok], rcond=None)[0]
    sd = y[ok].std()
    return beta[1] / sd if sd > 0 else np.nan


def main() -> None:
    rows = []
    for sid, s in load().groupby("session_id", sort=False):
        t = change_trials(s)
        if t["hit"].sum() < MIN_TRIALS or t["miss"].sum() < MIN_TRIALS:
            continue
        eff = {sub: adjusted_hit_effect(t, sub) for sub in SUBCLASSES}
        eff["Vip - Sst"] = eff["Vip"] - eff["Sst"]
        rows += [{"mouse": s["subject_id"].iloc[0], "cell_type": c, "value": v} for c, v in eff.items()]
    sess = pd.DataFrame(rows).dropna()
    mice = (sess.groupby(["cell_type", "mouse"])["value"].agg(["mean", "size"])
            .rename(columns={"mean": "value", "size": "n_sessions"}).reset_index())
    order = {c: i for i, c in enumerate(SUBCLASSES + ["Vip - Sst"])}
    mice = mice.sort_values(["cell_type", "mouse"], key=lambda c: c.map(order) if c.name == "cell_type" else c)
    save(mice[["cell_type", "mouse", "n_sessions", "value"]], "behavior_mice")
    tests = pd.DataFrame([{"cell_type": c, **across_mice(g["value"])} for c, g in mice.groupby("cell_type", sort=False)])
    save(tests, "behavior_tests")
    print(tests.to_string(index=False))


if __name__ == "__main__":
    main()
