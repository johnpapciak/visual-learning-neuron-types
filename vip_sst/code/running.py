#!/usr/bin/env python
"""How do Vip and Sst relate to running, on a gray screen versus during the image task?

Without visual stimuli, running is known to raise Vip activity and, through Vip, to lower Sst activity (the
disinhibition picture); with large visual stimuli running raises Sst too (Dipoppa et al. 2018). Each session here
has both: gray-screen epochs before and after the task, and the task's full-field image flashes.

Population activity: per session and cell type (at least MIN_NEURONS typed neurons), the mean over neurons of dF/F
or deconvolved events in 0.75 s bins (one image cycle); running speed is averaged the same way.
  gray   consecutive bins tiling each gray-screen epoch (MARGIN s trimmed from both ends); sessions need
         MIN_GRAY_S s of usable gray bins.
  task   ordinary image slots (not a change or skipped image, and neither was the previous slot).
  Bins with a lick from LICK_PRE s before, or a reward from REWARD_PRE s before, are dropped.

Measures per session, averaged within mouse, then tested across mice (correlations as Fisher z, shown as r):
  r_speed      correlation of activity with running speed, after removing an intercept and a linear trend per
               epoch from both (gray epochs before and after the task differ in baseline).
  task - gray  r_speed in the task minus on the gray screen, within session (Fisher z difference).
  pair_r       gray screen only: correlation between two types' activity after removing the per-epoch trend,
               running speed and the previous bin's speed. Disinhibition predicts a negative Vip-Sst value.
  onset_early  gray screen only: activity in the first 1.5 s after running starts (0.25 s bins; onset = speed above
               ONSET_SPEED after ONSET_STILL_S s below STILL, averaging above RUN over the next second; lick- and
               reward-free), minus the mean over ONSET_BASE.

Inputs: derived/flashes/neurons.csv and flashes.csv; derived/condensed/<session>/ (traces.npz, epochs.csv,
behavior_events.csv).
Outputs (vip_sst/results/):
  running_mice.csv   per mouse: signal, period, measure, subject (type or pair), mouse, n_sessions, value
                     (Fisher z for correlations, else the measure), r (correlation levels only)
  running_tests.csv  across mice: signal, period, measure, subject, n_mice, mean, r, n_pos, p
Usage: python vip_sst/code/running.py
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, FLASHES, Binner, across_mice, as_bool, save  # noqa: E402

SUBS = ["Vip", "Sst", "Pvalb", "Lamp5"]
PAIRS = [("Vip", "Sst"), ("Pvalb", "Sst"), ("Lamp5", "Sst"), ("Vip", "Pvalb"), ("Vip", "Lamp5"), ("Pvalb", "Lamp5")]
SIGNALS = ["dff", "events"]
BIN, FINE = 0.75, 0.25                 # s: analysis bin (one image cycle); onset bin
MARGIN, MIN_GRAY_S = 2.0, 60.0         # s
STILL, RUN, ONSET_SPEED = 1.0, 5.0, 3.0   # cm/s
LICK_PRE, REWARD_PRE = 1.5, 3.0        # s
MIN_NEURONS, MIN_BINS, MIN_ONSETS = 3, 20, 3
ONSET_STILL_S = 2.0
ONSET_OFFSETS = np.arange(-2.0, 3.0, FINE)     # onset bin starts relative to the onset
ONSET_BASE, ONSET_EARLY = (-2.0, -0.5), (0.0, 1.5)


class Session:
    """Population activity per type and running speed over arbitrary windows, for one session."""

    def __init__(self, sid: str, neurons: pd.DataFrame):
        src = DERIVED / "condensed" / sid
        tr = np.load(src / "traces.npz")
        self.epochs = pd.read_csv(src / "epochs.csv")
        ev = pd.read_csv(src / "behavior_events.csv")
        self.licks = np.sort(ev.loc[ev["event_type"] == "lick", "timestamp"].to_numpy(float))
        self.rewards = np.sort(ev.loc[ev["event_type"] == "reward", "timestamp"].to_numpy(float))
        self.run = Binner(tr["running__t"], tr["running__speed"].astype(np.float64)[:, None])
        plane = neurons["roi_uid"].str[len(sid) + 1:].str.rsplit("_", n=1).str[0].to_numpy()
        col = neurons["roi_uid"].str.rsplit("_", n=1).str[1].astype(int).to_numpy()
        sub = neurons["hcr_subclass"].to_numpy()
        self.binners = {k: [] for k in SIGNALS}       # per signal: (plane binner, type of each of its columns)
        for p in np.unique(plane):
            sel = plane == p
            for k in SIGNALS:
                self.binners[k].append((Binner(tr[f"{p}__t"], tr[f"{p}__{k}"][:, col[sel]].astype(np.float64)),
                                        sub[sel]))
        self.n = {s: int((sub == s).sum()) for s in SUBS}
        planes = np.unique(plane)
        self.span = (max(tr[f"{p}__t"][0] for p in planes), min(tr[f"{p}__t"][-1] for p in planes))

    def pop(self, signal: str, starts: np.ndarray, a: float, b: float) -> pd.DataFrame:
        cols = {s: [] for s in SUBS}
        for binner, sub in self.binners[signal]:
            x = binner(starts, a, b)
            for s in SUBS:
                if (sub == s).any():
                    cols[s].append(x[:, sub == s])
        out = {}
        for s in SUBS:
            if self.n[s] >= MIN_NEURONS:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    out[s] = np.nanmean(np.hstack(cols[s]), axis=1)
            else:
                out[s] = np.full(len(starts), np.nan)
        return pd.DataFrame(out)

    def speed(self, starts: np.ndarray, a: float, b: float) -> np.ndarray:
        return self.run(starts, a, b)[:, 0]

    def clean(self, starts: np.ndarray, a: float, b: float) -> np.ndarray:
        """True where [starts + a, starts + b) has no lick from LICK_PRE s before and no reward from REWARD_PRE s."""
        no_lick = np.searchsorted(self.licks, starts + b) == np.searchsorted(self.licks, starts + a - LICK_PRE)
        no_rew = np.searchsorted(self.rewards, starts + b) == np.searchsorted(self.rewards, starts + a - REWARD_PRE)
        return no_lick & no_rew

    def intervals(self, label: str) -> list[tuple[float, float]]:
        e = self.epochs[self.epochs["label"] == label]
        return [(max(a, self.span[0]) + MARGIN, min(b, self.span[1]) - MARGIN)
                for a, b in zip(e["start_time"], e["stop_time"])
                if min(b, self.span[1]) - max(a, self.span[0]) > 2 * MARGIN]


def gray_bins(s: Session) -> pd.DataFrame:
    rows = [pd.DataFrame({"start": np.arange(a, b - BIN + 1e-9, BIN), "segment": seg})
            for seg, (a, b) in enumerate(s.intervals("spontaneous"))]
    if not rows:
        return pd.DataFrame(columns=["start", "segment", "speed", "prev_speed", "clean"])
    d = pd.concat(rows, ignore_index=True)
    d["speed"] = s.speed(d["start"].to_numpy(), 0.0, BIN)
    d["prev_speed"] = d.groupby("segment")["speed"].shift(1)
    d["clean"] = s.clean(d["start"].to_numpy(), 0.0, BIN)
    return d


def task_bins(s: Session, slots: pd.DataFrame) -> pd.DataFrame:
    quiet = ~as_bool(slots["is_change"]) & ~as_bool(slots["omitted"])
    plain = quiet & np.r_[False, quiet[:-1]]
    d = pd.DataFrame({"start": slots["start_time"].to_numpy(float)[plain], "segment": 0})
    d["speed"] = s.speed(d["start"].to_numpy(), 0.0, BIN)
    d["clean"] = s.clean(d["start"].to_numpy(), 0.0, BIN)
    return d


def residual(y: np.ndarray, X: np.ndarray) -> np.ndarray:
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


def trend_design(d: pd.DataFrame) -> np.ndarray:
    """Intercept and linear time trend per epoch."""
    segs = pd.get_dummies(d["segment"]).to_numpy(float)
    t = d["start"].to_numpy() - d.groupby("segment")["start"].transform("mean").to_numpy()
    return np.hstack([segs, segs * t[:, None]])


def r_speed(d: pd.DataFrame, act: pd.DataFrame) -> dict:
    sp, X = d["speed"].to_numpy(), trend_design(d)
    out = {}
    for sub in SUBS:
        y = act[sub].to_numpy()
        ok = np.isfinite(y) & np.isfinite(sp)
        if ok.sum() >= 2 * MIN_BINS:
            out[("r_speed", sub)] = stats.pearsonr(residual(y[ok], X[ok]), residual(sp[ok], X[ok]))[0]
    return out


def pair_r(d: pd.DataFrame, act: pd.DataFrame) -> dict:
    X = np.hstack([trend_design(d), np.c_[d["speed"].to_numpy(), d["prev_speed"].to_numpy()]])
    out = {}
    for a, b in PAIRS:
        ya, yb = act[a].to_numpy(), act[b].to_numpy()
        ok = np.isfinite(ya) & np.isfinite(yb) & np.isfinite(X).all(axis=1)
        if ok.sum() >= 4 * MIN_BINS:
            out[("pair_r", f"{a}-{b}")] = stats.pearsonr(residual(ya[ok], X[ok]), residual(yb[ok], X[ok]))[0]
    return out


def onset_early(s: Session, signal: str) -> dict:
    """Mean response in the first 1.5 s after running onsets on the gray screen (sessions with MIN_ONSETS)."""
    k_still, k_next = int(round(ONSET_STILL_S / FINE)), int(round(1.0 / FINE))
    found = []
    for a, b in s.intervals("spontaneous"):
        grid = np.arange(a, b - FINE + 1e-9, FINE)
        v = s.speed(grid, 0.0, FINE)
        nxt = pd.Series(v).rolling(k_next).mean().shift(-k_next + 1).to_numpy()   # mean speed over the next second
        for i in range(k_still, len(grid)):
            if v[i] > ONSET_SPEED and np.all(v[i - k_still:i] < STILL) and nxt[i] > RUN:
                if grid[i] + ONSET_OFFSETS[0] >= a and grid[i] + ONSET_OFFSETS[-1] + FINE <= b:
                    found.append(grid[i])
    t0 = np.array(found)
    if len(t0):
        t0 = t0[s.clean(t0, ONSET_OFFSETS[0], ONSET_OFFSETS[-1] + FINE)]
    if len(t0) < MIN_ONSETS:
        return {}
    traces = np.stack([s.pop(signal, t0 + o, 0.0, FINE).to_numpy() for o in ONSET_OFFSETS])   # offset x onset x type
    base = (ONSET_OFFSETS >= ONSET_BASE[0]) & (ONSET_OFFSETS < ONSET_BASE[1])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        traces = np.nanmean(traces - np.nanmean(traces[base], axis=0, keepdims=True), axis=1)
    centers = ONSET_OFFSETS + FINE / 2
    early = (centers >= ONSET_EARLY[0]) & (centers < ONSET_EARLY[1])
    return {("onset_early", sub): float(np.mean(traces[early, j])) for j, sub in enumerate(SUBS)}


def summarize(ps: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-mouse means and across-mouse tests: gray levels, task levels (sessions with gray) and task - gray."""
    fisher = ps["measure"].isin(["r_speed", "pair_r"])
    ps = ps.assign(z=np.where(fisher, np.arctanh(ps["value"].clip(-0.999, 0.999)), ps["value"]))
    gray_sids = set(ps.loc[ps["period"] == "gray", "session_id"])
    parts = [ps[ps["period"] == "gray"],
             ps[(ps["period"] == "task") & ps["session_id"].isin(gray_sids)]]
    wide = ps[ps["measure"] == "r_speed"].pivot_table(index=["signal", "session_id", "mouse", "measure", "subject"],
                                                      columns="period", values="z").reset_index()
    wide = wide.dropna(subset=["gray", "task"])
    parts.append(wide.assign(period="task - gray", z=wide["task"] - wide["gray"]))
    keys = ["signal", "period", "measure", "subject"]
    d = pd.concat(parts, ignore_index=True).dropna(subset=["z"])
    mice = d.groupby(keys + ["mouse"]).agg(n_sessions=("z", "size"), value=("z", "mean")).reset_index()
    level = mice["measure"].isin(["r_speed", "pair_r"]) & (mice["period"] != "task - gray")
    mice["r"] = np.where(level, np.tanh(mice["value"]), np.nan)
    tests = []
    for k, g in mice.groupby(keys, sort=False):
        t = across_mice(g.set_index("mouse")["value"])
        is_r = k[2] in ("r_speed", "pair_r") and k[1] != "task - gray"
        tests.append({**dict(zip(keys, k)), **t, "r": np.tanh(t["mean"]) if is_r else np.nan})
    tests = pd.DataFrame(tests)[keys + ["n_mice", "mean", "r", "n_pos", "p"]]
    return mice, tests


def main() -> None:
    warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
    neurons = pd.read_csv(FLASHES / "neurons.csv")
    neurons = neurons[neurons["hcr_subclass"].isin(SUBS)]
    flashes = pd.read_csv(FLASHES / "flashes.csv", dtype={"subject_id": str},
                          usecols=["session_id", "subject_id", "slot", "start_time", "is_change", "omitted"])
    mouse = flashes.drop_duplicates("session_id").set_index("session_id")["subject_id"]

    rows = []
    for sid, g in neurons.sort_values(["session_id", "neuron"]).groupby("session_id"):
        s = Session(sid, g)
        slots = flashes[flashes["session_id"] == sid].sort_values("slot")
        periods = {"gray": gray_bins(s), "task": task_bins(s, slots)}
        for period, d in periods.items():
            d = d[d["clean"] & np.isfinite(d["speed"])]
            act = {k: s.pop(k, d["start"].to_numpy(), 0.0, BIN) for k in SIGNALS}
            if period == "gray" and np.isfinite(act["dff"]["Vip"].to_numpy()).sum() * BIN < MIN_GRAY_S:
                break       # too little gray screen: leave the session out (task is compared with gray within it)
            d = d.reset_index(drop=True)
            for k in SIGNALS:
                vals = r_speed(d, act[k])
                if period == "gray":
                    vals.update(pair_r(d, act[k]))
                    vals.update(onset_early(s, k))
                rows += [{"signal": k, "session_id": sid, "mouse": mouse[sid], "period": period, "measure": m,
                          "subject": sub, "value": v} for (m, sub), v in vals.items()]
        print(sid, file=sys.stderr, flush=True)
    mice, tests = summarize(pd.DataFrame(rows))
    save(mice, "running_mice")
    save(tests, "running_tests")
    with pd.option_context("display.width", 200):
        print(tests.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
