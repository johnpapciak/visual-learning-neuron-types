#!/usr/bin/env python
"""Does the state that predicts detection (results 24 and 26) also predict false alarms?

In signal-detection terms, a state that raises hits but not false alarms goes with sensitivity; one that raises
false alarms as much goes with a liberal criterion or a readiness to lick. Catch trials answer this: at a sham
change (trials.csv: catch, not aborted; the slot whose onset is the trial's change_time, where the image does not
change) the mouse either licks in the response window (false alarm) or not (correct rejection).

Trials, cleaned as q28_hit_miss_timing.change_sets: slots +-1 and +-2 neither omitted nor changes, contiguous
slots, no lick or reward in slot -1, engaged and not auto-rewarded. False alarm: trial_false_alarm; correct
rejection: trial_correct_reject with no lick in slots 0 and +1. Hits and misses: change_sets with any lick latency.
Activity: population mean per type over [-0.5, 0) s and [-3, 0) s before the (sham) change, dF/F and the causal
estimate (q29_state_running.window_means), with running over the same window; and, in sessions with raw files, raw
fluorescence with one fixed divisor per cell (q35_state_raw.raw_planes, raw_all). False alarms are few per session,
so trials are pooled within mouse: per mouse and trial kind, OLS of activity on outcome, z(run), z(run)^2 and
z(time in session), each z-scored within session, with session fixed effects ("base"); a second model ("history")
adds the slot's position in its trial and the log time since the last lick and since the last reward (missing
values set to the session's maximum). The outcome coefficient is tested
across mice (mice with at least MIN_MOUSE trials of each outcome). Hits against misses use the same model on the
same sessions, so the two can be compared directly, per mouse ("go minus catch"). As a control for licking itself,
self-initiated licks after ordinary repeats ("spontaneous": the first lick of a bout 0.15-0.75 s after an
ordinary image outside any response window, no lick or reward in the 3 s before) against lick-free control slots,
same sessions and model (spontaneous_sets). Last, among hits with a first
lick inside the response window (< 0.75 s), the same model with the lick latency (z-scored within session) in place
of the outcome: a readiness state would make faster licks follow higher activity. Finally, hit rate, false-alarm
rate, d' and criterion by thirds of the state (sdt_by_thirds), and whether the state carries over from one change
trial to the next (carryover).

Outputs also: q39_sdt_thirds.csv

Output: vip_sst/followup/output/q39_catch_trials.csv (one row per trial), q39_catch_state.csv (coefficients)
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q39_catch_state.py
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "vip_sst" / "code"))
sys.path.insert(0, str(HERE))
from common import AFTER, BEFORE, CYCLE, DERIVED, FLASHES, REPO, Binner, across_mice  # noqa: E402
import q1_gratings as q1  # noqa: E402
from q24_latency import FAMILIAR, TYPES  # noqa: E402
from q28_hit_miss_timing import change_sets, shift  # noqa: E402
from q29_state_running import window_means, zscore  # noqa: E402
from q35_state_raw import raw_planes  # noqa: E402

OUT = HERE / "output"
WINDOWS = {"0.5 s": (-0.5, 0.0), "3 s": (-3.0, 0.0)}
MODELS = {"base": (), "history": ("trial_slot", "since_lick", "since_reward")}
MIN_MOUSE = 10
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)


def catch_sets(s: pd.DataFrame, trials: pd.DataFrame, licks: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Masks of clean false alarms and correct rejections at sham-change slots (slot order)."""
    on = s["start_time"].to_numpy(float)
    sham = np.zeros(len(s), bool)
    ct = trials.loc[trials["catch"].astype(bool) & ~trials["aborted"].astype(bool), "change_time"].dropna().to_numpy(float)
    i = np.clip(np.searchsorted(on, ct), 1, len(on) - 1)
    j = np.where(np.abs(on[i - 1] - ct) < np.abs(on[i] - ct), i - 1, i)
    sham[j[np.abs(on[j] - ct) < 0.02]] = True
    om, ch = s["omitted"].to_numpy(bool), s["is_change"].to_numpy(bool)
    quiet = ~om & ~ch
    nolick = ((s["n_licks"] == 0) & ~s["reward"].astype(bool)).to_numpy()
    contiguous = np.abs(s["gap_before"].to_numpy(float) - CYCLE) < 0.05
    cont = np.all([shift(contiguous, k, False) for k in range(-BEFORE + 1, AFTER + 1)], axis=0)
    nbr = np.all([shift(quiet, k, False) for k in (-2, -1, 1, 2)], axis=0)
    engaged = (s["trial_engaged"] == True).to_numpy() & ~(s["trial_auto_rewarded"] == True).to_numpy()  # noqa: E712
    base = sham & ~om & nbr & cont & shift(nolick, -1, False) & engaged
    fa = base & (s["trial_false_alarm"] == True).to_numpy()  # noqa: E712
    cr = base & (s["trial_correct_reject"] == True).to_numpy() & nolick & shift(nolick, 1, False)  # noqa: E712
    return fa, cr


def spontaneous_sets(s: pd.DataFrame, trials: pd.DataFrame, licks: np.ndarray, rewards: np.ndarray,
                     rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """Masks of self-initiated lick slots and lick-free control slots among ordinary repeats (slot order).

    Ordinary repeat (not a change, sham change or omission), neighbors +-2 the same, contiguous, engaged and not
    auto-rewarded, no change or sham change in the 4 slots before (outside response windows), no lick or reward in
    the 3 s before onset. Lick slot: the first lick 0.15-0.75 s after onset. Control: no lick until 1.5 s after onset;
    a random subset of at most 10 per lick slot.
    """
    on = s["start_time"].to_numpy(float)
    sham = np.zeros(len(s), bool)
    ct = trials.loc[trials["catch"].astype(bool), "change_time"].dropna().to_numpy(float)
    if len(ct):
        i = np.clip(np.searchsorted(on, ct), 1, len(on) - 1)
        j = np.where(np.abs(on[i - 1] - ct) < np.abs(on[i] - ct), i - 1, i)
        sham[j[np.abs(on[j] - ct) < 0.02]] = True
    om, ch = s["omitted"].to_numpy(bool), s["is_change"].to_numpy(bool)
    quiet = ~om & ~ch & ~sham
    contiguous = np.abs(s["gap_before"].to_numpy(float) - CYCLE) < 0.05
    cont = np.all([shift(contiguous, k, False) for k in range(-BEFORE + 1, AFTER + 1)], axis=0)
    nbr = np.all([shift(quiet, k, False) for k in (-2, -1, 1, 2)], axis=0)
    no_recent = np.all([~shift(ch | sham, -k, False) for k in range(1, 5)], axis=0)
    engaged = (s["trial_engaged"] == True).to_numpy() & ~(s["trial_auto_rewarded"] == True).to_numpy()  # noqa: E712
    base = quiet & nbr & cont & no_recent & engaged
    li = np.searchsorted(licks, on, side="left")
    first_after = np.full(len(on), np.inf)
    ok = li < len(licks)
    first_after[ok] = licks[li[ok]] - on[ok]
    last_before = np.full(len(on), np.inf)
    ok = li > 0
    last_before[ok] = on[ok] - licks[li[ok] - 1]
    ri = np.searchsorted(rewards, on, side="left")
    rew_before = np.full(len(on), np.inf)
    ok = ri > 0
    rew_before[ok] = on[ok] - rewards[ri[ok] - 1]
    clear = base & (last_before > 3.0) & (rew_before > 3.0)
    lick = clear & (first_after >= 0.15) & (first_after < 0.75)
    ctrl_idx = np.flatnonzero(clear & (first_after >= 1.5))
    ctrl = np.zeros(len(s), bool)
    if len(ctrl_idx):
        ctrl[rng.choice(ctrl_idx, size=min(len(ctrl_idx), 10 * max(lick.sum(), 1)), replace=False)] = True
    return lick, ctrl


def pooled_coef(g: pd.DataFrame, col: str, x: str = "outcome", extra: tuple = (), fe: str = "session_id") -> float:
    """Coefficient of x (the outcome, or a covariate z-scored within session) on col, with fixed effects for each
    value of column fe (default: session) and within-session z-scored running, its square, time and any extra
    covariates."""
    g = g[g[col].notna() & g["run"].notna() & g[x].notna()]
    if x == "outcome":
        if g["outcome"].sum() < MIN_MOUSE or (1 - g["outcome"]).sum() < MIN_MOUSE:
            return np.nan
        reg = g["outcome"].to_numpy(float)
    else:
        if len(g) < 3 * MIN_MOUSE:
            return np.nan
        reg = g.groupby("session_id")[x].transform(lambda v: zscore(v.to_numpy(float))).to_numpy(float)
    z = {c: g.groupby("session_id")[c].transform(lambda v: zscore(v.to_numpy(float))) for c in ("run", "minutes", *extra)}
    dummies = pd.get_dummies(g[fe]).to_numpy(float)
    X = np.column_stack([reg, z["run"], z["run"] ** 2, z["minutes"], *[z[c] for c in extra], dummies])
    return np.linalg.lstsq(X, g[col].to_numpy(float), rcond=None)[0][0]


def residual(g: pd.DataFrame, col: str) -> pd.Series:
    """col minus its fit on z(run), z(run)^2 and z(time) within one session and trial kind."""
    out = pd.Series(np.nan, index=g.index)
    ok = g[col].notna() & g["run"].notna()
    if ok.sum() <= 5:
        return out
    zr, zt = zscore(g.loc[ok, "run"].to_numpy(float)), zscore(g.loc[ok, "minutes"].to_numpy(float))
    X = np.column_stack([np.ones(ok.sum()), zr, zr ** 2, zt])
    y = g.loc[ok, col].to_numpy(float)
    out[ok] = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    return out


def sdt_by_thirds(d: pd.DataFrame, name: str = "q39_sdt_thirds.csv") -> None:
    """Hit rate, false-alarm rate, d' and criterion by thirds of the state before the (sham) change.

    The state (over [-0.5, 0) s) is residualized on running and time within session and trial kind, then cut into
    thirds within session (go and catch trials together). Rates per mouse and third with the log-linear correction
    ((k + 0.5) / (n + 1)); d' = z(hit) - z(false alarm), criterion = -(z(hit) + z(false alarm)) / 2. High minus
    low third is tested across mice.
    """
    rows = []
    for col in ("raw_Vip-Sst", "dff_Vip-Sst", "causal_Vip-Sst", "raw_Sst", "raw_Vip"):
        d["state"] = d.groupby(["session_id", "kind"], group_keys=False)[["run", "minutes", col]].apply(lambda g: residual(g, col))
        d["third"] = d.groupby("session_id")["state"].transform(
            lambda v: pd.qcut(v.rank(method="first"), 3, labels=False) if v.notna().sum() >= 6 else np.nan)
        r = d.dropna(subset=["third"]).groupby(["mouse", "kind", "third"])["outcome"].agg(["sum", "count"]).reset_index()
        r["rate"] = (r["sum"] + 0.5) / (r["count"] + 1)
        w = r.pivot_table(index=["mouse", "third"], columns="kind", values="rate")
        w["dprime"] = stats.norm.ppf(w["go"]) - stats.norm.ppf(w["catch"])
        w["criterion"] = -0.5 * (stats.norm.ppf(w["go"]) + stats.norm.ppf(w["catch"]))
        for c in ("go", "catch", "dprime", "criterion"):
            a = across_mice((w[c].xs(2, level="third") - w[c].xs(0, level="third")).dropna())
            m = w[c].groupby(level="third").mean()
            rows.append({"state": col, "measure": c, "low": m.get(0), "middle": m.get(1), "high": m.get(2),
                         "high_minus_low": a["mean"], "n_pos": a["n_pos"], "n_mice": a["n_mice"], "p": a["p"]})
    t = pd.DataFrame(rows)
    t.to_csv(OUT / name, index=False)
    print("\nhit rate (go), false-alarm rate (catch), d' and criterion by thirds of the state, mean over mice")
    print(t.round(3).to_string(index=False))


def carryover(d: pd.DataFrame, max_gap: int = 24) -> None:
    """Does the state persist from one change trial to the next (median about 10 s apart)?

    The state over [-0.5, 0) s, residualized on running and time within session and z-scored, for consecutive clean
    change trials at most max_gap slots apart. Per mouse: the correlation between the two trials' states, and a
    linear-probability regression of the later outcome on its own state, the earlier state and the earlier outcome
    (session fixed effects).
    """
    print("\nstate carry-over between consecutive change trials")
    for col in ("raw_Vip-Sst", "dff_Vip-Sst"):
        d["state"] = d.groupby("session_id", group_keys=False)[["run", "minutes", col]].apply(lambda g: residual(g, col))
        d["state"] = d.groupby("session_id")["state"].transform(lambda v: (v - v.mean()) / v.std())
        pairs = []
        for sid, g in d.sort_values("slot").groupby("session_id"):
            sl, st, y = g["slot"].to_numpy(), g["state"].to_numpy(), g["outcome"].to_numpy(float)
            for i in np.flatnonzero((np.diff(sl) <= max_gap) & np.isfinite(st[:-1]) & np.isfinite(st[1:])):
                pairs.append({"mouse": g["mouse"].iloc[0], "session_id": sid, "gap": sl[i + 1] - sl[i],
                              "s0": st[i], "s1": st[i + 1], "y0": y[i], "y1": y[i + 1]})
        p = pd.DataFrame(pairs)
        res = {}
        for m, g in p.groupby("mouse"):
            if len(g) < 40:
                continue
            X = np.column_stack([g["s1"], g["s0"], g["y0"], pd.get_dummies(g["session_id"]).to_numpy(float)])
            b = np.linalg.lstsq(X, g["y1"].to_numpy(float), rcond=None)[0]
            res[m] = {"autocorrelation": np.corrcoef(g["s0"], g["s1"])[0, 1], "own state": b[0], "earlier state": b[1],
                      "earlier outcome": b[2]}
        r = pd.DataFrame(res).T
        print(f"{col}: {len(p)} pairs, median gap {p['gap'].median() * CYCLE:.1f} s, {len(r)} mice")
        for c in r.columns:
            a = across_mice(r[c])
            print(f"  {c:16s} {a['mean']:+.3f} ({a['n_pos']}/{a['n_mice']}, p = {a['p']:.3f})")


def main() -> None:
    lab = q1.labels().set_index("session_id")["label"]
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
    rng = np.random.default_rng(0)
    rows = []
    for sid, s in fl.groupby("session_id", sort=False):
        label = lab.get(sid)
        if label is None or label.startswith("G"):
            continue
        s = s.sort_values("slot").reset_index(drop=True)
        ev = pd.read_csv(DERIVED / "condensed" / sid / "behavior_events.csv")
        licks = np.sort(ev.loc[ev["event_type"] == "lick", "timestamp"].to_numpy(float))
        rewards = np.sort(ev.loc[ev["event_type"].str.contains("reward"), "timestamp"].to_numpy(float))
        trials = pd.read_csv(DERIVED / "condensed" / sid / "trials.csv")
        fa, cr = catch_sets(s, trials, licks)
        if fa.sum() == 0 or cr.sum() == 0:
            continue
        hit, miss, lat = change_sets(s, licks, lick_min=0.0)
        sp, ctrl = spontaneous_sets(s, trials, licks, rewards, rng)
        g = neurons[neurons["session_id"] == sid]
        start = s["start_time"].to_numpy(float)
        minutes = s["time_in_session"].to_numpy(float) / 60
        has_raw = (REPO / "allen_visual_learning_data" / "raw_neuropil" / f"{sid}.npz").exists()
        raw = raw_planes(sid, g, start.min())["raw_all"] if has_raw else []
        for kind, pos, neg in (("catch", fa, cr), ("go", hit, miss), ("spontaneous", sp, ctrl)):
            k = np.flatnonzero(pos | neg)
            if not pos.any() or not neg.any():
                continue
            hist = {c: s[c].to_numpy(float) for c in ("since_lick", "since_reward")}
            base = pd.DataFrame({"session_id": sid, "mouse": str(s["subject_id"].iloc[0]), "label": label, "kind": kind,
                                 "slot": s["slot"].to_numpy()[k], "outcome": pos[k].astype(int), "minutes": minutes[k],
                                 "lat": np.where(pos[k] & np.isfinite(lat[k]), lat[k], np.nan),
                                 "trial_slot": s["trial_slot"].to_numpy(float)[k],
                                 **{c: np.log1p(np.where(np.isfinite(v[k]), v[k], np.nanmax(v))) for c, v in hist.items()}})
            for wname, win in WINDOWS.items():
                wm = window_means(sid, g, start[k], win)
                d = base.assign(window=wname, run=wm["run"])
                for (sig, ty), v in ((key, val) for key, val in wm.items() if key != "run"):
                    d[f"{sig}_{ty}"] = v
                acc = {ty: [] for ty in TYPES}
                for t, f, subs in raw:
                    v = Binner(t, f)(start[k], *win)
                    for ty in TYPES:
                        if (subs == ty).any():
                            acc[ty].append(v[:, subs == ty])
                for ty in TYPES:
                    d[f"raw_{ty}"] = np.nanmean(np.hstack(acc[ty]), axis=1) if acc[ty] else np.nan
                for sig in ("dff", "causal", "raw"):
                    d[f"{sig}_Vip-Sst"] = d[f"{sig}_Vip"] - d[f"{sig}_Sst"]
                rows.append(d)
    d = pd.concat(rows, ignore_index=True)
    d.to_csv(OUT / "q39_catch_trials.csv", index=False)
    n = d[d.window == "0.5 s"].groupby(["kind", "outcome"]).size()
    print(f"sessions {d.session_id.nunique()}; trials: false alarms {n.get(('catch', 1), 0)}, correct rejections {n.get(('catch', 0), 0)}, "
          f"hits {n.get(('go', 1), 0)}, misses {n.get(('go', 0), 0)}")
    print("false alarms per mouse:", d[(d.window == "0.5 s") & (d.kind == "catch") & (d.outcome == 1)].groupby("mouse").size().to_dict())
    measures = [f"{sig}_{ty}" for sig in ("dff", "causal", "raw") for ty in (*TYPES, "Vip-Sst")]
    out = []
    for model, extra in MODELS.items():
        for group, sel in (("all", d.label.notna()), ("familiar", d.label.isin(FAMILIAR))):
            for w, x in d[sel].groupby("window", sort=False):
                for meas in measures:
                    c = {kind: x[x.kind == kind].groupby("mouse").apply(lambda g: pooled_coef(g, meas, extra=extra),
                                                                       include_groups=False).dropna()
                         for kind in ("catch", "go", "spontaneous")}
                    # a criterion (readiness-to-lick) account predicts the same coefficient for false alarms as for
                    # hits; "go minus catch" tests hit-minus-miss minus false-alarm-minus-correct-rejection per mouse.
                    # "catch minus spontaneous": is the state before false alarms the one before any self-initiated lick?
                    c["go minus catch"] = (c["go"] - c["catch"]).dropna()
                    c["catch minus spontaneous"] = (c["catch"] - c["spontaneous"]).dropna()
                    for kind, per in c.items():
                        if len(per) < 3:
                            continue
                        a = across_mice(per)
                        out.append({"model": model, "group": group, "window": w, "kind": kind, "measure": meas,
                                    "mean": a["mean"] * 1e3, "n_pos": a["n_pos"], "n_mice": a["n_mice"], "p": a["p"],
                                    "mouse_values": " ".join(f"{v * 1e3:+.1f}" for v in per)})
    # among hits with a first lick inside the response window: activity per SD of the lick latency (a readiness
    # state would speed the licks)
    hits = d[(d.kind == "go") & (d.outcome == 1) & (d.lat < 0.75)]
    for w, x in hits.groupby("window", sort=False):
        for meas in measures:
            per = x.groupby("mouse").apply(lambda g: pooled_coef(g, meas, "lat"), include_groups=False).dropna()
            if len(per) >= 3:
                a = across_mice(per)
                out.append({"model": "base", "group": "all", "window": w, "kind": "hits: per SD of lick latency", "measure": meas,
                            "mean": a["mean"] * 1e3, "n_pos": a["n_pos"], "n_mice": a["n_mice"], "p": a["p"],
                            "mouse_values": " ".join(f"{v * 1e3:+.1f}" for v in per)})
    o = pd.DataFrame(out)
    o.to_csv(OUT / "q39_catch_state.csv", index=False)
    sdt_by_thirds(d[(d.window == "0.5 s") & d.kind.isin(["go", "catch"])].copy())
    carryover(d[(d.window == "0.5 s") & (d.kind == "go")].copy())
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 60)
    show = o[(o.group == "all") & o.measure.str.endswith(("_Vip", "_Sst", "_Vip-Sst"))].copy()
    print("outcome coefficient x1e3 (false alarm minus correct rejection; hit minus miss; lick minus no lick), pooled "
          "within mouse; all groups and types in q39_catch_state.csv")
    print(show.round({"mean": 1, "p": 3}).to_string(index=False))


if __name__ == "__main__":
    main()
