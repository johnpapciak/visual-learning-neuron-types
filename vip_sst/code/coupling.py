#!/usr/bin/env python
"""Are Vip and Sst anticorrelated from moment to moment, as disinhibition predicts?

Disinhibition: Vip cells inhibit Sst cells, so Sst activity should fall when Vip activity rises. All inhibitory
types are imaged at once, so Vip and Sst can be compared slot by slot (0.75 s image slots) within a session. Both
respond to the same images, licks, rewards and running, so the comparison uses what is left after removing those:

  residual   per session, for a cell type's population mean (or one neuron): each 0.125 s bin minus the session's
             mean profile for the slot's context (slot kind x image x lick x reward; contexts seen fewer than
             MIN_CONTEXT times are dropped), then running speed and its change regressed out at the slot level.
             A slot's residual is the mean of its six bins.

Part 1, populations (dF/F and deconvolved events). Pearson r between two types' slot residuals within a session,
Fisher z, averaged over a mouse's sessions, t-test across mice. Shared neuropil and arousal push every pair
positive, so the fair test is whether Vip-Sst sits below Sst's other pairs (session-level z differences).
Conditions: all slots; still slots (< STILL cm/s); running slots (> RUNNING cm/s); and `partial`, each pair after
regressing both residual series on the other two types' residuals.

Part 2, single Sst cells (dF/F). Each Sst cell's residual correlation with the Vip population residual, pooled over
the cell's sessions (weighted by slots). Null: the cell's residual circularly shifted against Vip (N_NULL random
offsets of at least MIN_SHIFT slots), pooled the same way; zs = (r - null mean) / null SD. A shift null is too
narrow when activity drifts within a session, so zs is calibrated: every cell is also paired with the Vip residual
of N_DONORS other sessions of the same mouse (aligned from the session start), where no real coupling can exist,
and zs is divided by the SD of those mismatched zs. Calls: anticorrelated if calibrated zs < -1.96, positively
coupled if > 1.96, else uncoupled. Reference: Pvalb cells against Vip, with the same calibration. Stability: the
pooled r of a cell's odd versus even sessions (in date order), correlated across cells within each mouse.

Inputs: derived/flashes/population.csv, population_events.csv, neurons.csv and arrays/<session>.npy.
Outputs (vip_sst/results/):
  coupling_pairs.csv       per mouse: signal, condition, pair, mouse, n_sessions, z (mean Fisher z) and r (pairs)
  coupling_tests.csv       across mice: signal, condition, pair, n_mice, mean (z), r, n_pos, p
  coupling_cells.csv       per cell: subclass, mouse, cell_uid, n_sessions, n_slots, r_vip, zs, zs_cal, call,
                           r_odd, r_even (Sst only)
  coupling_cell_tests.csv  call counts, false-call rate, calibration factor and odd/even stability
Usage: python vip_sst/code/coupling.py
"""
from __future__ import annotations

import sys
import warnings
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FLASHES, STAGES, across_mice, save  # noqa: E402

SUBS = ["Pvalb", "Sst", "Vip", "Lamp5"]
PAIRS = [("Vip", "Sst"), ("Pvalb", "Sst"), ("Lamp5", "Sst")]
CONTEXT_COLS = ["session_id", "subject_id", "stage_group", "slot", "image_name", "is_change", "omitted",
                "slots_since_change", "n_licks", "reward", "run_speed"]
TRACE_COLS = [f"{sub}_b{b}" for sub in SUBS for b in range(6)]
MIN_CONTEXT = 10                       # fewest slots of a context in a session
STILL, RUNNING = 2.0, 10.0             # cm/s
MIN_STATE_SLOTS = 50                   # fewest still or running slots in a session
N_NULL, MIN_SHIFT, N_DONORS = 1000, 100, 3
Z_CRIT = float(stats.norm.ppf(0.975))
NULL_SHARE = 0.025                     # share called in either tail by chance


# ------------------------------------------------------------------------------------------- residuals

def contexts(s: pd.DataFrame) -> np.ndarray:
    """Context label of every slot: kind (omission, change, after an omission, 1-2 after a change, image),
    image, any lick, any reward."""
    om, ch = s["omitted"].to_numpy(bool), s["is_change"].to_numpy(bool)
    since = s["slots_since_change"].to_numpy(float)
    kind = np.select([om, ch, np.r_[False, om[:-1]], (since >= 1) & (since <= 2)],
                     ["omission", "change", "post_omission", "post_change"], "image")
    image = np.where(om, "-", s["image_name"].astype(str).to_numpy())
    lick = s["n_licks"].to_numpy() > 0
    reward = s["reward"].to_numpy(bool)
    return np.array([f"{k}|{i}|{int(lk)}|{int(rw)}" for k, i, lk, rw in zip(kind, image, lick, reward)])


def design(s: pd.DataFrame, pop: pd.DataFrame):
    """Population bins per type, kept slots, their context codes and the running regressors."""
    x = {sub: pop[[f"{sub}_b{b}" for b in range(6)]].to_numpy(np.float64) for sub in SUBS}
    finite = np.all([np.isfinite(x[sub]).all(axis=1) for sub in SUBS], axis=0) & np.isfinite(s["run_speed"].to_numpy())
    ctx = contexts(s)
    counts = pd.Series(ctx[finite]).value_counts()
    keep = finite & (pd.Series(ctx).map(counts).fillna(0).to_numpy() >= MIN_CONTEXT)
    codes = np.unique(ctx[keep], return_inverse=True)[1]
    speed = s["run_speed"].to_numpy(float)
    reg = np.column_stack([np.ones(keep.sum()), speed[keep], np.r_[0.0, np.diff(speed)][keep]])
    return x, keep, codes, reg


def residual(x: np.ndarray, codes: np.ndarray, reg: np.ndarray) -> np.ndarray:
    """Slot residuals of x (kept slots x 6 bins): context profile removed per bin, then the running fit."""
    n = codes.max() + 1
    r = np.empty_like(x, dtype=np.float64)
    for b in range(x.shape[1]):
        ok = np.isfinite(x[:, b])
        total = np.bincount(codes, np.where(ok, x[:, b], 0.0), n)
        count = np.bincount(codes, ok.astype(float), n)
        with np.errstate(invalid="ignore", divide="ignore"):
            r[:, b] = x[:, b] - (total / count)[codes]
    slot = np.nanmean(r, axis=1)
    fin = np.isfinite(slot)
    beta = np.linalg.lstsq(reg[fin], slot[fin], rcond=None)[0]
    return (r - (reg @ beta)[:, None]).mean(axis=1)


def corr(a: np.ndarray, b: np.ndarray, min_n: int = 10) -> float:
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < min_n or np.std(a[ok]) == 0 or np.std(b[ok]) == 0:
        return np.nan
    return float(np.corrcoef(a[ok], b[ok])[0, 1])


def fisher(r: float) -> float:
    return float(np.arctanh(np.clip(r, -0.999999, 0.999999))) if np.isfinite(r) else np.nan


# ------------------------------------------------------------------------------------------- part 1: populations

def session_pairs(s: pd.DataFrame, pop: pd.DataFrame) -> list[dict]:
    x, keep, codes, reg = design(s, pop)
    res = {sub: residual(x[sub][keep], codes, reg) for sub in SUBS}
    speed = s["run_speed"].to_numpy(float)[keep]
    rows = []
    for a, b in PAIRS:
        pair = f"{a}-{b}"
        rows.append({"condition": "all", "pair": pair, "z": fisher(corr(res[a], res[b]))})
        for state, m in (("still", speed < STILL), ("running", speed > RUNNING)):
            z = fisher(corr(res[a][m], res[b][m])) if m.sum() >= MIN_STATE_SLOTS else np.nan
            rows.append({"condition": state, "pair": pair, "z": z})
        others = [res[o] for o in SUBS if o not in (a, b)]
        ok = np.all(np.isfinite([res[a], res[b], *others]), axis=0)
        design_o = np.column_stack([np.ones(ok.sum())] + [o[ok] for o in others])
        part = [v[ok] - design_o @ np.linalg.lstsq(design_o, v[ok], rcond=None)[0] for v in (res[a], res[b])]
        rows.append({"condition": "partial", "pair": pair, "z": fisher(corr(*part))})
    return rows


def populations(dff: pd.DataFrame, ev: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    for signal, table in (("dff", dff), ("events", ev)):
        for sid, s in table.groupby("session_id", sort=False):
            s = s.sort_values("slot").reset_index(drop=True)
            rows += [{"signal": signal, "session_id": sid, "mouse": s["subject_id"].iloc[0], **r}
                     for r in session_pairs(s, s)]
    sess = pd.DataFrame(rows)
    # Is Vip-Sst lower than Sst's other pairs? Differences of z within each session.
    wide = sess.pivot_table(index=["signal", "session_id", "mouse", "condition"], columns="pair", values="z")
    diffs = [(wide["Vip-Sst"] - wide[other]).rename("z").reset_index().assign(pair=f"Vip-Sst minus {other}")
             for other in ("Pvalb-Sst", "Lamp5-Sst")]
    sess = pd.concat([sess] + diffs, ignore_index=True)

    keys = ["signal", "condition", "pair"]
    mice = sess.groupby(keys + ["mouse"]).agg(n_sessions=("z", "count"), z=("z", "mean")).reset_index()
    mice = mice[mice["n_sessions"] > 0]
    is_pair = ~mice["pair"].str.contains("minus")
    mice["r"] = np.where(is_pair, np.tanh(mice["z"]), np.nan)
    tests = []
    for k, d in mice.groupby(keys, sort=False):
        t = across_mice(d.set_index("mouse")["z"])
        tests.append({**dict(zip(keys, k)), **t, "r": np.tanh(t["mean"]) if "minus" not in k[2] else np.nan})
    tests = pd.DataFrame(tests)[keys + ["n_mice", "mean", "r", "n_pos", "p"]]
    return mice, tests


# ------------------------------------------------------------------------------------------- part 2: single cells

def standardize(x: np.ndarray) -> np.ndarray:
    sd = x.std(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return (x - x.mean(axis=0)) / np.where(sd > 0, sd, np.nan)


def shifted(Y: np.ndarray, v: np.ndarray, offs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Correlation of each column of Y (slots x cells) with v, and with v against Y circularly shifted by the
    offsets in offs (N_NULL x cells): cc[k, j] = mean over t of zY[t, j] * zv[t + k]."""
    n = len(Y)
    zy, zv = standardize(Y), standardize(v[:, None])
    cc = np.fft.irfft(np.conj(np.fft.rfft(zy, axis=0)) * np.fft.rfft(zv, axis=0), n, axis=0) / n
    return cc[0], np.take_along_axis(cc, offs, axis=0).T


def session_residuals(sid: str, s: pd.DataFrame, g: pd.DataFrame) -> dict:
    """Vip population residual and the residuals of every Sst and Pvalb neuron in one session (dF/F)."""
    arr = np.load(FLASHES / "arrays" / f"{sid}.npy")            # float16 [slot, neuron, bin]
    x, keep, codes, reg = design(s, s)
    typ, uid = g["hcr_subclass"].to_numpy(), g["cell_uid"].to_numpy()
    out = {"mouse": s["subject_id"].iloc[0], "vip": residual(x["Vip"][keep], codes, reg)}
    for sub in ("Sst", "Pvalb"):
        idx = np.flatnonzero(typ == sub)
        cols = [residual(arr[:, i, :][keep].astype(np.float64), codes, reg) for i in idx]
        out[sub] = np.column_stack(cols).astype(np.float32) if cols else np.empty((int(keep.sum()), 0), np.float32)
        out[f"{sub}_uid"] = uid[idx]
    return out


def neuron_sessions(ser: dict[str, dict]) -> tuple[pd.DataFrame, dict, pd.DataFrame, np.ndarray]:
    """Per Sst neuron-session: r with Vip, with the Vip residual of N_DONORS other sessions of the mouse, and their
    shift nulls; per Pvalb neuron-session: r with Vip and its null. Null draws are seeded per session."""
    order = {}
    for sid in sorted(ser):
        order.setdefault(ser[sid]["mouse"], []).append(sid)
    rows, nulls, pv_rows, pv_null = [], {}, [], []
    for sid, d in ser.items():
        Y, v = d["Sst"].astype(np.float64), d["vip"]
        n, m = Y.shape
        meta = {"session_id": sid, "mouse": d["mouse"], "n": n}
        rng = np.random.default_rng(zlib.crc32(f"{sid}|dff".encode()))
        if m:
            obs, nul = {}, {}
            obs["vip"], nul["vip"] = shifted(Y, v, rng.integers(MIN_SHIFT, n - MIN_SHIFT, (N_NULL, m)))
            sessions = order[d["mouse"]]
            for k in range(1, N_DONORS + 1):
                donor_sid = sessions[(sessions.index(sid) + k) % len(sessions)]
                if donor_sid == sid:                      # the mouse has too few sessions for this donor
                    obs[f"mis{k}"], nul[f"mis{k}"] = np.full(m, np.nan), np.full((m, N_NULL), np.nan)
                    obs[f"n_mis{k}"] = np.zeros(m)
                    continue
                donor = ser[donor_sid]["vip"]
                n_k = min(n, len(donor))
                off_k = rng.integers(MIN_SHIFT, n_k - MIN_SHIFT, (N_NULL, m))
                obs[f"mis{k}"], nul[f"mis{k}"] = shifted(Y[:n_k], donor[:n_k], off_k)
                obs[f"n_mis{k}"] = np.full(m, n_k)
            for j in np.flatnonzero(np.isfinite(Y).all(axis=0)):
                rows.append({**meta, "cell_uid": d["Sst_uid"][j],
                             **{(k if k.startswith("n_") else f"r_{k}"): float(obs[k][j]) for k in obs}})
                for k in nul:
                    nulls.setdefault(k, []).append(nul[k][j].astype(np.float32))     # float32 to save memory
        P = d["Pvalb"].astype(np.float64)
        if P.shape[1]:
            r, nul = shifted(P, v, rng.integers(MIN_SHIFT, n - MIN_SHIFT, (N_NULL, P.shape[1])))
            for j in np.flatnonzero(np.isfinite(P).all(axis=0)):
                pv_rows.append({**meta, "cell_uid": d["Pvalb_uid"][j], "r_vip": float(r[j])})
                pv_null.append(nul[j].astype(np.float32))
    return pd.DataFrame(rows), {k: np.vstack(v) for k, v in nulls.items()}, pd.DataFrame(pv_rows), np.vstack(pv_null)


def pool(keys: np.ndarray, w: np.ndarray, r: np.ndarray, null: np.ndarray | None = None) -> pd.DataFrame:
    """Slot-weighted pooled r per cell (key) and, given null draws (rows x N_NULL), its pooled null and zs."""
    ok = np.isfinite(w) & np.isfinite(r) & (w > 0)
    codes, uniq = pd.factorize(keys[ok])
    W = np.bincount(codes, w[ok])
    out = pd.DataFrame({"r": np.bincount(codes, w[ok] * r[ok]) / W, "n_slots": W}, index=uniq)
    if null is not None:
        R0 = np.zeros((len(uniq), null.shape[1]))
        np.add.at(R0, codes, w[ok, None] * null[ok])
        R0 /= W[:, None]
        out["zs"] = (out["r"] - R0.mean(axis=1)) / R0.std(axis=1, ddof=1)
    return out


def calls(z) -> np.ndarray:
    z = np.asarray(z, float)
    return np.where(z < -Z_CRIT, "anti", np.where(z > Z_CRIT, "positive", np.where(np.isfinite(z), "uncoupled", "")))


def share_test(share: pd.Series) -> dict:
    """Per-mouse share tested against the chance share NULL_SHARE; n_pos counts mice above it."""
    t = across_mice(share - NULL_SHARE)
    return {**t, "mean": share.mean()}


def single_cells(dff: pd.DataFrame, neurons: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    ser = {}
    for sid, s in dff.groupby("session_id", sort=False):
        s = s.sort_values("slot").reset_index(drop=True)
        ser[sid] = session_residuals(sid, s, neurons[neurons["session_id"] == sid].reset_index(drop=True))
    ns, nulls, pv_ns, pv_null = neuron_sessions(ser)

    # Calibration: zs of every cell against each mismatched donor session; their SD is the calibration factor.
    mis = pd.concat([pool(ns["cell_uid"].to_numpy(), ns[f"n_mis{k}"].to_numpy(float), ns[f"r_mis{k}"].to_numpy(),
                          nulls[f"mis{k}"])[["zs"]].assign(donor=k) for k in range(1, N_DONORS + 1)])
    cal = float(mis["zs"].std(ddof=1))

    keys, w = ns["cell_uid"].to_numpy(), ns["n"].to_numpy(float)
    sst = pool(keys, w, ns["r_vip"].to_numpy(), nulls["vip"])
    # Odd versus even sessions of each cell, in date order (a cell's session ids differ only in their date).
    rank = ns.sort_values("session_id").groupby("cell_uid").cumcount().reindex(ns.index).to_numpy()
    for name, sel in (("odd", rank % 2 == 0), ("even", rank % 2 == 1)):
        sst[f"r_{name}"] = pool(keys[sel], w[sel], ns["r_vip"].to_numpy()[sel])["r"]
    sst["subclass"] = "Sst"
    pv = pool(pv_ns["cell_uid"].to_numpy(), pv_ns["n"].to_numpy(float), pv_ns["r_vip"].to_numpy(), pv_null)
    pv["subclass"] = "Pvalb"
    cells = pd.concat([sst, pv]).rename(columns={"r": "r_vip"}).rename_axis("cell_uid").reset_index()
    mouse = pd.concat([ns, pv_ns]).groupby("cell_uid")["mouse"].first()
    n_sess = pd.concat([ns, pv_ns]).groupby("cell_uid")["session_id"].nunique()
    cells["mouse"], cells["n_sessions"] = cells["cell_uid"].map(mouse), cells["cell_uid"].map(n_sess)
    cells["zs_cal"] = cells["zs"] / cal
    cells["call"] = calls(cells["zs_cal"])
    cells = cells[["subclass", "mouse", "cell_uid", "n_sessions", "n_slots", "r_vip", "zs", "zs_cal", "call",
                   "r_odd", "r_even"]]
    cells = cells.sort_values(["subclass", "mouse", "cell_uid"], ascending=[False, True, True]).reset_index(drop=True)

    rows = []
    for sub in ("Sst", "Pvalb"):
        c = cells[cells["subclass"] == sub]
        for call in ("anti", "uncoupled", "positive"):
            share = c["call"].eq(call).groupby(c["mouse"]).mean()
            rows.append({"item": f"{sub} cells: {call}", "n_cells": len(c), "count": int(c["call"].eq(call).sum()),
                         "share": c["call"].eq(call).mean(),
                         **(share_test(share) if call != "uncoupled" else {})})
    fake = mis.rename_axis("cell_uid").reset_index().assign(mouse=lambda d: d["cell_uid"].map(mouse))
    false_anti = (fake["zs"] / cal) < -Z_CRIT
    rows.append({"item": "mismatched sessions: called anti after calibration (false-call rate)",
                 "n_cells": len(fake), "count": int(false_anti.sum()), "share": false_anti.mean(),
                 **share_test(false_anti.groupby(fake["mouse"]).mean())})
    rows.append({"item": "calibration factor (SD of mismatched zs)", "n_cells": len(fake), "share": np.nan,
                 "mean": cal})
    two = cells.dropna(subset=["r_odd", "r_even"])
    rel = pd.Series({m: stats.pearsonr(d["r_odd"], d["r_even"])[0] for m, d in two.groupby("mouse") if len(d) >= 6})
    rows.append({"item": "Sst cells: odd vs even sessions, r across cells per mouse", "n_cells": len(two),
                 **across_mice(rel)})
    summary = pd.DataFrame(rows)[["item", "n_cells", "count", "share", "n_mice", "mean", "n_pos", "p"]]
    return cells, summary


# ------------------------------------------------------------------------------------------- main

def main() -> None:
    warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
    warnings.filterwarnings("ignore", "invalid value encountered", RuntimeWarning)
    dff = pd.read_csv(FLASHES / "population.csv", usecols=CONTEXT_COLS + TRACE_COLS, dtype={"subject_id": str},
                      low_memory=False)
    dff = dff[dff["stage_group"].isin(STAGES)]
    ev = pd.read_csv(FLASHES / "population_events.csv", usecols=["session_id", "slot"] + TRACE_COLS)
    ev = dff[CONTEXT_COLS].merge(ev, on=["session_id", "slot"], how="left", validate="one_to_one")
    neurons = pd.read_csv(FLASHES / "neurons.csv").sort_values(["session_id", "neuron"])

    mice, tests = populations(dff, ev)
    save(mice, "coupling_pairs")
    save(tests, "coupling_tests")
    cells, summary = single_cells(dff, neurons)
    save(cells, "coupling_cells")
    save(summary, "coupling_cell_tests")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print(tests[tests["condition"].isin(["all", "partial", "still", "running"])].round(4).to_string(index=False))
        print(summary.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
