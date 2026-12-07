#!/usr/bin/env python
"""Do the inhibitory population patterns behave like NEMO assemblies? Two tests on single-cell patterns (all
typed neurons of a session together), with the mouse as the unit.

1. Recall during skipped images. In NEMO, a learned sequence of assemblies can replay its next item (replay at a
   skipped image is our extrapolation, not a published NEMO prediction). At a
   skipped image the expected item is the image being repeated (the last one shown, 0.75 s earlier). A decoder
   learns each image's evoked pattern (mean of 0.125-0.375 s after onset over ordinary flashes away from the
   test events; nearest centroid by Pearson correlation, neurons z-scored with training statistics) and is
   applied to every 0.125 s bin from 0.75 s before to 0.75 s after the time the skipped image was due. Test
   patterns are centered on their mean over test events at each bin. Scores are balanced accuracy minus chance.
   Without recall, information about the last image can only decay, so the test is
       rise = early [0.125, 0.375) s  minus  pre [-0.25, 0) s:   recall predicts rise > 0.
   late_minus_early ([0.375, 0.75) minus early) asks whether decodability recovers before the next image.
   Reference: ordinary shown images with the same history (the image does appear at 0 s), subsampled to the
   number of skipped events per image.
   Sensitivity: the same test after adding a fraction of each image's own evoked response (its rise from the
   previous slot's last bin to 0.125-0.375 s, estimated on half of the training flashes; the decoder is trained
   on the other half) to the skipped slot at 0.125-0.375 s.
2. Settling within the first new-image session. In NEMO, repeated input makes an assembly converge. A flash's
   response is its mean over [0, 0.375) s (events) or [0.125, 0.375) s minus the previous slot's last bin
   (dF/F). Each image's response pattern, centered across images (so it holds which neurons prefer this image),
   is measured in bins of exposure number (how often the image has been shown so far; exactly 5 flashes per
   image per bin, 20 random draws averaged) and correlated with the image's pattern in the next session, over
   neurons tracked in both. Settling = last bin minus first bin. Control: the same for the first later-B
   session against the one after it (images no longer new).

Conditions: familiar = familiar_A and later B sessions pooled within mouse (also without the OPHYS_6 sessions,
the later B sessions in which the mice almost stop licking); novel_B_first. Signals: deconvolved events (both
tests) and dF/F (settling). Statistics: session values averaged within mouse, one-sample t across mice.

Inputs (common.DERIVED): flashes/{flashes.csv, neurons.csv, arrays/<session>.npy}, condensed/<session>/traces.npz
(event traces), sessions.csv (training stage).
Outputs (vip_sst/results/):
  patterns_mice.csv    analysis, signal, condition, measure, injected, mouse, value
  patterns_tests.csv   analysis, signal, condition, measure, injected, n_mice, mean, n_pos, p
  patterns_curves.csv  analysis, signal, condition, mouse, bin, x, value. Recall: decodability per bin, x = bin
                       start in s from the expected image. Settling: correlation with the next session per
                       exposure bin, x = the bin's mean exposure number.
  analysis is recall (skipped images), recall_shown (reference), recall_sensitivity (injected = fraction of a
  response added; 0 elsewhere) or settling.
Usage: VL_DERIVED=<derived folder> python vip_sst/code/patterns.py
"""
from __future__ import annotations

import sys
import warnings
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DERIVED, FLASHES, NBINS, STEP, Binner, across_mice, event_masks, save  # noqa: E402

SEED = 0
# Recall
RECALL_STAGES = ["familiar_A", "novel_B_first", "novel_B_repeat"]
TR = np.arange(-NBINS, NBINS) * STEP                  # bin starts: the expected image's previous slot, then its own
MIN_PER_CLASS, MIN_CLASSES = 5, 4                    # skipped events per image; images per session
EVOKED_BINS = [1, 2]                                 # [0.125, 0.375) s within a slot
INJECT = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]
# Settling
SETTLE_STAGES = ["novel_B_first", "novel_B_repeat"]
MIN_PRES, MIN_IMAGES = 20, 4
EXPO_EDGES = [1, 25, 50, 100, 200, 400, 100000]
N_EQ, N_EQ_DRAWS = 5, 20


def rng_for(*keys) -> np.random.Generator:
    """A generator per unit of work, so results do not depend on which other sessions are analyzed."""
    return np.random.default_rng([SEED, *(zlib.crc32(str(k).encode()) for k in keys)])


def shift(x: np.ndarray, k: int, fill) -> np.ndarray:
    """Value at slot i + k."""
    out = np.full(len(x), fill, dtype=x.dtype)
    if k > 0:
        out[:-k] = x[k:]
    elif k < 0:
        out[-k:] = x[:k]
    else:
        out[:] = x
    return out


def event_arrays(sid: str, g: pd.DataFrame, onsets: np.ndarray) -> np.ndarray:
    """Deconvolved events per neuron (g's rows) in six 0.125 s bins per slot: float32 [slot, neuron, bin]
    (binned like the dF/F arrays, through float16)."""
    tr = np.load(DERIVED / "condensed" / sid / "traces.npz")
    out = np.full((len(onsets), len(g), NBINS), np.nan, np.float16)
    plane = g["roi_uid"].str[len(sid) + 1:].str.rsplit("_", n=1).str[0].to_numpy()
    col = g["roi_uid"].str.rsplit("_", n=1).str[1].astype(int).to_numpy()
    for p in np.unique(plane):
        sel = plane == p
        binner = Binner(tr[f"{p}__t"], tr[f"{p}__events"][:, col[sel]].astype(np.float64))
        for b in range(NBINS):
            out[:, sel, b] = binner(onsets, b * STEP, (b + 1) * STEP).astype(np.float16)
    return out.astype(np.float32)


def load(stages: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    flashes = pd.read_csv(FLASHES / "flashes.csv", dtype={"subject_id": str}, low_memory=False)
    flashes = flashes[flashes["stage_group"].isin(stages)]
    neurons = pd.read_csv(FLASHES / "neurons.csv").sort_values(["session_id", "neuron"])
    return flashes, neurons


def sessions_of(flashes: pd.DataFrame, neurons: pd.DataFrame):
    for sid, f in flashes.groupby("session_id"):
        f = f.sort_values("slot").reset_index(drop=True)
        assert (f["slot"].to_numpy() == np.arange(len(f))).all()
        yield sid, f, neurons[neurons["session_id"] == sid].reset_index(drop=True)


# ------------------------------------------------------------------------------------------------ recall
def balanced_acc(y: np.ndarray, pred: np.ndarray, classes: np.ndarray) -> float:
    return float(np.mean([(pred[y == c] == c).mean() for c in classes]))


def predict(centroids: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Index of the centroid with the highest Pearson correlation, for each row of x."""
    c = centroids - centroids.mean(axis=1, keepdims=True)
    c /= np.linalg.norm(c, axis=1, keepdims=True) + 1e-12
    z = x - x.mean(axis=1, keepdims=True)
    z /= np.linalg.norm(z, axis=1, keepdims=True) + 1e-12
    return np.argmax(z @ c.T, axis=1)


def decode_curve(train_x: np.ndarray, train_y: np.ndarray, x: np.ndarray, y: np.ndarray,
                 classes: np.ndarray) -> np.ndarray:
    """Evoked templates (train_x [flashes, neurons]) applied to each bin of x [events, neurons, bins];
    balanced accuracy minus chance per bin."""
    mu, sd = train_x.mean(axis=0), train_x.std(axis=0)
    sd = np.where(sd > 1e-9, sd, 1.0)
    z = (train_x - mu) / sd
    cent = np.stack([z[train_y == c].mean(axis=0) for c in classes])
    cent -= cent.mean(axis=0)
    acc = np.empty(x.shape[2])
    for b in range(x.shape[2]):
        zt = (x[:, :, b] - mu) / sd
        zt = zt - zt.mean(axis=0)                            # remove the pattern common to all test events
        acc[b] = balanced_acc(y, classes[predict(cent, zt)], classes)
    return acc - 1.0 / len(classes)


def recall_session(sid: str, f: pd.DataFrame, g: pd.DataFrame) -> list[dict]:
    """Decodability curves of the expected image around skipped (and reference shown) images in one session."""
    rng = rng_for("recall", sid)
    dff = np.load(FLASHES / "arrays" / f"{sid}.npy").astype(np.float32)
    slot_ok = np.isfinite(dff).all(axis=(1, 2))           # every neuron imaged (drops slots at the edges)
    masks = event_masks(f)
    for ev in ("skipped", "shown"):
        masks[ev] &= slot_ok & shift(slot_ok, -1, False)
    img = f["image_name"].to_numpy(object)
    prev_img = shift(img, -1, None)                        # the expected image = the one being repeated
    skip_idx = np.where(masks["skipped"])[0]
    y_skip = prev_img[skip_idx].astype(str)
    counts = pd.Series(y_skip).value_counts()
    classes = np.array(sorted(counts.index[counts >= MIN_PER_CLASS]))
    if len(classes) < MIN_CLASSES:
        return []
    keep = np.isin(y_skip, classes)
    skip_idx, y_skip = skip_idx[keep], y_skip[keep]
    shown_all = np.where(masks["shown"])[0]
    y_shown_all = prev_img[shown_all].astype(str)
    shown_idx = np.concatenate([rng.choice(shown_all[y_shown_all == c],
                                           min(int((y_skip == c).sum()), int((y_shown_all == c).sum())),
                                           replace=False) for c in classes])
    y_shown = prev_img[shown_idx].astype(str)
    # Training flashes: ordinary repeats, lick-free, away from slots k-2 .. k+1 of every test event.
    om, ch = f["omitted"].to_numpy(bool), f["is_change"].to_numpy(bool)
    quiet = ~om & ~ch
    nolick = ((f["n_licks"] == 0) & ~f["reward"].astype(bool)).to_numpy()
    contiguous = np.abs(f["gap_before"].to_numpy(float) - NBINS * STEP) < 0.05
    train = quiet & shift(quiet, -1, False) & nolick & contiguous & slot_ok & np.isin(img.astype(str), classes)

    def away_from(events: np.ndarray) -> np.ndarray:
        near = np.zeros(len(f), bool)
        for k in events:
            near[max(k - 2, 0): k + 2] = True
        return np.where(train & ~near)[0]

    a = event_arrays(sid, g, f["start_time"].to_numpy(float))
    rows = []
    for name, idx, y in (("recall", skip_idx, y_skip), ("recall_shown", shown_idx, y_shown)):
        ti = away_from(idx)
        x = np.concatenate([a[idx - 1], a[idx]], axis=2)    # [events, neurons, 12 bins]
        acc = decode_curve(a[ti][:, :, EVOKED_BINS].mean(axis=2), img[ti].astype(str), x, y, classes)
        rows.append({"session_id": sid, "analysis": name, "injected": 0.0, **dict(enumerate(acc))})
    # Sensitivity: decoder from half of the training flashes, each image's evoked response from the other half.
    ti = away_from(skip_idx)
    yi = img[ti].astype(str)
    half = pd.Series(yi).groupby(yi).cumcount().to_numpy() % 2 == 0
    tA, tB = ti[half], ti[~half]
    resp = a[tB][:, :, EVOKED_BINS].mean(axis=2) - a[tB - 1][:, :, NBINS - 1]
    evoked = {c: resp[yi[~half] == c].mean(axis=0) for c in classes}
    add = np.stack([evoked[c] for c in y_skip])           # [events, neurons]
    x = np.concatenate([a[skip_idx - 1], a[skip_idx]], axis=2)
    for frac in INJECT:
        xi = x.copy()
        xi[:, :, [NBINS + b for b in EVOKED_BINS]] += frac * add[:, :, None]
        acc = decode_curve(a[tA][:, :, EVOKED_BINS].mean(axis=2), yi[half], xi, y_skip, classes)
        rows.append({"session_id": sid, "analysis": "recall_sensitivity", "injected": frac, **dict(enumerate(acc))})
    return rows


def recall(ophys6: set[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    flashes, neurons = load(RECALL_STAGES)
    rows, info = [], {}
    for sid, f, g in sessions_of(flashes, neurons):
        info[sid] = (f["subject_id"].iloc[0], f["stage_group"].iloc[0])
        rows += recall_session(sid, f, g)
        print("recall", sid, file=sys.stderr, flush=True)
    c = pd.DataFrame(rows)
    c["mouse"] = c["session_id"].map(lambda s: info[s][0])
    c["stage"] = c["session_id"].map(lambda s: info[s][1])
    bins = list(range(len(TR)))
    x = c[bins].to_numpy()
    win = lambda a, b: (TR >= a - 1e-9) & (TR < b - 1e-9)  # noqa: E731
    c["pre"], c["early"], c["late"] = (x[:, win(*w)].mean(axis=1) for w in ((-0.25, 0), (0.125, 0.375), (0.375, 0.75)))
    c["rise"] = c["early"] - c["pre"]
    c["late_minus_early"] = c["late"] - c["early"]
    familiar = c["stage"].isin(["familiar_A", "novel_B_repeat"])
    pools = [c.rename(columns={"stage": "condition"}),
             c[familiar].assign(condition="familiar"),
             c[familiar & ~c["session_id"].isin(ophys6)].assign(condition="familiar without OPHYS_6")]
    c = pd.concat(pools, ignore_index=True)
    measures = ["pre", "early", "late", "rise", "late_minus_early"]
    m = c.groupby(["analysis", "condition", "injected", "mouse"])[measures + bins].mean().reset_index()
    mice = m.melt(id_vars=["analysis", "condition", "injected", "mouse"], value_vars=measures, var_name="measure")
    mice = mice[(mice["analysis"] != "recall_sensitivity") | (mice["measure"] == "rise")]
    curves = m[(m["analysis"] != "recall_sensitivity") & m["condition"].isin(["familiar", "novel_B_first"])]
    curves = curves.melt(id_vars=["analysis", "condition", "mouse"], value_vars=bins, var_name="bin")
    curves["x"] = TR[curves["bin"].astype(int)]
    return mice.assign(signal="events"), curves.assign(signal="events")


# ------------------------------------------------------------------------------------------------ settling
def exposures(f: pd.DataFrame) -> np.ndarray:
    """Per slot: how many times its image has been displayed so far in the session, this slot included."""
    disp = ~f["omitted"].to_numpy(bool)
    out = np.zeros(len(f))
    img = pd.Series(f["image_name"].to_numpy()[disp])
    out[disp] = img.groupby(img).cumcount().to_numpy() + 1
    return out


def settle_session(sid: str, f: pd.DataFrame, g: pd.DataFrame) -> dict:
    """Responses to clean shown flashes: ordinary repeats at least 3 slots after a change, lick- and
    reward-free (this slot and the previous), inside a trial, contiguous, every neuron imaged."""
    om, ch = f["omitted"].to_numpy(bool), f["is_change"].to_numpy(bool)
    quiet = ~om & ~ch
    no_lick = ((f["n_licks"] == 0) & ~f["reward"].astype(bool)).to_numpy()
    base = (quiet & np.r_[False, quiet[:-1]] & (f["slots_since_change"].to_numpy() >= 3) & no_lick
            & np.r_[False, no_lick[:-1]] & f["trials_id"].notna().to_numpy()
            & (np.abs(f["gap_before"].to_numpy(float) - 0.75) < 0.05))
    dff = np.load(FLASHES / "arrays" / f"{sid}.npy").astype(np.float32)
    ev = event_arrays(sid, g, f["start_time"].to_numpy(float))
    pre = np.vstack([np.full((1, dff.shape[1]), np.nan, np.float32), dff[:-1, :, NBINS - 1]])
    resp = {"events": ev[:, :, 0:3].mean(axis=2), "dff": dff[:, :, 1:3].mean(axis=2) - pre}
    sel = base & np.isfinite(resp["events"]).all(axis=1) & np.isfinite(resp["dff"]).all(axis=1)
    return {"mouse": f["subject_id"].iloc[0], "stage": f["stage_group"].iloc[0],
            "image": f["image_name"].to_numpy()[sel], "expo": exposures(f)[sel],
            "resp": {k: v[sel] for k, v in resp.items()}, "cells": g["cell_uid"].to_numpy()}


def image_means(R: np.ndarray, image: np.ndarray, min_pres: int) -> tuple[np.ndarray, np.ndarray]:
    imgs, inv, counts = np.unique(image, return_inverse=True, return_counts=True)
    sums = np.zeros((len(imgs), R.shape[1]))
    np.add.at(sums, inv, R)
    keep = counts >= min_pres
    return imgs[keep], (sums / counts[:, None])[keep]


def zmean(r) -> float:
    r = np.asarray(r, float)
    return float(np.tanh(np.nanmean(np.arctanh(np.clip(r, -0.9999, 0.9999))))) if np.isfinite(r).any() else np.nan


def pattern_corr(i1, M1, i2, M2) -> float:
    """Mean correlation (Fisher z) of image patterns centered across the images both sides have."""
    common = np.intersect1d(i1, i2)
    if len(common) < MIN_IMAGES:
        return np.nan
    A, B = M1[np.searchsorted(i1, common)], M2[np.searchsorted(i2, common)]
    A, B = A - A.mean(axis=0), B - B.mean(axis=0)
    A, B = A - A.mean(axis=1, keepdims=True), B - B.mean(axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        r = (A * B).sum(axis=1) / np.sqrt((A ** 2).sum(axis=1) * (B ** 2).sum(axis=1))
    return zmean(r)


def settling_curve(sa: dict, sb: dict, kind: str, rng: np.random.Generator) -> list[dict]:
    """Correlation of session a's image patterns, per exposure bin, with session b's, over tracked neurons."""
    _, ia, ib = np.intersect1d(sa["cells"], sb["cells"], return_indices=True)
    Ra, Rb = sa["resp"][kind][:, ia], sb["resp"][kind][:, ib]
    next_pat = image_means(Rb, sb["image"], MIN_PRES)
    out = []
    for j, (e0, e1) in enumerate(zip(EXPO_EDGES[:-1], EXPO_EDGES[1:])):
        m = np.flatnonzero((sa["expo"] >= e0) & (sa["expo"] < e1))
        img = sa["image"][m]
        imgs, counts = np.unique(img, return_counts=True)
        ok = imgs[counts >= N_EQ]
        r = []
        if len(ok) >= MIN_IMAGES:
            for _ in range(N_EQ_DRAWS):
                pick = np.concatenate([rng.choice(m[img == i], N_EQ, replace=False) for i in ok])
                r.append(pattern_corr(*image_means(Ra[pick], sa["image"][pick], N_EQ), *next_pat))
        out.append({"bin": j, "x": sa["expo"][m].mean() if len(m) else np.nan, "value": zmean(r) if r else np.nan})
    return out


def settling() -> tuple[pd.DataFrame, pd.DataFrame]:
    flashes, neurons = load(SETTLE_STAGES)
    sessions = {}
    for sid, f, g in sessions_of(flashes, neurons):
        sessions[sid] = settle_session(sid, f, g)
        print("settling", sid, file=sys.stderr, flush=True)
    rows = []
    for mouse in sorted({s["mouse"] for s in sessions.values()}):
        b = sorted(s for s in sessions if sessions[s]["mouse"] == mouse)      # B sessions in date order
        cases = []
        if len(b) >= 2 and sessions[b[0]]["stage"] == "novel_B_first":
            cases.append(("novel", b[0], b[1]))
        rep = [i for i, s in enumerate(b) if sessions[s]["stage"] == "novel_B_repeat"]
        if rep and rep[0] + 1 < len(b):
            cases.append(("control", b[rep[0]], b[rep[0] + 1]))
        for case, sa, sb in cases:
            for kind in ("events", "dff"):
                for r in settling_curve(sessions[sa], sessions[sb], kind, rng_for("settling", sa, kind)):
                    rows.append({"analysis": "settling", "signal": kind, "condition": case, "mouse": mouse, **r})
    curves = pd.DataFrame(rows)
    return settling_change(curves), curves


def settling_change(curves: pd.DataFrame) -> pd.DataFrame:
    """Per mouse: last minus first exposure bin, for the new images, the control, and their difference."""
    mice = []
    for kind, g in curves.groupby("signal"):
        w = g.pivot_table(index="mouse", columns=["condition", "bin"], values="value")
        cn, cc = w["novel"], w["control"]
        dn = cn[cn.columns.max()] - cn[cn.columns.min()]
        dc = cc[cc.columns.max()] - cc[cc.columns.min()]
        change = {"novel": dn, "control": dc, "novel - control": dn - dc}
        for case, v in change.items():
            mice.append(v.rename("value").reset_index().assign(signal=kind, condition=case))
    return pd.concat(mice, ignore_index=True).assign(analysis="settling", measure="last - first bin", injected=0.0)


# ------------------------------------------------------------------------------------------------ main
def main() -> None:
    warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
    stages = pd.read_csv(DERIVED / "sessions.csv", usecols=["session_id", "stage"])
    ophys6 = set(stages.loc[stages["stage"] == "OPHYS_6", "session_id"])
    rmice, rcurves = recall(ophys6)
    smice, scurves = settling()
    keys = ["analysis", "signal", "condition", "measure", "injected"]
    mice = pd.concat([rmice, smice], ignore_index=True).dropna(subset=["value"])[keys + ["mouse", "value"]]
    tests = pd.DataFrame([{**dict(zip(keys, k)), **across_mice(g["value"])} for k, g in mice.groupby(keys, sort=False)])
    curves = pd.concat([rcurves, scurves], ignore_index=True)
    save(mice, "patterns_mice")
    save(tests, "patterns_tests")
    save(curves[["analysis", "signal", "condition", "mouse", "bin", "x", "value"]], "patterns_curves")
    show = tests[(tests["analysis"] != "recall_shown") & tests["measure"].isin(["rise", "late", "late_minus_early",
                                                                               "last - first bin"])]
    print(show.to_string(index=False, float_format=lambda v: f"{v:.4f}"))


if __name__ == "__main__":
    main()
