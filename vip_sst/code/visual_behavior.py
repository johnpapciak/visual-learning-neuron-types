#!/usr/bin/env python
"""Is the effect of new images novelty or image identity? And is the number of active excitatory cells fixed?

In the Visual Learning data, image set B is always the new set, so any effect of new images could instead be an
effect of the B images themselves. Allen Visual Behavior Ophys (VBO) mice did the same task (0.25 s image, 0.5 s
gray, about 5% of images skipped) with the same two image sets, in both orders:
  project VisualBehavior        trained on A, new images B    ("A first")
  project VisualBehaviorTask1B  trained on B, new images A    ("B first")
Per mouse, new minus familiar = the first-exposure OPHYS_4 session minus the last active OPHYS_3 session before it.
In A-first mice that difference is novelty + (B - A); in B-first mice it is novelty - (B - A). The mean of the two
orders' means (the order-balanced effect) is therefore the novelty effect with image identity cancelled. Half the
difference between the orders (the order difference) would be the image-set effect, but the two projects also
differ in cohort, recording period, behavior and, for three of the analyzed A-first excitatory mice, indicator (GCaMP6s, not 6f).

Mice: every VISp mouse of the two projects in the Vip-IRES-Cre, Sst-IRES-Cre and Slc17a7-IRES2-Cre (excitatory)
lines with a released first-exposure OPHYS_4 session; one imaging plane each. Cells: those released for the session.

Measures (the event selection, bins and windows are those of responses.py, from common.py):
  image response  Vip and Sst population mean, after an ordinary repeated image: [0.125, 0.375) s minus the
                  pre-image trough [-0.375, -0.25) s, from event windows baselined on [-1.5, 0) s.
  skip excess     Vip and Sst population mean, skipped minus shown image: the raw level over [0.375, 0.75) s
                  of the slot, with no baseline (sessions with MIN_EVENTS of both kinds), as in responses.py.
  active fraction excitatory cells: the share of cells with any detected event in [0, 0.5) s after a repeated
                  image, averaged over images; compared on the cells released in both sessions, as a natural-log
                  ratio new / familiar. NEMO's k-cap limits the cells firing in each model step; this window
                  spans many steps, so it is not a direct test of the cap.
Signals: VBO's detected events (all lines) and dF/F (Vip and Sst).

Statistics: mice are the unit. Per order, a one-sample t-test of the per-mouse differences against 0. The
order-balanced effect and the order difference come with Welch 95% confidence intervals and two-sided p-values.

Data: the public VBO release (s3://visual-behavior-ophys-data, read over HTTPS). Only the arrays needed are read
from each NWB file, with range requests, and saved under $VB_DATA/extracted/; the project tables go to
$VB_DATA/meta/. VB_DATA defaults to <repo>/allen_visual_learning_data/visual_behavior, beside the Visual
Learning data (that folder is not committed).

Outputs (vip_sst/results/):
  visual_behavior_mice.csv   one row per mouse and measure: order, line, signal, measure, mouse, the two
                             experiments, n_cells (excitatory: cells released in both sessions), the familiar and
                             new values (levels) and value = new - familiar (for active_fraction:
                             log(new / familiar), natural log).
  visual_behavior_tests.csv  per order and order-balanced: n_mice, mean, n_pos, p; for the balanced rows the 95%
                             CI and the order difference; fold = new / familiar (Sst image response: ratio of the mouse
                             means of the levels; active fraction: exp of the mean log ratio). Vip's familiar
                             image response is near zero or negative, so no ratio is given for it.

Usage: VB_DATA=/path/to/data python vip_sst/code/visual_behavior.py [download|analyze]   (default: both;
       download skips files already present)
"""
from __future__ import annotations

import os
import sys
import urllib.request
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common  # noqa: E402
from common import AFTER, BEFORE, MIN_EVENTS, NBINS, STEP, Binner, event_masks, window  # noqa: E402

DATA = Path(os.environ.get("VB_DATA", common.REPO / "allen_visual_learning_data" / "visual_behavior"))
META, RAW = DATA / "meta", DATA / "extracted"
BUCKET = "https://visual-behavior-ophys-data.s3.amazonaws.com/visual-behavior-ophys/"
NWB_URL = BUCKET + "behavior_ophys_experiments/behavior_ophys_experiment_{}.nwb"
TABLES = ["ophys_experiment_table", "ophys_cells_table"]

ORDER = {"VisualBehavior": "A first", "VisualBehaviorTask1B": "B first"}
TRAINED = {"VisualBehavior": "A", "VisualBehaviorTask1B": "B"}
LINES = {"Vip-IRES-Cre": "Vip", "Sst-IRES-Cre": "Sst", "Slc17a7-IRES2-Cre": "Exc"}
IMAGES = {"A": ["im061", "im062", "im063", "im065", "im066", "im069", "im077", "im085"],   # same names as the
          "B": ["im000", "im031", "im035", "im045", "im054", "im073", "im075", "im106"]}   # Visual Learning sets
W = {k: window(*v) for k, v in {"trough": (-0.375, -0.25), "peak": (0.125, 0.375)}.items()}
ACTIVE_WINDOW = (0.0, 0.5)        # s after onset in which an event makes a cell active
MIN_SINCE_CHANGE = 3              # active fraction: repeated images at least this many images after a change
MIN_MATCHED_CELLS = 20            # active fraction: fewest cells released in both sessions


# ---------------------------------------------------------------------------------------------- selection

def choose() -> pd.DataFrame:
    """One row per mouse: its first-exposure OPHYS_4 session (new) and the last active OPHYS_3 before it (familiar)."""
    e = pd.read_csv(META / "ophys_experiment_table.csv", parse_dates=["date_of_acquisition"])
    e = e[e["project_code"].isin(ORDER) & e["cre_line"].isin(LINES) & (e["targeted_structure"] == "VISp")
          & ~e["passive"].astype(bool)]
    rows, dropped = [], 0
    for (proj, cre, mouse), g in e.groupby(["project_code", "cre_line", "mouse_id"]):
        if g["ophys_container_id"].nunique() != 1:
            raise ValueError(f"mouse {mouse}: more than one imaging plane")
        g = g.sort_values("date_of_acquisition")
        new = g[(g["session_number"] == 4) & (g["prior_exposures_to_image_set"] == 0)]
        if new.empty:                                # only retake OPHYS_4 sessions, or none released
            dropped += 1
            continue
        new = new.iloc[0]
        fam = g[(g["session_number"] == 3) & (g["date_of_acquisition"] < new["date_of_acquisition"])]
        if fam.empty:
            dropped += 1
            continue
        fam = fam.iloc[-1]
        if fam["image_set"] != TRAINED[proj] or new["image_set"] == TRAINED[proj]:
            raise ValueError(f"mouse {mouse}: unexpected image sets")
        rows.append({"order": ORDER[proj], "line": LINES[cre], "mouse": str(mouse),
                     "familiar_experiment": int(fam["ophys_experiment_id"]),
                     "new_experiment": int(new["ophys_experiment_id"]),
                     "familiar_images": fam["image_set"], "new_images": new["image_set"]})
    print(f"{len(rows)} mice; {dropped} without a first-exposure OPHYS_4 and an OPHYS_3 before it", file=sys.stderr)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------------------------- download

def download_tables() -> None:
    META.mkdir(parents=True, exist_ok=True)
    for name in TABLES:
        if not (META / f"{name}.csv").exists():
            urllib.request.urlretrieve(BUCKET + f"project_metadata/{name}.csv", META / f"{name}.csv")


def extract(job: tuple[int, str]) -> str:
    """Save the arrays this analysis reads from one NWB file: events, cell ids, the task's image table, running,
    licks and rewards (all lines), and dF/F (Vip and Sst). Retries network errors."""
    import fsspec
    import h5py
    eid, line = job
    out, out_dff = RAW / f"{eid}.npz", RAW / f"{eid}_dff.npz"
    need_dff = line in ("Vip", "Sst")
    if out.exists() and (out_dff.exists() or not need_dff):
        return f"present {eid}"
    err = None
    for _ in range(3):
        try:
            fs = fsspec.filesystem("http")
            with (fs.open(NWB_URL.format(eid), "rb", block_size=8 * 2**20, cache_type="blockcache") as f,
                  h5py.File(f, "r") as h):
                o = "processing/ophys/"
                if not out.exists():
                    grp = next(h["intervals"][k] for k in h["intervals"] if k.endswith("_presentations")
                               and "stimulus_block_name" in h["intervals"][k]
                               and b"change_detection_behavior" in set(h["intervals"][k]["stimulus_block_name"][:]))
                    task = grp["stimulus_block_name"][:].astype(str) == "change_detection_behavior"
                    if "processing/rewards" in h:
                        rewards = h["processing/rewards/volume/timestamps"][:]
                    elif np.nansum(h["intervals/trials/reward_volume"][:]) == 0:   # no reward given, no module
                        rewards = np.empty(0)
                    else:
                        raise KeyError(f"{eid}: rewards given but no reward module")
                    np.savez_compressed(out, **{
                        "events": h[o + "event_detection/data"][:].astype(np.float32),
                        "t": h[o + "event_detection/timestamps"][:],
                        "cell_id": h[o + "image_segmentation/cell_specimen_table/cell_specimen_id"][:],
                        "run_t": h["processing/running/speed/timestamps"][:],
                        "run_v": h["processing/running/speed/data"][:].astype(np.float32),
                        "licks": h["processing/licking/licks/timestamps"][:],
                        "rewards": rewards,
                        "start": grp["start_time"][:][task],
                        "image": grp["image_name"][:].astype(str)[task],
                        "is_change": np.nan_to_num(grp["is_change"][:][task]).astype(bool),
                        "omitted": np.nan_to_num(grp["omitted"][:][task]).astype(bool),
                        "since_change": grp["flashes_since_change"][:][task]})
                if need_dff and not out_dff.exists():
                    rois = h[o + "dff/traces/rois"][:]
                    if not (np.array_equal(rois, h[o + "event_detection/rois"][:])
                            and np.array_equal(rois, np.arange(len(rois)))):
                        raise ValueError(f"{eid}: dF/F and event ROI order differ")
                    np.savez_compressed(out_dff, **{
                        "dff": h[o + "dff/traces/data"][:].astype(np.float32),
                        "t": h[o + "dff/traces/timestamps"][:],
                        "cell_id": h[o + "image_segmentation/cell_specimen_table/cell_specimen_id"][:],
                        "valid_roi": h[o + "image_segmentation/cell_specimen_table/valid_roi"][:]})
            return f"ok {line} {eid}"
        except Exception as e:  # network errors: retry, then report
            err = e
    return f"FAILED {line} {eid}: {err!r}"


def download(sel: pd.DataFrame) -> None:
    RAW.mkdir(parents=True, exist_ok=True)
    jobs = sorted({(int(x), r.line) for r in sel.itertuples() for x in (r.familiar_experiment, r.new_experiment)})
    with Pool(4) as pool:
        for msg in pool.imap_unordered(extract, jobs):
            print(msg, file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------------------------- per session

def event_windows(m: np.ndarray) -> np.ndarray:
    """Slots x 6 bins -> windows over slots k-2 .. k+2 (30 bins), each minus its own mean over [-1.5, 0) s."""
    pad = np.vstack([np.full((BEFORE, NBINS), np.nan), m, np.full((AFTER, NBINS), np.nan)])
    win = np.lib.stride_tricks.sliding_window_view(pad, (BEFORE + AFTER + 1, NBINS))[:, 0].reshape(len(m), -1)
    return win - win[:, : BEFORE * NBINS].mean(axis=1, keepdims=True)


def population_measures(z, x: np.ndarray, t: np.ndarray) -> dict:
    """Image response and skip excess of the population mean of x (frames x cells, released cells only)."""
    order = np.argsort(z["start"])
    st = z["start"][order]
    licks, rewards = np.sort(z["licks"]), np.sort(z["rewards"])
    slots = pd.DataFrame({
        "omitted": z["omitted"][order] | (z["image"][order] == "omitted"), "is_change": z["is_change"][order],
        "n_licks": np.searchsorted(licks, st + 0.75) - np.searchsorted(licks, st),
        "reward": (np.searchsorted(rewards, st + 0.75) - np.searchsorted(rewards, st)) > 0,
        "gap_before": np.r_[np.nan, np.diff(st)], "trial_miss": False})
    masks = event_masks(slots)
    b = Binner(t, np.nanmean(x.astype(np.float64), axis=1)[:, None])
    m = np.column_stack([b(st, k * STEP, (k + 1) * STEP)[:, 0] for k in range(NBINS)])      # slots x bins
    out = {"image_response": np.nan, "skip_excess": np.nan}
    win = event_windows(m)
    i = np.flatnonzero(masks["shown"])
    shown = win[i[~np.isnan(win[i]).any(axis=1)]]
    if len(shown) >= MIN_EVENTS:
        shown = shown.mean(axis=0)
        out["image_response"] = shown[W["peak"]].mean() - shown[W["trough"]].mean()
    late = m[:, 3:NBINS].mean(axis=1)                            # raw level over [0.375, 0.75) of each slot
    level = {}
    for kind in ("shown", "skipped"):
        v = late[masks[kind]]
        v = v[~np.isnan(v)]
        level[kind] = v.mean() if len(v) >= MIN_EVENTS else np.nan
    out["skip_excess"] = level["skipped"] - level["shown"]
    return out


def repeat_responses(z, released: np.ndarray) -> np.ndarray:
    """Mean event magnitude of each released cell in [0, 0.5) s after each repeated image (images x cells).
    Repeated image: not a change and at least MIN_SINCE_CHANGE images after one, the previous slot an ordinary image
    0.75 s earlier, no lick in this or the previous slot and no reward in this one."""
    order = np.argsort(z["start"])
    on = z["start"][order]
    omitted = z["omitted"][order] | (z["image"][order] == "omitted")
    is_change = z["is_change"][order]
    licks, rewards = np.sort(z["licks"]), np.sort(z["rewards"])
    n_licks = np.searchsorted(licks, on + 0.75) - np.searchsorted(licks, on)
    reward = (np.searchsorted(rewards, on + 0.75) - np.searchsorted(rewards, on)) > 0
    prev_quiet = np.r_[False, (~is_change & ~omitted)[:-1]]
    contiguous = np.r_[False, np.abs(np.diff(on) - 0.75) < 0.05]
    repeat = (~omitted & ~is_change & (z["since_change"][order] >= MIN_SINCE_CHANGE) & prev_quiet & contiguous
              & (n_licks == 0) & np.r_[False, n_licks[:-1] == 0] & ~reward)
    resp = Binner(z["t"], z["events"].astype(np.float64))(on[repeat], *ACTIVE_WINDOW)   # all cells in the file
    resp = resp[~np.isnan(resp).any(axis=1)]
    return resp[:, pd.Index(z["cell_id"]).get_indexer(released)]


def load_session(job: tuple[int, str, np.ndarray]) -> tuple[int, dict | str]:
    eid, line, released = job
    try:
        z = np.load(RAW / f"{eid}.npz")
        ids = z["cell_id"]
        keep = np.isin(ids, released)
        images = sorted(set(z["image"]) - {"omitted"})
        out = {"images": images}
        if line == "Exc":
            out["responses"], out["cells"] = repeat_responses(z, ids[keep]), ids[keep]
            return eid, out
        out["events"] = population_measures(z, z["events"][:, keep], z["t"])
        d = np.load(RAW / f"{eid}_dff.npz")
        if not (np.array_equal(d["cell_id"], ids) and len(d["t"]) == len(z["t"]) and np.allclose(d["t"], z["t"])
                and d["valid_roi"][keep].all()):
            raise ValueError("dF/F file does not match the event file")
        out["dff"] = population_measures(z, d["dff"][:, keep], d["t"])
        return eid, out
    except Exception as e:  # reported and left out
        return eid, f"{e!r}"


# ---------------------------------------------------------------------------------------------- analysis

def per_mouse(sel: pd.DataFrame, S: dict) -> pd.DataFrame:
    rows = []
    for r in sel.itertuples():
        a, b = S.get(r.familiar_experiment), S.get(r.new_experiment)
        if not (isinstance(a, dict) and isinstance(b, dict)):
            continue
        base = {"order": r.order, "line": r.line, "mouse": r.mouse, "familiar_experiment": r.familiar_experiment,
                "new_experiment": r.new_experiment}
        if r.line == "Exc":
            cells = np.intersect1d(a["cells"], b["cells"])
            if len(cells) < MIN_MATCHED_CELLS:
                continue
            fa, fb = ((s["responses"][:, pd.Index(s["cells"]).get_indexer(cells)] > 0).mean(axis=1).mean()
                      for s in (a, b))
            rows.append({**base, "signal": "events", "measure": "active_fraction", "n_cells": len(cells),
                         "familiar": fa, "new": fb, "value": np.log(fb / fa)})
            continue
        for sig in ("events", "dff"):
            for m in ("image_response", "skip_excess"):
                fa, fb = a[sig][m], b[sig][m]
                rows.append({**base, "signal": sig, "measure": m, "familiar": fa, "new": fb, "value": fb - fa})
    cols = ["order", "line", "signal", "measure", "mouse", "familiar_experiment", "new_experiment", "n_cells",
            "familiar", "new", "value"]
    return pd.DataFrame(rows)[cols]


def tests(mice: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (line, sig, m), g in mice.groupby(["line", "signal", "measure"], sort=False):
        g = g.dropna(subset=["value"])
        per = {o: g[g["order"] == o] for o in ORDER.values()}
        for o, d in per.items():
            fold = (np.exp(d["value"].mean()) if m == "active_fraction"
                    else d["new"].mean() / d["familiar"].mean() if (m, line) == ("image_response", "Sst") else np.nan)
            rows.append({"line": line, "signal": sig, "measure": m, "order": o,
                         **common.across_mice(d["value"]), "fold": fold})
        a, b = (per[o]["value"].to_numpy() for o in ORDER.values())
        va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
        se = 0.5 * np.sqrt(va + vb)
        df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
        half = stats.t.ppf(0.975, df) * se
        effect, diff = (a.mean() + b.mean()) / 2, (a.mean() - b.mean()) / 2
        rows.append({"line": line, "signal": sig, "measure": m, "order": "balanced", "n_mice": len(a) + len(b),
                     "mean": effect, "n_pos": int((a > 0).sum() + (b > 0).sum()),
                     "p": 2 * stats.t.sf(abs(effect) / se, df),
                     "fold": np.exp(effect) if m == "active_fraction" else np.nan,
                     "ci_lo": effect - half, "ci_hi": effect + half, "order_difference": diff,
                     "order_difference_lo": diff - half, "order_difference_hi": diff + half,
                     "p_order_difference": 2 * stats.t.sf(abs(diff) / se, df)})
    return pd.DataFrame(rows)


def check_images(sel: pd.DataFrame, S: dict) -> None:
    """Each session shows exactly its labeled image set, and the sets are the Visual Learning sets A and B."""
    for r in sel.itertuples():
        for eid, s in ((r.familiar_experiment, r.familiar_images), (r.new_experiment, r.new_images)):
            if isinstance(S.get(eid), dict) and S[eid]["images"] != IMAGES[s]:
                raise ValueError(f"{eid}: images {S[eid]['images']} are not set {s}")
    vl = pd.read_csv(common.FLASHES / "flashes.csv", usecols=["stage_group", "image_name"])
    for stage, s in (("familiar_A", "A"), ("novel_B_first", "B")):
        if sorted(set(vl.loc[vl["stage_group"] == stage, "image_name"]) - {"omitted"}) != IMAGES[s]:
            raise ValueError(f"Visual Learning {stage} images differ from VBO set {s}")


def analyze(sel: pd.DataFrame) -> None:
    cells = pd.read_csv(META / "ophys_cells_table.csv", usecols=["ophys_experiment_id", "cell_specimen_id"])
    released = {k: g["cell_specimen_id"].to_numpy() for k, g in cells.groupby("ophys_experiment_id")}
    jobs = [(int(x), r.line, released.get(int(x), np.array([], dtype=np.int64)))
            for r in sel.itertuples() for x in (r.familiar_experiment, r.new_experiment)]
    with Pool(6) as pool:
        S = dict(pool.map(load_session, jobs))
    for eid, msg in S.items():
        if not isinstance(msg, dict):
            print("left out", eid, msg, file=sys.stderr)
    check_images(sel, S)
    mice = per_mouse(sel, S)
    res = tests(mice)
    common.save(mice, "visual_behavior_mice")
    common.save(res, "visual_behavior_tests")
    print(res[["line", "signal", "measure", "order", "n_mice", "mean", "n_pos", "p", "fold"]].to_string(index=False))


def main(step: str) -> None:
    warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
    warnings.filterwarnings("ignore", "invalid value encountered", RuntimeWarning)
    download_tables()
    sel = choose()
    if step in ("download", "all"):
        download(sel)
    if step in ("analyze", "all"):
        analyze(sel)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "all")
