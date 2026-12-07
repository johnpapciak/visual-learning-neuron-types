#!/usr/bin/env python
"""Build the derived tables every analysis in this package reads, from the public Allen Visual Learning release.

The data: six Slc32a1-Cre x jGCaMP8s mice, so every imaged cell is inhibitory, imaged in 8 planes of V1
through the whole change-detection curriculum. Cells are tracked across sessions (ROICaT) and typed after
imaging by HCR (Pvalb, Sst, Vip, Lamp5, Sncg).

Steps, in order. Each skips work already done, so an interrupted step can simply be rerun. Times are for
8 workers on a fast connection.

  manifest   list every imaging session of the six mice from the Allen metadata service      ~1 min
  labels     download each mouse's ROI -> HCR mapping table and HCR cell-type table     ~2 min, 250 MB
  condense   per session (147): download the processed NWB-zarr (~400 MB), keep the dF/F and event
             traces (float16), the ROI table and the stimulus, trial, lick and epoch tables (~60 MB),
             then delete the download                           ~20 min (hours on a slow link), 8 GB kept
  featurize  per session: join HCR labels to ROIs (only where the ROI counts verify the join) and
             compute per-cell summaries (one session, 790322 on 2025-08-13, is excluded here because
             its frames and timestamps disagree)                                                ~2 min
  assemble   sessions.csv, cell_sessions.csv, cells.csv and typed_cells.csv (one row per
             confidently typed, tracked inhibitory cell)                                       <1 min
  flashes    the slot tables in flashes/ (one row per 0.75 s image slot of the 65 typed image-stage
             sessions): flashes.csv, neurons.csv, population.csv (dF/F) and population_events.csv
             (deconvolved events) with each cell type's mean in six 0.125 s bins, and
             arrays/<sid>.npy with every typed cell's binned dF/F                        ~2 min, 1.2 GB

Requirements: the team conda environment (environment.yml) and the AWS CLI (the bucket is public, no
account needed; set AWS_CLI if `aws` is not on the PATH). About 10 GB of free disk, plus ~400 MB per
worker while condensing.
Output: allen_visual_learning_data/derived/ (set VL_DERIVED to write elsewhere); downloads go to
allen_visual_learning_data/Visual-Learning-SWDB/ next to it.

Usage:
  python vip_sst/code/build_data.py all --workers 8
  python vip_sst/code/build_data.py <step> [--workers 4] [--sessions ID ...]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
import traceback
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CYCLE, DERIVED, NBINS, REPO, STAGES, STEP, Binner, as_bool  # noqa: E402

warnings.filterwarnings("ignore", message=".*ndx-events defines a different specification.*")

OUT = DERIVED
RAW = REPO / "allen_visual_learning_data" / "Visual-Learning-SWDB"
BUCKET = "s3://aind-open-data"
MICE = ["782149", "788406", "790322", "800792", "800995", "804363"]
STEPS = ["manifest", "labels", "condense", "featurize", "assemble", "flashes"]

# Label assets per mouse: (ROI -> HCR mapping asset, HCR AnnData asset). The 2026-07-06 mapping assets hold
# the CSV (later ones are empty on the public bucket). 800792's mapping is missing from the metadata index
# (another index files it under 800995); it was found by listing the bucket.
LABEL_ASSETS = {
    "782149": ("multiplane-ophys_782149_2025-03-28_10-55-25_processed_2025-09-11_20-46-54_CTL-coreg-id-mapping_2026-07-06_07-45-32",
               "HCR_782149_unmixed-calibrated_2026-09-21_16-45-08"),
    "788406": ("multiplane-ophys_788406_2025-05-29_11-29-10_processed_2025-10-06_07-53-22_CTL-coreg-id-mapping_2026-07-06_07-56-06",
               "HCR_788406_unmixed-calibrated_2026-09-21_17-39-59"),
    "790322": ("multiplane-ophys_790322_2025-06-11_15-09-29_processed_2025-10-06_19-49-40_CTL-coreg-id-mapping_2026-07-06_07-58-20",
               "HCR_790322_unmixed-calibrated_2026-09-22_19-35-17"),
    "800792": ("multiplane-ophys_800792_2025-07-29_12-31-47_processed_2025-07-30_17-12-17_CTL-coreg-id-mapping_2026-07-06_07-52-42",
               "HCR_800792_unmixed-calibrated_2026-09-22_20-36-36"),
    "800995": ("multiplane-ophys_800995_2025-08-05_13-25-58_processed_2025-08-06_13-03-12_CTL-coreg-id-mapping_2026-07-06_14-56-09",
               "HCR_800995_unmixed-calibrated_2026-09-22_18-47-34"),
    "804363": ("multiplane-ophys_804363_2025-08-12_13-01-00_processed_2025-08-13_14-19-58_CTL-coreg-id-mapping_2026-07-06_07-57-01",
               "HCR_804363_unmixed-calibrated_2026-09-22_17-54-49"),
}

# Session kind from the curriculum stage in the acquisition type (the stimulus table's stop_time is
# unreliable in static-grating sessions, so durations cannot tell them apart).
KIND_BY_STAGE = {"TRAINING_0": "task_gratings_static", "TRAINING_1": "task_gratings_static",
                 "TRAINING_2": "task_gratings_flashed", "TRAINING_3": "task_images", "TRAINING_4": "task_images",
                 "TRAINING_5": "task_images", "OPHYS_1": "task_images", "OPHYS_4": "task_images",
                 "OPHYS_6": "task_images", "STAGE_0": "passive_movies", "STAGE_1": "passive_gratings"}

# Per-cell feature windows (s from onset), following Allen Visual Behavior: 0.5 s response (0.75 s for
# omissions, whose responses are slower) and the 0.5 s gray period before onset as baseline.
FLASH_WINDOWS = {"response": (0.0, 0.5), "baseline": (-0.5, 0.0), "omission": (0.0, 0.75)}
WINDOWS = {
    "task_images": FLASH_WINDOWS,
    "task_gratings_flashed": FLASH_WINDOWS,
    "task_gratings_static": FLASH_WINDOWS,
    "passive_gratings": {"response": (0.0, 2.0), "baseline": (-0.5, 0.0)},   # 2 s drifting gratings, 1 s gray
}
MIN_SPONT_S = 60.0       # spontaneous-epoch features need at least this much gray-screen time
MIN_PER_IMAGE = 5        # presentations per image needed for image tuning
MIN_PRESENTATIONS = 10   # a mean response over fewer presentations is reported as NaN
EVENT_MIN = 1e-3         # event amplitudes below this are numerical noise, not activity
ENGAGED_REWARDS_PER_MIN = 2.0   # engaged when the local earned-reward rate is at least this
ENGAGEMENT_TRIALS = 25          # trials in the centered window used for the local reward rate

FLASH_SUBCLASSES = ["Pvalb", "Sst", "Vip", "Lamp5", "Sncg"]
OUTCOMES = ["go", "catch", "hit", "miss", "false_alarm", "correct_reject", "aborted", "auto_rewarded", "engaged"]


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def aws_cli() -> str:
    path = os.environ.get("AWS_CLI") or shutil.which("aws")
    if not path:
        raise RuntimeError("AWS CLI not found: install it or set AWS_CLI to its path")
    return path


def s3_sync(src: str, dst: Path, *extra: str) -> None:
    subprocess.run([aws_cli(), "s3", "sync", f"{BUCKET}/{src}", str(dst), "--no-sign-request", "--only-show-errors",
                    *extra], check=True, stdout=subprocess.DEVNULL)


# --------------------------------------------------------------------------------------------- manifest

def build_manifest() -> None:
    """Every 8-plane imaging session of the six mice (latest processing of each) -> session_manifest.csv."""
    from aind_data_access_api.document_db import MetadataDbClient

    client = MetadataDbClient(host="api.allenneuraldynamics.org", version="v2",
                              database="metadata_index", collection="data_assets")
    planes_expr = {"$reduce": {
        "input": {"$reduce": {"input": "$acquisition.data_streams", "initialValue": [],
                              "in": {"$concatArrays": ["$$value", {"$ifNull": ["$$this.configurations", []]}]}}},
        "initialValue": [],
        "in": {"$concatArrays": ["$$value", {"$reduce": {"input": {"$ifNull": ["$$this.images", []]}, "initialValue": [],
                                                         "in": {"$concatArrays": ["$$value", {"$ifNull": ["$$this.planes", []]}]}}}]}}}
    records = client.aggregate_docdb_records(pipeline=[
        {"$match": {"data_description.subject_id": {"$in": MICE},
                    "data_description.modalities.abbreviation": "pophys",
                    "acquisition.acquisition_type": {"$exists": True, "$ne": "CENTER_MOUSEMOTION"}}},
        {"$project": {"name": 1, "subject_id": "$data_description.subject_id",
                      "acquisition_type": "$acquisition.acquisition_type",
                      "session_start_time": "$acquisition.acquisition_start_time",
                      "planes": planes_expr}},
        {"$project": {"name": 1, "subject_id": 1, "acquisition_type": 1, "session_start_time": 1,
                      "n_planes": {"$size": "$planes"}, "plane_index": "$planes.plane_index",
                      "depth": "$planes.depth", "structure": "$planes.targeted_structure.acronym"}},
    ])
    d = pd.DataFrame(records)
    pattern = r"^multiplane-ophys_\d+_\d{4}-\d{2}-\d{2}_[\d-]+_processed_\d{4}-\d{2}-\d{2}_[\d-]+$"
    d = d[d["name"].str.match(pattern, na=False)].copy()
    d["session_id"] = d["name"].str.extract(r"^(.+)_processed_")[0]
    d = d.sort_values("name").drop_duplicates("session_id", keep="last")   # latest processing (timestamp sorts as text)
    dropped = d[d["n_planes"] != 8]
    if len(dropped):
        log(f"excluding {len(dropped)} sessions without 8 planes in metadata: {sorted(dropped.session_id)}")
    d = d[d["n_planes"] == 8].copy()

    def planes(row):
        triples = sorted(zip(row["plane_index"], row["structure"], row["depth"]))
        return json.dumps({f"{s}_{i}": dep for i, s, dep in triples})

    d["plane_depths"] = d.apply(planes, axis=1)
    d = d.rename(columns={"name": "asset"})
    d["date"] = d["session_id"].map(lambda s: re.search(r"_(\d{4}-\d{2}-\d{2})_", s).group(1))
    d["session_key"] = d["subject_id"].astype(str) + "_" + d["date"]
    d["date_is_ambiguous"] = d.duplicated(["subject_id", "date"], keep=False)
    d = d.sort_values(["subject_id", "session_start_time"])
    cols = ["session_id", "asset", "subject_id", "acquisition_type", "session_start_time", "date",
            "session_key", "date_is_ambiguous", "plane_depths"]
    d[cols].to_csv(OUT / "session_manifest.csv", index=False)
    log(f"manifest: {len(d)} sessions, {d.subject_id.nunique()} mice, "
        f"{int(d.date_is_ambiguous.sum())} sessions share a date with another session of the same mouse")


def load_manifest() -> pd.DataFrame:
    return pd.read_csv(OUT / "session_manifest.csv", dtype={"subject_id": str})


# ----------------------------------------------------------------------------------------------- labels

def build_labels() -> None:
    """Per mouse: labels/<mouse>_coreg.csv (ROI -> tracked cell -> HCR id) and labels/<mouse>_hcr.csv (HCR
    class, subclass, cluster and normalized gene expression)."""
    import anndata as ad

    lab = OUT / "labels"
    lab.mkdir(parents=True, exist_ok=True)
    for mouse, (coreg_asset, hcr_asset) in LABEL_ASSETS.items():
        s3_sync(coreg_asset, RAW / coreg_asset, "--exclude", "*", "--include", "*_coreg_id_mapping_table.csv")
        s3_sync(hcr_asset, RAW / hcr_asset, "--exclude", "*", "--include", "*_cellxgene_annotated.h5ad")
        m = pd.read_csv(RAW / coreg_asset / f"{mouse}_coreg_id_mapping_table.csv", index_col=0)
        parts = m["unique_roi_id"].str.extract(r"^(\d+)_(\d{4}-\d{2}-\d{2})_(.+)_(\d{4})$")
        m["date"], m["plane"], m["roi_idx"] = parts[1], parts[2], parts[3].astype(int)
        assert (parts[0] == mouse).all() and (m["plane"] == m["plane_id"]).all(), f"unexpected ROI ids for {mouse}"
        m["coreg_processed_asset"] = m["session_name"]
        m = m.rename(columns={"unique_roicat_id": "roicat_id", "matched": "coreg_matched", "max_iou": "coreg_max_iou",
                              "undecided": "coreg_undecided", "changed": "coreg_changed"})
        m[["session_key", "date", "plane", "roi_idx", "roicat_id", "hcr_id", "coreg_matched", "coreg_max_iou",
           "coreg_undecided", "coreg_changed", "coreg_processed_asset"]].to_csv(lab / f"{mouse}_coreg.csv", index=False)
        A = ad.read_h5ad(RAW / hcr_asset / f"{mouse}_cellxgene_annotated.h5ad")
        ids = sorted({str(int(h)) for h in m["hcr_id"] if h >= 0})
        missing = [i for i in ids if i not in A.obs_names]
        if missing:   # such ROIs keep their hcr_id but get no label
            log(f"labels {mouse}: {len(missing)} mapped HCR ids absent from the AnnData: {missing}")
        sub = A[[i for i in ids if i in A.obs_names]]
        obs = sub.obs[["class", "subclass", "cluster", "cluster_id", "p_inhibitory", "total_counts", "n_genes"]].copy()
        obs.columns = ["hcr_" + c for c in obs.columns]
        genes = pd.DataFrame(np.asarray(sub.layers["normalized"]), index=sub.obs_names,
                             columns=["gene_" + g for g in sub.var["gene"].astype(str)])
        out = pd.concat([obs, genes], axis=1)
        out.index.name = "hcr_id"
        out.to_csv(lab / f"{mouse}_hcr.csv")
        frac_inh = (obs["hcr_class"] == "inhibitory").mean()
        log(f"labels {mouse}: {len(m)} mapping rows, {len(ids)} HCR cells, {frac_inh:.0%} of them inhibitory")


# --------------------------------------------------------------------------------------------- condense

def old_version_roi_counts(processed_asset: str, scratch: Path) -> dict[str, int]:
    """ROI count per plane in the processing version the mapping table was built from.

    The extraction QC metric lists one "ROI k invalid" option per ROI, so its length is the ROI count.
    """
    dst = scratch / "old_metrics"
    s3_sync(processed_asset, dst, "--exclude", "*", "--include", "*/extraction/*_extraction_metric.json")
    counts = {}
    for f in dst.glob("*/extraction/*_extraction_metric.json"):
        options = json.loads(f.read_text())["value"]["options"]
        counts[f.parent.parent.name] = sum(bool(re.fullmatch(r"ROI \d+ invalid", o)) for o in options)
    return counts


def condense_session(row: dict) -> str:
    """condensed/<sid>/: traces.npz (per plane: t, dff, events; running speed), rois.csv, stimulus.csv,
    trials.csv, epochs.csv, behavior_events.csv and meta.json."""
    import pynwb

    sid = row["session_id"]
    dest = OUT / "condensed" / sid
    if (dest / "meta.json").exists():
        return "skip"
    raw = RAW / row["asset"]
    tmp = OUT / "condensed" / f"{sid}.partial"
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    t0 = time.time()
    s3_sync(row["asset"], raw)
    nwb = pynwb.read_nwb(str(next(raw.glob("*.nwb.zarr"))))
    depths = json.loads(row["plane_depths"])
    planes = sorted(k for k in nwb.processing if re.fullmatch(r"VIS\w*_\d+", k))
    arrays, roi_tables, overflow, fps = {}, [], {}, {}
    for p in planes:
        mod = nwb.processing[p]
        dff_s = mod["dff_timeseries"]["dff_timeseries"]
        ev_s = mod["event_timeseries"]
        t = np.asarray(dff_s.timestamps[:], dtype=np.float64)
        if not np.array_equal(t, np.asarray(ev_s.timestamps[:], dtype=np.float64)):
            raise ValueError(f"{p}: dF/F and event timestamps differ")
        dff = np.asarray(dff_s.data[:], dtype=np.float32)
        ev = np.asarray(ev_s.data[:], dtype=np.float32)
        for name, x in (("dff", dff), ("events", ev)):
            x16 = x.astype(np.float16)
            overflow[f"{p}/{name}"] = int((np.isfinite(x) & ~np.isfinite(x16)).sum())
            arrays[f"{p}__{name}"] = x16
        arrays[f"{p}__t"] = t
        fps[p] = float(1.0 / np.median(np.diff(t)))
        rt = mod["image_segmentation"].plane_segmentations["roi_table"]
        df = rt.to_dataframe(exclude={"image_mask"}).reset_index(drop=True)
        if len(df) != dff.shape[1]:
            raise ValueError(f"{p}: {len(df)} ROIs in the table but {dff.shape[1]} traces")
        masks = np.asarray(rt["image_mask"][:], dtype=np.float32)
        tot = masks.sum(axis=(1, 2))
        df["centroid_y"] = masks.sum(axis=2) @ np.arange(masks.shape[1]) / tot
        df["centroid_x"] = masks.sum(axis=1) @ np.arange(masks.shape[2]) / tot
        df["npix"] = (masks > 0).sum(axis=(1, 2))
        df.insert(0, "roi_idx", np.arange(len(df)))
        df.insert(0, "plane", p)
        df.insert(2, "depth_um", depths.get(p, np.nan))
        roi_tables.append(df)
    if "running" in nwb.processing and "speed" in nwb.processing["running"].data_interfaces:
        sp = nwb.processing["running"]["speed"]
        arrays["running__t"] = np.asarray(sp.timestamps[:], dtype=np.float64)
        arrays["running__speed"] = np.asarray(sp.data[:], dtype=np.float32)
    np.savez_compressed(tmp / "traces.npz", **arrays)
    pd.concat(roi_tables).to_csv(tmp / "rois.csv", index=False)

    def table(name):
        return nwb.intervals[name].to_dataframe().drop(columns=["HED"], errors="ignore")

    table("stimulus_presentations").to_csv(tmp / "stimulus.csv")
    if "trials" in nwb.intervals:
        table("trials").to_csv(tmp / "trials.csv")
    iv = table("intervals")
    iv[iv["interval_type"] == "epoch"][["start_time", "stop_time", "label"]].to_csv(tmp / "epochs.csv", index=False)
    if nwb.events is not None and "events" in nwb.events:
        nwb.events["events"].to_dataframe().to_csv(tmp / "behavior_events.csv")

    # ROI counts of the processing version the ROI -> HCR mapping was built from, to verify the index join.
    old_counts, old_asset = {}, None
    coreg_file = OUT / "labels" / f"{row['subject_id']}_coreg.csv"
    if coreg_file.exists() and not row["date_is_ambiguous"]:
        cm = pd.read_csv(coreg_file)
        assets = cm.loc[cm["session_key"] == row["session_key"], "coreg_processed_asset"].unique()
        if len(assets) == 1:
            old_asset = assets[0]
            old_counts = old_version_roi_counts(old_asset, tmp)
            shutil.rmtree(tmp / "old_metrics", ignore_errors=True)

    meta = {k: row[k] for k in ("session_id", "asset", "subject_id", "acquisition_type", "session_start_time",
                                "date", "session_key", "date_is_ambiguous")}
    meta.update(planes=planes, plane_depths=depths, fps=fps,
                n_frames={p: int(arrays[f"{p}__t"].size) for p in planes},
                n_rois={p: int(arrays[f"{p}__dff"].shape[1]) for p in planes},
                float16_overflow=overflow, intervals=list(nwb.intervals.keys()),
                has_running="running__speed" in arrays,
                coreg_processed_asset=old_asset, coreg_version_roi_counts=old_counts)
    (tmp / "meta.json").write_text(json.dumps(meta, indent=1, default=str))
    shutil.rmtree(dest, ignore_errors=True)
    tmp.rename(dest)
    shutil.rmtree(raw, ignore_errors=True)
    return f"ok {time.time() - t0:.0f}s"


# -------------------------------------------------------------------------------------------- featurize

def window_means(t: np.ndarray, x: np.ndarray, onsets: np.ndarray, a: float, b: float) -> np.ndarray:
    """Mean of x (frames x cells) over frames with t in [onset + a, onset + b), per onset; NaN-aware.

    A window not entirely inside the recording, or holding no frame, gives NaN.
    """
    valid = np.isfinite(x)
    csum = np.zeros((x.shape[0] + 1, x.shape[1]))
    np.cumsum(np.where(valid, x, 0.0), axis=0, out=csum[1:])
    ccount = np.zeros((x.shape[0] + 1, x.shape[1]))
    np.cumsum(valid, axis=0, out=ccount[1:])
    i0 = np.searchsorted(t, onsets + a, side="left")
    i1 = np.searchsorted(t, onsets + b, side="left")
    n = ccount[i1] - ccount[i0]
    with np.errstate(invalid="ignore", divide="ignore"):
        out = (csum[i1] - csum[i0]) / n
    out[n == 0] = np.nan
    outside = (onsets + a < t[0]) | (onsets + b > t[-1])
    out[outside] = np.nan
    return out


def session_kind(acquisition_type: str, has_trials: bool) -> str:
    stage = re.match(r"(TRAINING_\d|OPHYS_\d|STAGE_\d)", acquisition_type)
    kind = KIND_BY_STAGE.get(stage.group(1)) if stage else None
    if kind is None:
        raise ValueError(f"unknown acquisition type {acquisition_type!r}")
    if kind.startswith("task") != has_trials:
        raise ValueError(f"{acquisition_type}: kind {kind} but trials table present = {has_trials}")
    return kind


def interval_mask(t: np.ndarray, intervals) -> np.ndarray:
    """Frames with t inside any of the half-open [start, stop) intervals."""
    mask = np.zeros(t.size, bool)
    for start, stop in intervals:
        mask |= (t >= start) & (t < stop)
    return mask


def epoch_intervals(epochs: pd.DataFrame, labels) -> list[tuple[float, float]]:
    sel = epochs[epochs["label"].isin(labels)]
    return list(zip(sel["start_time"], sel["stop_time"]))


def nan_t_stat(x: np.ndarray) -> np.ndarray:
    """Mean / standard error across rows, per column (NaN where fewer than 3 finite rows)."""
    n = np.isfinite(x).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        tstat = np.nanmean(x, axis=0) / (np.nanstd(x, axis=0, ddof=1) / np.sqrt(n))
    tstat[n < 3] = np.nan
    return tstat


def masked_mean(x: np.ndarray, rows: np.ndarray, min_rows: int = MIN_PRESENTATIONS) -> np.ndarray:
    """Per-column NaN-aware mean over the selected rows; NaN when fewer than min_rows are selected."""
    if rows.sum() < min_rows:
        return np.full(x.shape[1], np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(x[rows], axis=0)


def dprime(hit_rate: float, fa_rate: float, n_go: int, n_catch: int) -> float:
    from scipy.stats import norm

    if n_go == 0 or n_catch == 0:
        return np.nan
    h = np.clip(hit_rate, 1 / (2 * n_go), 1 - 1 / (2 * n_go))
    f = np.clip(fa_rate, 1 / (2 * n_catch), 1 - 1 / (2 * n_catch))
    return float(norm.ppf(h) - norm.ppf(f))


def trial_flags(trials: pd.DataFrame) -> pd.DataFrame:
    """Boolean outcome columns plus `engaged`, sorted by start time.

    Engagement: the earned-reward rate (hits, excluding auto-rewarded trials) over a centered window of
    ENGAGEMENT_TRIALS trials, divided by that window's duration, is at least ENGAGED_REWARDS_PER_MIN.
    The trial's own reward is left out, so engagement does not depend on that trial's outcome.
    Aborted trials stay in the window, since they take time.
    """
    tr = trials.sort_values("start_time").copy()
    for c in ("go", "catch", "hit", "miss", "false_alarm", "correct_reject", "aborted", "auto_rewarded"):
        tr[c] = as_bool(tr[c])
    earned = (tr["hit"] & ~tr["auto_rewarded"]).to_numpy(dtype=float)
    start, stop = tr["start_time"].to_numpy(), tr["stop_time"].to_numpy()
    half = ENGAGEMENT_TRIALS // 2
    cum = np.concatenate([[0.0], np.cumsum(earned)])
    idx = np.arange(len(tr))
    lo, hi = np.clip(idx - half, 0, len(tr) - 1), np.clip(idx + half, 0, len(tr) - 1)
    minutes = (stop[hi] - start[lo]) / 60.0
    with np.errstate(invalid="ignore", divide="ignore"):
        rate = (cum[hi + 1] - cum[lo] - earned) / minutes
    tr["reward_rate"] = rate
    tr["engaged"] = rate >= ENGAGED_REWARDS_PER_MIN
    return tr


def behavior_metrics(tr: pd.DataFrame, licks: pd.DataFrame | None) -> dict:
    """Hit and false-alarm rates and d' over scored trials (not aborted, not auto-rewarded), overall and engaged."""
    scored = ~tr["aborted"] & ~tr["auto_rewarded"]
    out = {"n_trials": len(tr), "n_aborted": int(tr["aborted"].sum()),
           "n_auto_rewarded": int(tr["auto_rewarded"].sum()),
           "n_rewards": int(tr["reward_time"].notna().sum()),
           "engaged_frac_time": float(((tr["stop_time"] - tr["start_time"]) * tr["engaged"]).sum()
                                      / (tr["stop_time"] - tr["start_time"]).sum())}
    for suffix, keep in (("", scored), ("_engaged", scored & tr["engaged"])):
        go, catch = keep & tr["go"], keep & tr["catch"]
        n_go, n_catch = int(go.sum()), int(catch.sum())
        hr = float(tr.loc[go, "hit"].mean()) if n_go else np.nan
        far = float(tr.loc[catch, "false_alarm"].mean()) if n_catch else np.nan
        responded = int((go & tr["hit"]).sum() + (catch & tr["false_alarm"]).sum())
        out.update({f"n_go{suffix}": n_go, f"n_catch{suffix}": n_catch,
                    f"n_hit{suffix}": int((go & tr["hit"]).sum()), f"n_miss{suffix}": int((go & tr["miss"]).sum()),
                    f"n_false_alarm{suffix}": int((catch & tr["false_alarm"]).sum()),
                    f"n_correct_reject{suffix}": int((catch & tr["correct_reject"]).sum()),
                    f"hit_rate{suffix}": hr, f"fa_rate{suffix}": far,
                    # No responses at all (e.g. no licking) leaves d' undefined; clipping would give a spurious value.
                    f"dprime{suffix}": dprime(hr, far, n_go, n_catch) if responded else np.nan})
    out["median_response_latency"] = float(tr.loc[scored & tr["go"] & tr["hit"], "response_latency"].median())
    if licks is not None:
        out["n_licks"] = int((licks["event_type"] == "lick").sum())
    return out


def image_tuning(evoked: np.ndarray, labels: np.ndarray, rows: np.ndarray):
    """Preferred image, lifetime sparseness (Vinje & Gallant 2000) and a one-way ANOVA p-value across images.

    Sparseness uses rectified mean responses and depends on the number of stimuli (4 gratings vs 8 images);
    it is noisy for unselective cells, so use it together with the ANOVA p-value.
    """
    from scipy.stats import f as f_dist

    names = [u for u in pd.unique(labels[rows]) if isinstance(u, str) and u != "omitted"]
    kept = [u for u in names if (rows & (labels == u)).sum() >= MIN_PER_IMAGE]
    C = evoked.shape[1]
    if len(kept) < 2:
        return np.full(C, None, dtype=object), np.full(C, np.nan), np.full(C, np.nan), len(kept)
    n_g, s_g, ss_g = [], [], []
    for u in kept:
        x = evoked[rows & (labels == u)]
        ok = np.isfinite(x)
        n_g.append(ok.sum(axis=0))
        s_g.append(np.where(ok, x, 0.0).sum(axis=0))
        ss_g.append(np.where(ok, x * x, 0.0).sum(axis=0))
    n_g, s_g, ss_g = np.vstack(n_g), np.vstack(s_g), np.vstack(ss_g)   # images x cells
    with np.errstate(invalid="ignore", divide="ignore"):
        M = s_g / n_g
        k, N = len(kept), n_g.sum(axis=0)
        grand = s_g.sum(axis=0) / N
        ss_between = (n_g * (M - grand) ** 2).sum(axis=0)
        ss_within = (ss_g - n_g * M ** 2).sum(axis=0)
        F = (ss_between / (k - 1)) / (ss_within / (N - k))
    p = f_dist.sf(F, k - 1, N - k)
    finite = np.isfinite(M).all(axis=0) & (n_g >= MIN_PER_IMAGE).all(axis=0)
    p[~finite] = np.nan
    pref = np.full(C, None, dtype=object)
    pref[finite] = np.array(kept, dtype=object)[np.argmax(M[:, finite], axis=0)]
    r = np.clip(M, 0, None)
    with np.errstate(invalid="ignore", divide="ignore"):
        sparse = (1 - r.mean(axis=0) ** 2 / (r ** 2).mean(axis=0)) / (1 - 1 / k)
    sparse[~finite | ((r ** 2).mean(axis=0) == 0)] = np.nan
    return pref, sparse, p, k


def join_labels(rois: pd.DataFrame, meta: dict) -> pd.DataFrame:
    """Attach ROICaT cell id and HCR labels by (plane, 0-based ROI index).

    A plane is joined only when its ROI count equals the count in the processing version the mapping was
    built from (status `roi_count_match`); anything unverified is left unjoined. `label_confident` also
    drops HCR cells claimed by more than one tracked cell in the mouse or by more than one ROI in the session.
    """
    mouse = meta["subject_id"]
    rois = rois.copy()
    rois["join_status"] = "no_mapping_for_mouse"
    cf, hf = OUT / "labels" / f"{mouse}_coreg.csv", OUT / "labels" / f"{mouse}_hcr.csv"
    if not cf.exists():
        return rois
    if meta["date_is_ambiguous"]:
        rois["join_status"] = "ambiguous_session_date"
        return rois
    cm_all = pd.read_csv(cf)
    cm = cm_all[cm_all["session_key"] == meta["session_key"]]
    if cm.empty:
        rois["join_status"] = "session_not_in_mapping"
        return rois
    asset = meta.get("coreg_processed_asset") or ""
    if not asset.startswith(meta["session_id"] + "_processed_"):
        rois["join_status"] = "coreg_asset_mismatch"
        return rois
    old = meta.get("coreg_version_roi_counts") or {}
    status = {}
    for p, n in meta["n_rois"].items():
        if p not in old:
            status[p] = "unverified_roi_count"
        elif old[p] == n:
            status[p] = "roi_count_match"
        else:
            status[p] = f"roi_count_mismatch_{old[p]}_vs_{n}"
    rois["join_status"] = rois["plane"].map(status)
    if cm.duplicated(["plane", "roi_idx"]).any():
        raise ValueError(f"{meta['session_id']}: duplicate (plane, roi_idx) rows in the mapping")
    tracks_per_hcr = cm_all[cm_all["hcr_id"] >= 0].groupby("hcr_id")["roicat_id"].nunique()
    cm = cm.drop(columns=["session_key", "date", "coreg_processed_asset"])
    out = rois.merge(cm, on=["plane", "roi_idx"], how="left")
    if len(out) != len(rois) or not (out["roi_idx"].to_numpy() == rois["roi_idx"].to_numpy()).all():
        raise ValueError("label merge changed the ROI rows")
    bad = out["join_status"] != "roi_count_match"
    out.loc[bad, cm.columns.drop(["plane", "roi_idx"])] = np.nan
    out["in_mapping"] = out["roicat_id"].notna()
    out["cell_uid"] = np.where(out["in_mapping"], mouse + "_" + out["roicat_id"].astype(str), None)
    hcr = pd.read_csv(hf, index_col="hcr_id")
    hcr.index = hcr.index.astype(int)
    ids = out["hcr_id"].where(out["hcr_id"] >= 0).fillna(-1).astype(int)   # -1 is never an HCR id
    labels = hcr.reindex(ids.to_numpy())
    labels.index = out.index
    out = pd.concat([out, labels], axis=1)
    out["has_label"] = out["hcr_class"].notna()
    out["hcr_multi_track"] = ids.map(tracks_per_hcr).fillna(0).to_numpy() > 1
    out["hcr_multi_roi"] = (ids >= 0) & ids.duplicated(keep=False)
    out["label_confident"] = out["has_label"] & ~out["hcr_multi_track"] & ~out["hcr_multi_roi"]
    return out


def featurize_session(sid: str) -> str:
    """features/<sid>_cells.csv (one row per ROI: position, labels, summary features) and <sid>_session.json."""
    src = OUT / "condensed" / sid
    dest = OUT / "features"
    if (dest / f"{sid}_session.json").exists():
        return "skip"
    meta = json.loads((src / "meta.json").read_text())
    tr = np.load(src / "traces.npz")
    rois = pd.read_csv(src / "rois.csv")
    stim = pd.read_csv(src / "stimulus.csv", index_col=0).sort_values("start_time")
    trials = trial_flags(pd.read_csv(src / "trials.csv", index_col=0)) if (src / "trials.csv").exists() else None
    epochs = pd.read_csv(src / "epochs.csv")
    licks = pd.read_csv(src / "behavior_events.csv") if (src / "behavior_events.csv").exists() else None
    kind = session_kind(meta["acquisition_type"], trials is not None)
    planes = meta["planes"]
    if list(rois["plane"].unique()) != planes:
        raise ValueError("plane order in rois.csv differs from meta")

    # The task span comes from the trials table: TRAINING_0 labels its whole recording "spontaneous".
    if trials is not None:
        task_iv = [(float(trials["start_time"].min()), float(trials["stop_time"].max()))]
    else:
        task_iv = epoch_intervals(epochs, [lab for lab in epochs["label"].unique() if lab != "spontaneous"])
    spont_iv = epoch_intervals(epochs, ["spontaneous"])

    run_t = tr["running__t"] if meta["has_running"] else None
    run_v = tr["running__speed"].astype(np.float64) if meta["has_running"] else None
    win = WINDOWS.get(kind)
    onsets = stim["start_time"].to_numpy(dtype=np.float64)
    P = len(stim)
    omitted = as_bool(stim["omitted"]) if "omitted" in stim else np.zeros(P, bool)

    feats, R_blocks, B_blocks, EV_blocks, OM_blocks = [], [], [], [], []
    spont_s = {}
    for p in planes:
        t = tr[f"{p}__t"]
        dff = tr[f"{p}__dff"].astype(np.float32)
        ev = tr[f"{p}__events"].astype(np.float32)
        if t.size != dff.shape[0]:   # the frames cannot be placed in time; do not guess an alignment
            raise ValueError(f"{p}: {t.size} timestamps but {dff.shape[0]} frames; session excluded")
        task = interval_mask(t, task_iv)
        spont = interval_mask(t, spont_iv) & ~task
        spont_s[p] = float(spont.sum() / meta["fps"][p])
        active = ev > EVENT_MIN
        f = pd.DataFrame(index=range(dff.shape[1]))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            f["task_dff_mean"] = np.nanmean(dff[task], axis=0) if task.any() else np.nan
            f["task_event_mean"] = np.nanmean(ev[task], axis=0) if task.any() else np.nan
            f["task_active_frac"] = active[task].mean(axis=0) if task.any() else np.nan
            ok_spont = spont_s[p] >= MIN_SPONT_S
            f["spont_dff_mean"] = np.nanmean(dff[spont], axis=0) if ok_spont else np.nan
            f["spont_event_mean"] = np.nanmean(ev[spont], axis=0) if ok_spont else np.nan
            f["spont_active_frac"] = active[spont].mean(axis=0) if ok_spont else np.nan
            f["dff_p99"] = np.nanpercentile(dff, 99, axis=0)
        if run_t is not None:
            v = np.interp(t, run_t, run_v)
            vz = v - v.mean()
            dz = dff - np.nanmean(dff, axis=0)
            dz = np.where(np.isfinite(dz), dz, 0.0)
            with np.errstate(invalid="ignore", divide="ignore"):
                f["run_corr"] = (vz @ dz) / (np.sqrt((vz ** 2).sum()) * np.sqrt((dz ** 2).sum(axis=0)))
        else:
            f["run_corr"] = np.nan
        feats.append(f)
        if win is not None:
            R_blocks.append(window_means(t, dff, onsets, *win["response"]))
            B_blocks.append(window_means(t, dff, onsets, *win["baseline"]))
            EV_blocks.append(window_means(t, ev, onsets, *win["response"]))
            if "omission" in win:
                OM_blocks.append(window_means(t, dff, onsets[omitted], *win["omission"]))

    cells = pd.concat([rois.reset_index(drop=True), pd.concat(feats, ignore_index=True)], axis=1)
    roi_uid = sid + "_" + cells["plane"] + "_" + cells["roi_idx"].map("{:04d}".format)
    session = {k: meta[k] for k in ("session_id", "subject_id", "acquisition_type", "session_start_time",
                                    "date", "session_key")}
    session.update(kind=kind, windows=win, n_rois=len(cells), n_soma=int(cells["is_soma"].sum()),
                   task_duration_s=float(sum(b - a for a, b in task_iv)),
                   spont_duration_s=float(np.median(list(spont_s.values()))),
                   float16_overflow=int(sum(meta["float16_overflow"].values())))
    if run_t is not None:
        run_task = interval_mask(run_t, task_iv)
        session["mean_running_speed"] = float(run_v[run_task].mean()) if run_task.any() else np.nan

    response_cols = ["change_resp", "change_resp_t", "prechange_resp", "change_minus_prechange", "repeat_resp",
                     "omission_resp", "change_resp_engaged", "change_resp_disengaged", "hit_change_resp",
                     "miss_change_resp", "pref_image", "image_sparseness", "image_anova_p", "change_event_resp",
                     "stim_resp", "stim_resp_t"]
    for c in response_cols:
        cells[c] = np.nan
    if win is not None:
        R, B, EV = np.hstack(R_blocks), np.hstack(B_blocks), np.hstack(EV_blocks)
        E = R - B
        if kind.startswith("task"):
            is_change = as_bool(stim["is_change"])
            outcome = trials.reindex(stim["trials_id"].to_numpy())   # presentations outside a trial get NaN rows
            auto = as_bool(outcome["auto_rewarded"])
            engaged = as_bool(outcome["engaged"])
            # Auto-rewarded changes carry a free reward ~0.1 s after the change, so they are left out.
            change = is_change & ~omitted & ~auto
            pre = np.zeros(P, bool)
            ci = np.flatnonzero(change) - 1
            ci = ci[ci >= 0]
            pre[ci[~omitted[ci] & ~is_change[ci]]] = True
            repeat = ~is_change & ~omitted
            hit = change & as_bool(outcome["hit"]) & engaged
            miss = change & as_bool(outcome["miss"]) & engaged
            cells["change_resp"] = masked_mean(E, change)
            if change.sum() >= MIN_PRESENTATIONS:
                cells["change_resp_t"] = nan_t_stat(E[change])
            cells["prechange_resp"] = masked_mean(E, pre)
            cells["change_minus_prechange"] = cells["change_resp"] - cells["prechange_resp"]
            cells["repeat_resp"] = masked_mean(E, repeat)
            cells["change_resp_engaged"] = masked_mean(E, change & engaged)
            cells["change_resp_disengaged"] = masked_mean(E, change & ~engaged)
            cells["hit_change_resp"] = masked_mean(E, hit)
            cells["miss_change_resp"] = masked_mean(E, miss)
            cells["change_event_resp"] = masked_mean(EV, change)
            if OM_blocks and omitted.any():
                OM = np.hstack(OM_blocks)
                cells["omission_resp"] = masked_mean(OM - B[omitted], np.ones(len(OM), bool))
            pref, sparse, anova_p, n_images = image_tuning(E, stim["image_name"].to_numpy(dtype=object), repeat)
            cells["pref_image"], cells["image_sparseness"], cells["image_anova_p"] = pref, sparse, anova_p
            session.update(n_change=int(change.sum()), n_auto_rewarded_change=int((is_change & auto).sum()),
                           n_prechange=int(pre.sum()), n_omitted=int(omitted.sum()), n_repeat=int(repeat.sum()),
                           n_change_engaged=int((change & engaged).sum()),
                           n_change_disengaged=int((change & ~engaged).sum()),
                           n_hit_change=int(hit.sum()), n_miss_change=int(miss.sum()), n_tuning_images=n_images)
            session.update(behavior_metrics(trials, licks))
        else:
            cells["stim_resp"] = masked_mean(E, np.ones(P, bool))
            cells["stim_resp_t"] = nan_t_stat(E)
            session.update(n_presentations=P)

    cells = join_labels(cells, meta)
    cells.insert(0, "session_id", sid)
    cells.insert(1, "roi_uid", roi_uid)
    labeled = cells["has_label"] if "has_label" in cells else pd.Series(False, index=cells.index)
    session.update(n_in_mapping=int(cells["in_mapping"].sum()) if "in_mapping" in cells else 0,
                   n_labeled=int(labeled.sum()),
                   n_label_confident=int(cells["label_confident"].sum()) if "label_confident" in cells else 0,
                   join_status=cells.groupby("plane")["join_status"].first().to_dict())
    if session["n_labeled"]:
        session["labeled_frac_inhibitory"] = float((cells.loc[labeled, "hcr_class"] == "inhibitory").mean())
    cells.to_csv(dest / f"{sid}_cells.csv", index=False)
    (dest / f"{sid}_session.json").write_text(json.dumps(session, indent=1, default=float))
    return f"ok {kind} {len(cells)} cells, {session['n_labeled']} labeled"


# --------------------------------------------------------------------------------------------- assemble

STAGE_GROUPS = ["gratings_training", "imagesA_early", "imagesA_late", "familiar_A", "novel_B_first",
                "novel_B_repeat", "passive_movies", "passive_gratings"]
TYPED_FEATURES = ["change_resp", "change_resp_t", "prechange_resp", "repeat_resp", "omission_resp",
                  "change_resp_engaged", "change_resp_disengaged", "hit_change_resp", "miss_change_resp",
                  "change_event_resp", "image_sparseness", "image_selective", "stim_resp", "stim_resp_t",
                  "task_dff_mean", "task_event_mean", "task_active_frac", "spont_dff_mean", "spont_event_mean",
                  "spont_active_frac", "run_corr"]
POSITION_REJECT_PX = 20.0     # ~16 um; after removing day-to-day shifts, 99.9% of tracked rows sit within ~18 px
PLANE_REJECT_FRAC = 0.10      # a plane with this share of misplaced rows has a shifted ROI index; drop its join


def stage_group(stage: str, image_set_exposure: float) -> str | None:
    """Curriculum stage group: gratings, learning images A (early: TRAINING_3; late: TRAINING_4-5, after
    the learning criterion), familiar A (OPHYS_1), first / later new set B, passive sessions."""
    if stage in ("TRAINING_0", "TRAINING_1", "TRAINING_2"):
        return "gratings_training"
    if stage == "TRAINING_3":
        return "imagesA_early"
    if stage in ("TRAINING_4", "TRAINING_5"):
        return "imagesA_late"
    if stage == "OPHYS_1":
        return "familiar_A"
    if stage in ("OPHYS_4", "OPHYS_6"):
        return "novel_B_first" if image_set_exposure == 1 else "novel_B_repeat"
    return {"STAGE_0": "passive_movies", "STAGE_1": "passive_gratings"}.get(stage)


def learning_schedule() -> pd.DataFrame:
    """Position of every manifest session in its mouse's curriculum (not only the featurized ones)."""
    man = load_manifest()
    man["start"] = pd.to_datetime(man["session_start_time"], utc=True)
    man = man.sort_values(["subject_id", "start"]).reset_index(drop=True)
    man["session_index"] = man.groupby("subject_id").cumcount() + 1
    first = man.groupby("subject_id")["start"].transform("min")
    man["days_from_first"] = (man["start"] - first).dt.total_seconds() / 86400
    acq = man["acquisition_type"]
    man["stage"] = acq.str.extract(r"^(TRAINING_\d|OPHYS_\d|STAGE_\d)")[0]
    man["image_set"] = acq.str.extract(r"_images_([AB])")[0]
    man.loc[acq.str.contains("gratings") & man["image_set"].isna() & man["stage"].str.startswith("TRAINING"),
            "image_set"] = "gratings"
    has_set = man["image_set"].notna()
    man["image_set_exposure"] = np.nan
    man.loc[has_set, "image_set_exposure"] = man[has_set].groupby(["subject_id", "image_set"]).cumcount() + 1
    man["stage_group"] = [stage_group(s, e) for s, e in zip(man["stage"], man["image_set_exposure"])]
    # Training sessions run after a mouse's first OPHYS session are retraining, not learning.
    first_ophys = man[man["stage"].str.startswith("OPHYS", na=False)].groupby("subject_id")["start"].min()
    retrain = man["stage"].str.startswith("TRAINING", na=False) & (man["start"] > man["subject_id"].map(first_ophys))
    man.loc[retrain, "stage_group"] = "imagesA_retraining"
    return man[["session_id", "session_index", "days_from_first", "stage", "stage_group", "image_set",
                "image_set_exposure"]]


def track_residuals(cs: pd.DataFrame) -> pd.Series:
    """Leave-one-session-out position residual (pixels) of each tracked row; NaN for cells in < 3 sessions.

    Centroid = cell position + session-plane shift (the field of view moves a little between days), fit
    by alternating medians until stable. Each row is compared with its cell's position estimated from the
    cell's other sessions, so a large residual means the ROI is not where that tracked cell sits.
    """
    d = cs.loc[cs["cell_uid"].notna(), ["cell_uid", "session_id", "plane", "centroid_x", "centroid_y"]]
    sp = d["session_id"] + "|" + d["plane"]
    adjusted = []
    for ax in ("centroid_x", "centroid_y"):
        shift = pd.Series(0.0, index=d.index)
        for _ in range(20):
            cell = (d[ax] - shift).groupby(d["cell_uid"]).transform("median")
            new = (d[ax] - cell).groupby(sp).transform("median")
            converged = (new - shift).abs().max() < 1e-3
            shift = new
            if converged:
                break
        adjusted.append((d[ax] - shift).to_numpy())
    pos = np.column_stack(adjusted)
    res = np.full(len(d), np.nan)
    for idx in d.groupby("cell_uid").indices.values():
        if len(idx) < 3:
            continue
        for k, i in enumerate(idx):
            res[i] = np.hypot(*(pos[i] - np.median(np.delete(pos[idx], k, axis=0), axis=0)))
    return pd.Series(res, index=d.index).reindex(cs.index)


def reject_misplaced(cs: pd.DataFrame) -> pd.DataFrame:
    """Undo the label join where a tracked ROI is not at its cell's position.

    The ROI-count check cannot see a re-segmentation that inserts one ROI and drops another, which shifts
    a run of ROI indices by one. Such planes show many misplaced rows and are dropped whole; elsewhere a
    single misplaced row is dropped on its own.
    """
    res = track_residuals(cs)
    sp = cs["session_id"] + "|" + cs["plane"]
    bad = res > POSITION_REJECT_PX
    frac = bad.groupby(sp).sum() / res.notna().groupby(sp).sum().replace(0, np.nan)
    bad_planes = set(frac[frac >= PLANE_REJECT_FRAC].index)
    in_bad_plane = sp.isin(bad_planes) & cs["cell_uid"].notna()
    reject = in_bad_plane | bad
    cs = cs.copy()
    cs.loc[reject, "join_status"] = np.where(in_bad_plane[reject], "position_mismatch_plane", "position_mismatch_row")
    label_cols = [c for c in cs.columns if c.startswith(("hcr_", "gene_", "coreg_"))] + ["roicat_id", "cell_uid"]
    cs.loc[reject, label_cols] = np.nan
    for c in ("in_mapping", "has_label", "label_confident", "hcr_multi_track", "hcr_multi_roi"):
        cs.loc[reject, c] = False
    log(f"position check: dropped the join for {len(bad_planes)} planes ({int(in_bad_plane.sum())} rows) "
        f"and {int((reject & ~in_bad_plane).sum())} other rows")
    return cs


def typed_cells_table(cs: pd.DataFrame, cells: pd.DataFrame) -> pd.DataFrame:
    """One row per tracked inhibitory cell whose HCR label is confident in every session, with each
    feature averaged over the cell's sessions within each stage group (`<feature>__<group>`)."""
    typed = cells[(cells["frac_sessions_label_confident"] == 1) & (cells["hcr_class"] == "inhibitory")]
    rows = cs[cs["cell_uid"].isin(typed.index)]
    wide = rows.pivot_table(index="cell_uid", columns="stage_group", values=TYPED_FEATURES, aggfunc="mean")
    wide = wide.reindex(columns=pd.MultiIndex.from_product([TYPED_FEATURES, STAGE_GROUPS]))
    wide.columns = [f"{f}__{g}" for f, g in wide.columns]
    wide = wide.dropna(axis=1, how="all")
    counts = rows.groupby(["cell_uid", "stage_group"])["session_id"].nunique().unstack(fill_value=0)
    counts = counts.reindex(index=typed.index, columns=STAGE_GROUPS, fill_value=0).add_prefix("n_sessions__")
    info = ["subject_id", "plane", "depth_um", "roicat_id", "hcr_id", "n_sessions", "track_scatter_px",
            "hcr_subclass", "hcr_cluster", "hcr_cluster_id", "hcr_p_inhibitory", "hcr_total_counts", "hcr_n_genes"]
    genes = sorted(c for c in cells.columns if c.startswith("gene_"))
    out = typed[info + genes].join(counts).join(wide).reset_index()
    return out.sort_values(["subject_id", "hcr_subclass", "cell_uid"]).reset_index(drop=True)


def assemble() -> None:
    """sessions.csv (one row per session), cell_sessions.csv (one row per ROI per session), cells.csv (one row
    per labeled tracked cell) and typed_cells.csv (confidently typed inhibitory cells, the analysis set)."""
    feat = OUT / "features"
    sessions = pd.DataFrame([json.loads(f.read_text()) for f in sorted(feat.glob("*_session.json"))])
    for col in ("join_status", "windows"):
        sessions[col] = sessions[col].map(json.dumps)
    sessions["subject_id"] = sessions["subject_id"].astype(str)
    schedule = learning_schedule()
    missing = sorted(set(schedule["session_id"]) - set(sessions["session_id"]))
    if missing:
        log(f"assemble: {len(missing)} manifest sessions have no features: {missing}")
    sessions = sessions.merge(schedule, on="session_id", how="left")
    sessions = sessions.sort_values(["subject_id", "session_index"]).reset_index(drop=True)
    sessions.to_csv(OUT / "sessions.csv", index=False)

    keep = ["session_id", "session_index", "days_from_first", "stage", "stage_group", "acquisition_type", "kind",
            "image_set", "image_set_exposure", "hit_rate", "fa_rate", "dprime", "hit_rate_engaged",
            "fa_rate_engaged", "dprime_engaged", "engaged_frac_time", "mean_running_speed"]
    keep = [c for c in keep if c in sessions]
    cs = pd.concat([pd.read_csv(f, dtype={"hcr_cluster": str}) for f in sorted(feat.glob("*_cells.csv"))],
                   ignore_index=True)
    cs = cs.merge(sessions[keep + ["subject_id"]], on="session_id", how="left")
    cs.insert(1, "subject_id", cs.pop("subject_id"))
    cs = reject_misplaced(cs)
    cs["track_residual_px"] = track_residuals(cs)
    cs["image_selective"] = np.where(cs["image_anova_p"].notna(), (cs["image_anova_p"] < 0.01).astype(float), np.nan)
    cs.to_csv(OUT / "cell_sessions.csv", index=False)

    lab = cs[cs["has_label"].astype("boolean").fillna(False)]
    label_cols = [c for c in cs.columns
                  if c.startswith(("hcr_", "gene_")) and c not in ("hcr_multi_roi", "hcr_id")]
    cells = lab.groupby("cell_uid").agg(
        subject_id=("subject_id", "first"), plane=("plane", "first"), depth_um=("depth_um", "median"),
        roicat_id=("roicat_id", "first"), hcr_id=("hcr_id", "first"), n_sessions=("session_id", "nunique"),
        frac_sessions_label_confident=("label_confident", "mean"),
        track_scatter_px=("track_residual_px", "median"),
        **{c: (c, "first") for c in label_cols})
    cells.to_csv(OUT / "cells.csv")
    typed = typed_cells_table(cs, cells)
    typed.to_csv(OUT / "typed_cells.csv", index=False)
    log(f"assemble: {len(sessions)} sessions, {len(cs)} cell-session rows, {len(cells)} typed tracked cells, "
        f"{len(typed)} confidently typed inhibitory cells")


# ---------------------------------------------------------------------------------------------- flashes

def count_in(times: np.ndarray, onsets: np.ndarray, a: float, b: float) -> np.ndarray:
    return np.searchsorted(times, onsets + b) - np.searchsorted(times, onsets + a)


def since_last(times: np.ndarray, onsets: np.ndarray) -> np.ndarray:
    """Seconds from the last event strictly before each onset (NaN if none)."""
    if len(times) == 0:
        return np.full(len(onsets), np.nan)
    i = np.searchsorted(times, onsets) - 1
    return np.where(i >= 0, onsets - times[np.clip(i, 0, None)], np.nan)


def slot_table(sid: str, src: Path) -> pd.DataFrame:
    """One row per image slot of the change-detection epoch: image, change or omission, position in the
    trial, trial outcome and engagement, licks, rewards and mean running speed in the slot."""
    stim = pd.read_csv(src / "stimulus.csv", index_col=0).sort_values("start_time")
    stim = stim[stim["epoch_name"] == "change_detection"].reset_index(drop=True)
    on = stim["start_time"].to_numpy(float)
    is_change, omitted = as_bool(stim["is_change"]), as_bool(stim["omitted"])
    idx = np.arange(len(stim))
    last_change = np.maximum.accumulate(np.where(is_change, idx, -1))
    trial = stim["trials_id"].where(stim["trials_id"] >= 0)          # -1 marks slots between trials
    ev = pd.read_csv(src / "behavior_events.csv")
    licks = np.sort(ev.loc[ev["event_type"] == "lick", "timestamp"].to_numpy(float))
    rewards = np.sort(ev.loc[ev["event_type"] == "reward", "timestamp"].to_numpy(float))
    t = pd.DataFrame({
        "session_id": sid, "slot": idx, "start_time": on,
        "time_in_session": on - on[0], "gap_before": np.r_[np.nan, np.diff(on)],
        "image_name": stim["image_name"], "is_change": is_change, "omitted": omitted,
        "trials_id": trial, "trial_slot": trial.groupby(trial).cumcount().where(trial.notna()),
        "slots_since_change": np.where(last_change >= 0, idx - last_change, np.nan),
        "n_licks": count_in(licks, on, 0.0, CYCLE), "since_lick": since_last(licks, on),
        "reward": count_in(rewards, on, 0.0, CYCLE) > 0, "since_reward": since_last(rewards, on),
    })
    trials = trial_flags(pd.read_csv(src / "trials.csv"))
    trials = trials[["id", *OUTCOMES, "reward_rate"]].rename(columns={"id": "trials_id"})
    trials["trials_id"] = trials["trials_id"].astype(float)          # slot trials_id is float (NaN between trials)
    trials.columns = ["trials_id"] + [f"trial_{c}" for c in trials.columns[1:]]
    t = t.merge(trials, on="trials_id", how="left", validate="many_to_one")
    tr = np.load(src / "traces.npz")
    if "running__t" in tr:
        run = Binner(tr["running__t"], tr["running__speed"].astype(np.float64)[:, None])
        t["run_speed"] = run(on, 0.0, CYCLE)[:, 0]
    else:
        t["run_speed"] = np.nan
    return t


def session_arrays(sid: str, src: Path, g: pd.DataFrame, onsets: np.ndarray, kind: str = "dff") -> np.ndarray:
    """float16 [slot, neuron, bin]: each neuron's mean trace in the six 0.125 s bins of every slot, neurons in
    g's row order; kind is "dff" or "events" (deconvolved)."""
    tr = np.load(src / "traces.npz")
    out = np.full((len(onsets), len(g), NBINS), np.nan, np.float16)
    plane = g["roi_uid"].str[len(sid) + 1:].str.rsplit("_", n=1).str[0].to_numpy()
    col = g["roi_uid"].str.rsplit("_", n=1).str[1].astype(int).to_numpy()
    for p in np.unique(plane):
        sel = plane == p
        binner = Binner(tr[f"{p}__t"], tr[f"{p}__{kind}"][:, col[sel]].astype(np.float64))
        for b in range(NBINS):
            out[:, sel, b] = binner(onsets, b * STEP, (b + 1) * STEP).astype(np.float16)
    return out


def population(arr: np.ndarray, subclass: np.ndarray, gap_before: np.ndarray) -> dict:
    """Per cell type: the mean over its neurons in each bin (`<sub>_b0..b5`), the previous slot's last bin
    (`<sub>_pre`, NaN after a gap) and the neuron count (`<sub>_n`)."""
    contiguous = np.abs(gap_before - CYCLE) < 0.05
    pop = {}
    for sub in FLASH_SUBCLASSES:
        sel = subclass == sub
        pop[f"{sub}_n"] = int(sel.sum())
        m = np.nanmean(arr[:, sel, :].astype(np.float32), axis=1) if sel.any() else np.full((len(arr), NBINS), np.nan)
        for b in range(NBINS):
            pop[f"{sub}_b{b}"] = m[:, b]
        pop[f"{sub}_pre"] = np.where(contiguous, np.r_[np.nan, m[:-1, NBINS - 1]], np.nan)
    return pop


def build_flashes() -> None:
    """flashes/: flashes.csv, neurons.csv, population.csv (flashes.csv plus the dF/F population columns),
    population_events.csv (session_id, slot and the event population columns) and arrays/<sid>.npy."""
    warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)   # slots outside the imaged range
    out = OUT / "flashes"
    (out / "arrays").mkdir(parents=True, exist_ok=True)
    typed = pd.read_csv(OUT / "typed_cells.csv", dtype={"subject_id": str})
    cs = pd.read_csv(OUT / "cell_sessions.csv", low_memory=False,
                     usecols=["session_id", "roi_uid", "cell_uid", "stage_group", "subject_id"],
                     dtype={"subject_id": str, "cell_uid": str})
    cs = cs[cs["cell_uid"].isin(typed["cell_uid"]) & cs["stage_group"].isin(STAGES)]
    cs = cs.merge(typed[["cell_uid", "hcr_subclass"]], on="cell_uid", how="left", validate="many_to_one")
    slots, neurons, pops, events = [], [], [], []
    for sid, g in cs.groupby("session_id"):
        g = g.sort_values("roi_uid").reset_index(drop=True)
        src = OUT / "condensed" / sid
        t = slot_table(sid, src).assign(subject_id=g["subject_id"].iloc[0], stage_group=g["stage_group"].iloc[0])
        onsets, gap, sub = t["start_time"].to_numpy(float), t["gap_before"].to_numpy(float), g["hcr_subclass"].to_numpy()
        arr = session_arrays(sid, src, g, onsets, kind="dff")
        np.save(out / "arrays" / f"{sid}.npy", arr)
        pops.append(pd.DataFrame(population(arr, sub, gap), index=t.index))
        ev = session_arrays(sid, src, g, onsets, kind="events")
        events.append(pd.DataFrame({"session_id": sid, "slot": t["slot"].to_numpy(), **population(ev, sub, gap)}))
        neurons.append(g[["session_id", "cell_uid", "roi_uid", "hcr_subclass"]].assign(neuron=np.arange(len(g))))
        slots.append(t)
        log(f"flashes {sid}: {arr.shape[0]} slots, {arr.shape[1]} typed neurons")
    flashes = pd.concat(slots, ignore_index=True)
    lead = ["session_id", "subject_id", "stage_group"]
    flashes = flashes[lead + [c for c in flashes.columns if c not in lead]]
    flashes.to_csv(out / "flashes.csv", index=False)
    pd.concat(neurons, ignore_index=True).to_csv(out / "neurons.csv", index=False)
    pd.concat([flashes, pd.concat(pops, ignore_index=True)], axis=1).to_csv(out / "population.csv", index=False)
    pd.concat(events, ignore_index=True).to_csv(out / "population_events.csv", index=False)


# ------------------------------------------------------------------------------------------------- main

def _run(args):
    fn, item = args
    name = item["session_id"] if isinstance(item, dict) else item
    try:
        return name, fn(item)
    except Exception:
        err = OUT / "errors"
        err.mkdir(parents=True, exist_ok=True)
        (err / f"{fn.__name__}_{name}.txt").write_text(traceback.format_exc())
        return name, "ERROR " + traceback.format_exc().strip().splitlines()[-1]


def run_parallel(fn, items, workers: int) -> None:
    done = 0
    with Pool(workers) as pool:
        for name, status in pool.imap_unordered(_run, [(fn, it) for it in items]):
            done += 1
            log(f"[{done}/{len(items)}] {fn.__name__} {name}: {status}")


def run_step(step: str, workers: int, sessions: list[str] | None) -> None:
    log(f"step {step} -> {OUT}")
    if step == "manifest":
        build_manifest()
    elif step == "labels":
        build_labels()
    elif step == "assemble":
        assemble()
    elif step == "flashes":
        build_flashes()
    else:
        man = load_manifest()
        if sessions:
            man = man[man["session_id"].isin(sessions)]
        if step == "condense":
            run_parallel(condense_session, man.to_dict("records"), workers)
        else:
            (OUT / "features").mkdir(exist_ok=True)
            ids = [s for s in man["session_id"] if (OUT / "condensed" / s / "meta.json").exists()]
            run_parallel(featurize_session, ids, workers)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["all", *STEPS])
    ap.add_argument("--workers", type=int, default=4, help="parallel sessions for condense and featurize")
    ap.add_argument("--sessions", nargs="*", help="only these session ids (condense, featurize)")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    for step in STEPS if a.step == "all" else [a.step]:
        run_step(step, a.workers, a.sessions)


if __name__ == "__main__":
    main()
