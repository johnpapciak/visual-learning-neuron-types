"""Shared helpers for Task 4 (plasticity of inhibitory neurons).

Step 1 building block: for every image session (TRAINING_3 onward) stream the
deconvolved event traces, stimulus table, trials table and running speed from the
public Allen S3 bucket, then save per session:

* per-subclass population-average event traces on a common time grid, plus running
  speed on that grid (continuous; used for VIP-SST correlations),
* population traces aligned to every stimulus presentation (images, changes, omissions),
* per-neuron, per-presentation responses: mean events in [0, 0.5) s (response) and in
  [-0.25, 0) s (pre-stimulus, used for anticipatory ramps),
* the stimulus table with trial outcome columns.

Neuron identity is (mouse, hcr_id); duplicate ROIs of one HCR cell are averaged, as in
results/neuron_features.csv. Only typed inhibitory neurons (Pvalb, Sst, Vip, Lamp5) are used.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
T4 = REPO / "task4_oe"
DATA = T4 / "data"
SESS_DIR = DATA / "sessions"
FIGS = T4 / "figures"
CATALOG_JSON = REPO / "allen_visual_learning_data" / "metadata" / "visual_learning_docdb_records.json"
FEATURES_CSV = REPO / "results" / "neuron_features.csv"

SUBCLASSES = ["Pvalb", "Sst", "Vip", "Lamp5"]
RESP_WIN = (0.0, 0.5)      # response window (s), events, no baseline subtraction
PRE_WIN = (-0.25, 0.0)     # pre-stimulus window (s): late grey period before a flash
ALIGN_HALF = 16            # aligned windows span +-16 grid samples (~ +-1.5 s)
MIN_SST = 5                # min SST cells for an SST population average to be used
IMAGE_SESSION_RE = r"^(TRAINING_[345]|OPHYS_[146])"

CONDITION_ORDER = ["T3_A", "T4_A", "T5_A", "OPHYS1_A_familiar",
                   "OPHYS4_B_novel", "OPHYS4_B_second", "OPHYS6_B_repeat"]


# ----------------------------------------------------------------------------- tables
def condition_label(session_type: str, prior_b: float) -> str:
    if session_type.startswith("TRAINING_3"):
        return "T3_A"
    if session_type.startswith("TRAINING_4"):
        return "T4_A"
    if session_type.startswith("TRAINING_5"):
        return "T5_A"
    if session_type.startswith("OPHYS_1"):
        return "OPHYS1_A_familiar"
    if session_type.startswith("OPHYS_4"):
        return "OPHYS4_B_novel" if prior_b == 0 else "OPHYS4_B_second"
    if session_type.startswith("OPHYS_6"):
        return "OPHYS6_B_repeat"
    raise ValueError(session_type)


def load_features() -> pd.DataFrame:
    return pd.read_csv(FEATURES_CSV, low_memory=False)


def image_sessions(features: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per image session in neuron_features.csv, with the S3 asset name."""
    d = load_features() if features is None else features
    img = d[d.session_type.str.match(IMAGE_SESSION_RE)]
    s = (img.drop_duplicates("session_id")
         [["mouse_id", "session_id", "session_date", "session_type", "learning_stage",
           "image_set", "prior_image_set_sessions"]]
         .sort_values(["mouse_id", "session_date", "session_id"]).reset_index(drop=True))
    s["condition"] = [condition_label(t, p) for t, p in zip(s.session_type, s.prior_image_set_sessions)]
    s["session_index"] = s.groupby("mouse_id").cumcount()
    assets = processed_assets()
    s["assets"] = s.session_id.map(assets)
    s["asset"] = s.assets.map(lambda a: a[-1] if isinstance(a, list) and a else None)
    return s


def processed_assets() -> dict[str, list[str]]:
    """session_id -> processed asset names (sorted by processing stamp, latest last)."""
    recs = json.loads(CATALOG_JSON.read_text())
    pat = re.compile(r"^(multiplane-ophys_\d+_\d{4}-\d{2}-\d{2}_[\d-]+)_processed_(\d{4}-\d{2}-\d{2}_[\d-]+)$")
    out: dict[str, list[tuple[str, str]]] = {}
    for r in recs:
        m = pat.match(r.get("name", ""))
        if m:
            out.setdefault(m.group(1), []).append((m.group(2), r["name"]))
    return {k: [n for _, n in sorted(v)] for k, v in out.items()}


def roi_rows(features: pd.DataFrame, session_id: str) -> pd.DataFrame:
    """All ROI-level rows (every neuron, typed or not) for one session, from source_rois."""
    x = features[features.session_id == session_id]
    rows = []
    for r in x.itertuples(index=False):
        for s in json.loads(r.source_rois):
            rows.append(dict(neuron_id=r.neuron_id, hcr_id=r.hcr_id, cell_class=r.cell_class,
                             subclass=r.inhibitory_subclass, plane=s["imaging_plane"],
                             trace_col=int(s["trace_col"]), roi_idx=int(s["roi_idx"]),
                             depth=s["imaging_depth_um"], roicat=s.get("unique_roicat_id")))
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- S3 access
def open_session(asset: str):
    import s3fs
    import zarr
    sid = asset.split("_processed_")[0]
    fs = s3fs.S3FileSystem(anon=True)
    store = s3fs.S3Map(f"aind-open-data/{asset}/{sid}.nwb.zarr", s3=fs)
    return zarr.open_consolidated(store, mode="r")


def roi_check(g, rois: pd.DataFrame) -> dict:
    """Compare the table's ROIs with the NWB event_timeseries columns, plane by plane."""
    """The table keeps soma ROIs only, so the test is: in every plane, the table's set of
    trace columns equals the NWB columns whose ROI has is_soma == True, and each table
    row's trace_col points at its stated roi_idx."""
    planes = sorted(k for k in g["processing"].keys() if k.startswith("VIS"))
    problems = []
    n_nwb_total = n_soma_total = n_tab_total = 0
    for p in planes:
        ev = g[f"processing/{p}/event_timeseries"]
        dff = g[f"processing/{p}/dff_timeseries/dff_timeseries"]
        ev_rois = np.asarray(ev["rois"][:])
        dff_rois = np.asarray(dff["rois"][:])
        is_soma = np.asarray(g[f"processing/{p}/image_segmentation/roi_table/is_soma"][:]).astype(bool)
        n_nwb = ev["data"].shape[1]
        soma_cols = set(np.flatnonzero(is_soma[ev_rois]))
        n_nwb_total += n_nwb
        n_soma_total += len(soma_cols)
        sub = rois[rois.plane == p]
        tab_cols = set(sub.trace_col)
        n_tab_total += len(tab_cols)
        if not np.array_equal(ev_rois, dff_rois):
            problems.append(f"{p}: event and dff ROI order differ")
        if tab_cols != soma_cols:
            problems.append(f"{p}: table {len(tab_cols)} cols vs NWB soma {len(soma_cols)} "
                            f"(only table {len(tab_cols - soma_cols)}, only NWB {len(soma_cols - tab_cols)})")
        if len(sub) and (sub.trace_col.max() >= n_nwb or
                         not np.array_equal(ev_rois[sub.trace_col.to_numpy().clip(0, n_nwb - 1)],
                                            sub.roi_idx.to_numpy())):
            problems.append(f"{p}: trace_col -> roi_idx mapping differs")
    extra = sorted(set(rois.plane) - set(planes))
    if extra:
        problems.append(f"planes in table but not NWB: {extra}")
    return dict(planes=planes, n_rois_nwb=n_nwb_total, n_soma_nwb=n_soma_total,
                n_rois_table=n_tab_total, ok=not problems, problems="; ".join(problems))


# ----------------------------------------------------------------------------- extraction
def _window_means(cs: np.ndarray, t_grid: np.ndarray, onsets: np.ndarray, a: float, b: float):
    lo = np.searchsorted(t_grid, onsets + a, "left")
    hi = np.searchsorted(t_grid, onsets + b, "left")
    ok = (hi > lo) & (onsets + a >= t_grid[0]) & (onsets + b <= t_grid[-1])
    lo, hi = lo.clip(0, len(t_grid)), hi.clip(0, len(t_grid))
    out = (cs[hi] - cs[lo]) / np.maximum(hi - lo, 1)[:, None] if cs.ndim == 2 else (cs[hi] - cs[lo]) / np.maximum(hi - lo, 1)
    out = out.astype(np.float32)
    out[~ok] = np.nan
    return out


def _cumsum0(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    return np.concatenate([np.zeros((1,) + x.shape[1:]), np.cumsum(x, axis=0)], axis=0)


def typed_traces_on_grid(g, typed: pd.DataFrame, planes: list[str], mouse_id: int, sid: str):
    """Event traces of the given typed ROIs on the session's common time grid, duplicate ROIs
    of one HCR cell averaged. Returns (t_grid, dt, X time x neuron, meta, n_nan_rois)."""
    row = {"mouse_id": mouse_id}
    # --- event traces of typed ROIs, each plane on its own clock
    plane_data = {}
    for p, grp in typed.groupby("plane"):
        ev = g[f"processing/{p}/event_timeseries"]
        ts = np.asarray(ev["timestamps"][:])
        data = np.asarray(ev["data"][:])
        plane_data[p] = (ts, data[:, grp.trace_col.to_numpy()], grp)
    all_ts = [np.asarray(g[f"processing/{p}/event_timeseries/timestamps"][:]) for p in planes]
    dt = float(np.median(np.diff(all_ts[0])))
    t0, t1 = max(t[0] for t in all_ts), min(t[-1] for t in all_ts)
    t_grid = np.arange(t0, t1, dt)

    # --- neurons: average duplicate ROIs (after putting each on the common grid)
    neuron_sum: dict[str, np.ndarray] = {}
    neuron_n: dict[str, int] = {}
    neuron_meta: dict[str, dict] = {}
    n_nan_rois = 0
    for p, (ts, x, grp) in plane_data.items():
        for j, r in enumerate(grp.itertuples(index=False)):
            y = x[:, j]
            fin = np.isfinite(y)
            if not fin.any():
                n_nan_rois += 1
                continue
            yi = np.interp(t_grid, ts[fin], y[fin])
            key = f"{int(row['mouse_id'])}_{int(r.hcr_id)}"
            if key in neuron_sum:
                neuron_sum[key] += yi
                neuron_n[key] += 1
                neuron_meta[key]["planes"] += f";{p}"
                neuron_meta[key]["depths"].append(r.depth)
            else:
                neuron_sum[key] = yi.astype(np.float64)
                neuron_n[key] = 1
                neuron_meta[key] = dict(neuron_key=key, mouse_id=int(row["mouse_id"]), hcr_id=int(r.hcr_id),
                                        subclass=r.subclass, planes=p, depths=[r.depth], roicat=r.roicat)
    keys = sorted(neuron_sum, key=lambda k: (SUBCLASSES.index(neuron_meta[k]["subclass"]), k))
    X = np.stack([neuron_sum[k] / neuron_n[k] for k in keys], axis=1).astype(np.float32)  # time x neuron
    meta = pd.DataFrame([{**neuron_meta[k], "n_rois": neuron_n[k],
                          "depth_um": float(np.mean(neuron_meta[k]["depths"]))} for k in keys]).drop(columns="depths")
    meta.insert(0, "session_id", sid)
    meta["col"] = np.arange(len(meta))

    return t_grid, dt, X, meta, n_nan_rois


def extract_session(row: dict, features: pd.DataFrame, out_dir: Path = SESS_DIR) -> dict:
    """Stream one session and save its Step 1 products. Returns a summary dict."""
    sid, asset = row["session_id"], row["asset"]
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = dict(mouse_id=row["mouse_id"], session_id=sid, asset=asset, condition=row["condition"])
    rois = roi_rows(features, sid)
    g = open_session(asset)
    chk = roi_check(g, rois)
    summary.update({k: v for k, v in chk.items() if k != "planes"})
    if not chk["ok"]:
        summary["status"] = "roi_mismatch"
        return summary

    typed = rois[(rois.cell_class == "inhibitory") & rois.subclass.isin(SUBCLASSES) & rois.hcr_id.notna()].copy()
    if typed.empty:  # e.g. session absent from the co-registration table: no cell can be typed
        summary["status"] = "no_registered_cells"
        return summary

    t_grid, dt, X, meta, n_nan_rois = typed_traces_on_grid(g, typed, chk["planes"], int(row["mouse_id"]), sid)
    t0, t1 = t_grid[0], t_grid[-1] + dt

    # --- running speed: mean within each grid bin
    rs = g["processing/running/speed"]
    r_t, r_v = np.asarray(rs["timestamps"][:]), np.asarray(rs["data"][:], dtype=np.float64)
    fin = np.isfinite(r_v)
    r_t, r_v = r_t[fin], r_v[fin]
    edges = np.r_[t_grid - dt / 2, t_grid[-1] + dt / 2]
    idx = np.searchsorted(r_t, edges)
    cs_r = np.r_[0.0, np.cumsum(r_v)]
    cnt = np.diff(idx)
    run = np.where(cnt > 0, (cs_r[idx[1:]] - cs_r[idx[:-1]]) / np.maximum(cnt, 1), np.nan)
    if np.isnan(run).any():  # fill rare empty bins
        good = np.isfinite(run)
        run = np.interp(t_grid, t_grid[good], run[good])
    run = run.astype(np.float32)

    # --- population traces per subclass
    pop, n_cells = {}, {}
    for s in SUBCLASSES:
        cols = meta.index[meta.subclass == s].to_numpy()
        n_cells[s] = len(cols)
        pop[s] = X[:, cols].mean(axis=1) if len(cols) else np.full(len(t_grid), np.nan, np.float32)
    P = np.stack([pop[s] for s in SUBCLASSES], axis=1).astype(np.float32)

    # --- stimulus + trials
    sp = g["intervals/stimulus_presentations"]
    stim = pd.DataFrame({k: np.asarray(sp[k][:]) for k in
                         ["start_time", "stop_time", "image_name", "is_change", "omitted", "trials_id", "epoch_name"]})
    tr = g["intervals/trials"]
    trials = pd.DataFrame({k: np.asarray(tr[k][:]) for k in
                           ["id", "hit", "miss", "aborted", "auto_rewarded", "go", "catch", "false_alarm", "correct_reject"]}).set_index("id")
    stim = stim.join(trials[["hit", "miss", "auto_rewarded"]], on="trials_id")
    stim["is_change"] = stim.is_change.astype(bool)
    stim["omitted"] = stim.omitted.astype(bool)
    stim["presentation"] = np.arange(len(stim))
    stim["image_set"] = row["image_set"]
    # flashes since the last change (0 = change flash), and neighbours of omissions
    since = np.zeros(len(stim), int)
    c = -1
    for i, ch in enumerate(stim.is_change.to_numpy()):
        c = 0 if ch else (c + 1 if c >= 0 else -1)
        since[i] = c
    stim["flashes_since_change"] = since
    om = stim.omitted.to_numpy()
    stim["pre_omission"] = np.r_[om[1:], False]
    stim["post_omission"] = np.r_[False, om[:-1]]
    on = stim.start_time.to_numpy()

    # --- per-neuron responses and pre-stimulus activity
    csX = _cumsum0(X)
    resp = _window_means(csX, t_grid, on, *RESP_WIN)
    pre = _window_means(csX, t_grid, on, *PRE_WIN)
    cs_run = _cumsum0(run)
    stim["run_resp"] = _window_means(cs_run, t_grid, on, *RESP_WIN)
    stim["run_pre"] = _window_means(cs_run, t_grid, on, *PRE_WIN)

    # --- population traces aligned to every presentation
    k = np.arange(-ALIGN_HALF, ALIGN_HALF + 1)
    base = np.round((on - t_grid[0]) / dt).astype(int)
    ii = base[:, None] + k[None, :]
    valid = (ii[:, 0] >= 0) & (ii[:, -1] < len(t_grid))
    iic = ii.clip(0, len(t_grid) - 1)
    pop_al = P[iic]                     # pres x rel x subclass
    run_al = run[iic]
    pop_al[~valid] = np.nan
    run_al[~valid] = np.nan

    np.savez_compressed(
        out_dir / f"{sid}.npz",
        t_grid=t_grid, dt=dt, subclasses=np.array(SUBCLASSES), pop=P, run=run,
        n_cells=np.array([n_cells[s] for s in SUBCLASSES]),
        rel_t=(k * dt).astype(np.float32), pop_aligned=pop_al.astype(np.float32),
        run_aligned=run_al.astype(np.float32), resp=resp, pre=pre,
    )
    stim.drop(columns=[]).to_csv(out_dir / f"{sid}_stim.csv.gz", index=False)
    meta.to_csv(out_dir / f"{sid}_neurons.csv.gz", index=False)

    summary.update(status="ok", dt=dt, duration_min=(t1 - t0) / 60, n_neurons=len(meta),
                   n_nan_rois=n_nan_rois, n_dup_neurons=int((meta.n_rois > 1).sum()),
                   n_pres=len(stim), n_change=int((stim.is_change & ~stim.omitted).sum()),
                   n_omitted=int(stim.omitted.sum()), n_hit=int(trials.hit.astype(bool).sum()),
                   epochs="|".join(sorted(stim.epoch_name.astype(str).unique())),
                   **{f"n_{s}": n_cells[s] for s in SUBCLASSES})
    return summary


def load_session(sid: str):
    """Load one session's saved products: (npz dict, stim DataFrame, neuron DataFrame)."""
    z = dict(np.load(SESS_DIR / f"{sid}.npz", allow_pickle=False))
    stim = pd.read_csv(SESS_DIR / f"{sid}_stim.csv.gz")
    neurons = pd.read_csv(SESS_DIR / f"{sid}_neurons.csv.gz")
    return z, stim, neurons


NTRACE_DIR = DATA / "neuron_traces"


def extract_neuron_traces(row: dict, features: pd.DataFrame, subclasses=("Sst",), out_dir: Path = NTRACE_DIR) -> dict:
    """Per-neuron continuous event traces (common grid) for the given subclasses; Step 2b.
    The grid is rebuilt exactly as in Step 1 and checked against the saved one."""
    sid = row["session_id"]
    out_dir.mkdir(parents=True, exist_ok=True)
    rois = roi_rows(features, sid)
    typed = rois[(rois.cell_class == "inhibitory") & rois.subclass.isin(list(subclasses)) & rois.hcr_id.notna()]
    out = dict(mouse_id=row["mouse_id"], session_id=sid, n_neurons=typed.hcr_id.nunique())
    if typed.empty:
        out["status"] = "no_cells"
        return out
    g = open_session(row["asset"])
    planes = sorted(k for k in g["processing"].keys() if k.startswith("VIS"))
    t_grid, dt, X, meta, _ = typed_traces_on_grid(g, typed, planes, int(row["mouse_id"]), sid)
    z = np.load(SESS_DIR / f"{sid}.npz")
    same_grid = len(z["t_grid"]) == len(t_grid) and np.allclose(z["t_grid"], t_grid)
    pop_match = np.nan
    if "Sst" in subclasses and same_grid:
        pop_match = float(np.max(np.abs(X.mean(1) - z["pop"][:, SUBCLASSES.index("Sst")])))
    np.savez_compressed(out_dir / f"{sid}.npz", X=X, hcr_id=meta.hcr_id.to_numpy(),
                        depth_um=meta.depth_um.to_numpy(), subclass=meta.subclass.to_numpy().astype(str))
    out.update(status="ok" if same_grid else "grid_mismatch", max_abs_diff_vs_saved_pop=pop_match)
    return out


# Frame period differs by mouse (782149 and 804363: 9.48 Hz; others 10.74 Hz). Traces that are
# averaged ACROSS sessions must first be put on one common axis (seconds), using these helpers.
REL_COMMON = np.arange(-16, 17) * 0.09309      # +-1.49 s, inside both rates' +-16-sample windows
LAG_COMMON = np.arange(-21, 22) * 0.09309      # +-1.95 s, inside both rates' +-2 s CCF windows


def to_common(y, x, grid=REL_COMMON):
    """Linearly interpolate y (last axis sampled at x seconds) onto a common grid."""
    y = np.asarray(y, dtype=float)
    if y.ndim == 1:
        return np.interp(grid, x, y)
    return np.stack([np.interp(grid, x, r) for r in y.reshape(-1, y.shape[-1])]).reshape(y.shape[:-1] + (len(grid),))
