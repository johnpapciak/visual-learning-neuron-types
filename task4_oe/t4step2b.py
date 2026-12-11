"""Step 2b: deeper VIP vs SST analysis (epochs, directionality, single SST cells).

Shared preprocessing (identical to Step 2): within the task epoch, each population trace has its
stimulus-locked mean removed (template per time-since-last-presentation bin and presentation type)
and running speed regressed out. "Same controls" = the other two subclasses' residual traces.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import t4lib as L
import t4step2 as S2

SUB = L.SUBCLASSES
MIN_SAMPLES = 1500          # ~2.3 min of grid samples for an epoch-restricted correlation
RUN_HI, RUN_LO = 5.0, 2.0   # cm/s: running > 5, stationary < 2
HR_ENGAGED, HR_DISENGAGED = 0.3, 0.1
HR_WINDOW = 20              # change trials in the centred rolling hit-rate window
MAX_LAG_S = 2.0
N_NULL = 500
PAIRS = [("Vip", "Sst", ("Pvalb", "Lamp5")), ("Lamp5", "Sst", ("Pvalb", "Vip")), ("Pvalb", "Sst", ("Vip", "Lamp5"))]


# --------------------------------------------------------------------------- preprocessing
def prep(sid: str) -> dict:
    z, stim, _ = L.load_session(sid)
    t, dt = z["t_grid"], float(z["dt"])
    m = S2._task_mask(t, stim)
    run = z["run"].astype(np.float64)
    res = {s: S2._regress_out(S2._stimulus_residual(z["pop"][:, i].astype(np.float64), t, stim, dt)[m], run[m])
           for i, s in enumerate(SUB)}
    return dict(sid=sid, z=z, stim=stim, t=t[m], dt=dt, m=m, run=run[m], res=res,
                n_sst=int(z["n_cells"][SUB.index("Sst")]))


def neuron_residual(x: np.ndarray, P: dict) -> np.ndarray:
    """Same preprocessing for one neuron's full-grid trace."""
    r = S2._stimulus_residual(x.astype(np.float64), P["z"]["t_grid"], P["stim"], P["dt"])[P["m"]]
    return S2._regress_out(r, P["run"])


def epoch_masks(P: dict) -> dict:
    t, stim = P["t"], P["stim"]
    on = stim.start_time.to_numpy()
    j = np.searchsorted(on, t, "right") - 1
    ok = j >= 0
    jj = j.clip(0)
    since = np.where(ok, t - on[jj], np.inf)
    om = stim.omitted.to_numpy()[jj] & ok
    real = ~stim.omitted.to_numpy()[jj] & ok
    masks = {"image": real & (since < 0.25), "grey": real & (since >= 0.25), "omission": om,
             "running": P["run"] > RUN_HI, "stationary": P["run"] < RUN_LO}
    c = stim[stim.is_change & ~stim.omitted & (stim.auto_rewarded != True)]  # noqa: E712
    if len(c) >= HR_WINDOW:
        hr = c.hit.astype(float).rolling(HR_WINDOW, center=True, min_periods=HR_WINDOW // 2).mean()
        good = hr.notna().to_numpy()
        hr_t = np.interp(t, c.start_time.to_numpy()[good], hr.to_numpy()[good])
        masks["engaged"] = hr_t >= HR_ENGAGED
        masks["disengaged"] = hr_t < HR_DISENGAGED
    return masks


def partial_matrix(res: dict, mask=None) -> np.ndarray:
    R = np.vstack([res[s] if mask is None else res[s][mask] for s in SUB])
    prec = np.linalg.inv(np.corrcoef(R))
    d = np.sqrt(np.diag(prec))
    return -prec / np.outer(d, d)


# --------------------------------------------------------------------------- A: epochs
def epoch_partials(P: dict) -> dict:
    out = {}
    iv, isst = SUB.index("Vip"), SUB.index("Sst")
    for name, mk in epoch_masks(P).items():
        n = int(mk.sum())
        out[f"n_{name}"] = n
        out[f"pr_{name}"] = partial_matrix(P["res"], mk)[iv, isst] if n >= MIN_SAMPLES else np.nan
    out["pr_all"] = partial_matrix(P["res"])[iv, isst]
    return out


# --------------------------------------------------------------------------- B: lagged CCF
def _zs(x):
    return (x - x.mean()) / x.std()


def circ_ccf(a, b):
    """c[k] = mean(a[t] * b[t + k]) for z-scored a, b (circular). Positive k: b later than a."""
    a, b = _zs(a), _zs(b)
    return np.fft.irfft(np.conj(np.fft.rfft(a)) * np.fft.rfft(b), n=len(a)) / len(a)


def _window(c, centre, L_):
    idx = (centre + np.arange(-L_, L_ + 1)) % len(c)
    return c[idx]


def _ccf_stats(w, L_):
    pos, neg = w[L_ + 1:], w[:L_]
    k_min = int(np.argmin(w)) - L_
    return dict(c0=w[L_], pos=pos.mean(), neg=neg.mean(), asym=pos.mean() - neg.mean(), lag_min=k_min)


def ccf_measures(P: dict, rng) -> tuple[dict, dict]:
    dt = P["dt"]
    L_ = int(round(MAX_LAG_S / dt))
    n = len(P["t"])
    lo = int(S2.MIN_SHIFT_S / dt)
    shifts = rng.integers(lo, n - lo, N_NULL)
    out, curves = {}, {"lag_s": np.arange(-L_, L_ + 1) * dt}
    for x, y, ctrl in PAIRS:
        C = np.column_stack([P["res"][c] for c in ctrl])
        a, b = S2._regress_out(P["res"][x], C), S2._regress_out(P["res"][y], C)
        c = circ_ccf(a, b)
        w = _window(c, 0, L_)
        st = _ccf_stats(w, L_)
        null = np.array([_ccf_stats(_window(c, s, L_), L_)["asym"] for s in shifts])
        key = f"{x}_{y}"
        curves[key] = w
        out.update({f"{key}_{k}": v for k, v in st.items()})
        out[f"{key}_lag_min_s"] = st["lag_min"] * dt
        out[f"{key}_asym_z"] = (st["asym"] - null.mean()) / null.std()
        out[f"{key}_asym_p"] = (np.sum(np.abs(null - null.mean()) >= abs(st["asym"] - null.mean())) + 1) / (N_NULL + 1)
    return out, curves


# --------------------------------------------------------------------------- C: single SST cells
def neuron_couplings(P: dict, rng) -> pd.DataFrame:
    f = L.NTRACE_DIR / f"{P['sid']}.npz"
    if not f.exists():
        return pd.DataFrame()
    nt = np.load(f, allow_pickle=False)
    X = nt["X"]
    n = len(P["t"])
    lo = int(S2.MIN_SHIFT_S / P["dt"])
    targets = {"vip": ("Vip", ("Pvalb", "Lamp5")), "lamp5": ("Lamp5", ("Pvalb", "Vip"))}
    prepared = {}
    for k, (tgt, ctrl) in targets.items():
        C = np.column_stack([P["res"][c] for c in ctrl])
        prepared[k] = (C, _zs(S2._regress_out(P["res"][tgt], C)))
    rows = []
    for j in range(X.shape[1]):
        r = neuron_residual(X[:, j], P)
        row = dict(session_id=P["sid"], hcr_id=int(nt["hcr_id"][j]), depth_um=float(nt["depth_um"][j]),
                   frac_active=float(np.mean(X[P["m"], j] > 0)))
        if np.std(r) == 0:
            rows.append(row)
            continue
        shifts = rng.integers(lo, n - lo, N_NULL)
        for k, (C, tz) in prepared.items():
            a = _zs(S2._regress_out(r, C))
            c = np.fft.irfft(np.conj(np.fft.rfft(tz)) * np.fft.rfft(a), n=n) / n
            null = c[shifts]
            row[f"coup_{k}"] = c[0]
            row[f"coup_{k}_z"] = (c[0] - null.mean()) / null.std()
        rows.append(row)
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- quick addition 1
def omission_vs_grey(sid: str) -> dict:
    """Population activity while an image is missing vs the late-grey level before regular images."""
    z, stim, _ = L.load_session(sid)
    rel, A = z["rel_t"], z["pop_aligned"]
    reg = (~stim.is_change & ~stim.omitted & ~stim.post_omission & ~stim.pre_omission &
           (stim.flashes_since_change >= 3)).to_numpy()
    om = stim.omitted.to_numpy()
    w = lambda a, b: (rel >= a - 1e-6) & (rel < b - 1e-6)  # noqa: E731
    out = dict(session_id=sid, n_omitted=int(om.sum()))
    if om.sum() < 5:
        return out
    for s in ["Vip", "Sst"]:
        i = SUB.index(s)
        grey = np.nanmean(A[reg][:, w(-0.25, 0), i])
        out[f"{s}_grey"] = grey
        out[f"{s}_omit_0_025_minus_grey"] = np.nanmean(A[om][:, w(0, 0.25), i]) - grey
        out[f"{s}_omit_025_075_minus_grey"] = np.nanmean(A[om][:, w(0.25, 0.75), i]) - grey
    return out


# --------------------------------------------------------------------------- genes
def sst_gene_table(mouse_ids) -> pd.DataFrame:
    """Normalised HCR gene expression (count / total counts, log1p) for typed cells, by (mouse, hcr_id)."""
    import re
    import anndata as ad
    root = L.REPO / "allen_visual_learning_data" / "Visual-Learning-Cell-Gene-Tables"
    frames = []
    for mouse in mouse_ids:
        (path,) = sorted(root.glob(f"*/{mouse}_cellxgene_annotated.h5ad"))
        a = ad.read_h5ad(path)
        X = np.asarray(a.X.toarray() if hasattr(a.X, "toarray") else a.X, dtype=float)
        tot = a.obs["total_counts"].to_numpy(float)
        Xn = np.log1p(X / np.where(tot == 0, 1, tot)[:, None])
        genes = [re.sub(r"^R\d-\d{3}-", "", g) for g in a.var_names]
        df = pd.DataFrame(Xn, columns=genes)
        df["hcr_id"] = pd.to_numeric(a.obs_names).astype(int)
        df["mouse_id"] = int(mouse)
        df["subclass_h5ad"] = a.obs["subclass"].astype(str).to_numpy()
        frames.append(df[df.subclass_h5ad == "Sst"].drop(columns=["GFP", "Slc17a7"]))
    return pd.concat(frames, ignore_index=True)
