"""Step 2 (lean Task 3): VIP vs SST population activity, built on the Step 1 products.

All measures are per session from the population-average event traces. Sessions with
fewer than MIN_SST SST cells get no SST-based measures.
"""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd

import t4lib as L

VIP, SST = L.SUBCLASSES.index("Vip"), L.SUBCLASSES.index("Sst")
N_SHIFT = 500
MIN_SHIFT_S = 60.0


# --------------------------------------------------------------------------- helpers
def _task_mask(t_grid, stim):
    cd = stim[stim.epoch_name == "change_detection"]
    return (t_grid >= cd.start_time.min()) & (t_grid < cd.start_time.max() + 0.75)


def _stimulus_residual(x, t_grid, stim, dt, max_lag=20):
    """Remove the stimulus-locked mean: template indexed by (type of last presentation, lag)."""
    on = stim.start_time.to_numpy()
    cat = np.select([stim.omitted, stim.is_change, stim.post_omission], [2, 1, 3], 0)
    j = np.searchsorted(on, t_grid, "right") - 1
    ok = j >= 0
    lag = np.zeros_like(j)
    lag[ok] = np.minimum(((t_grid[ok] - on[j[ok]]) / dt).astype(int), max_lag)
    key = np.where(ok, cat[j.clip(0)] * (max_lag + 1) + lag, -1)
    res = np.full_like(x, np.nan, dtype=np.float64)
    k = key[ok]
    sums = np.bincount(k, weights=x[ok], minlength=4 * (max_lag + 1))
    cnts = np.bincount(k, minlength=4 * (max_lag + 1))
    res[ok] = x[ok] - sums[k] / np.maximum(cnts[k], 1)
    return res


def _regress_out(y, Z):
    Z = np.column_stack([np.ones(len(y)), Z])
    beta, *_ = np.linalg.lstsq(Z, y, rcond=None)
    return y - Z @ beta


def _r(a, b):
    a = a - a.mean()
    b = b - b.mean()
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def _shift_null(a, b, dt, rng):
    n = len(a)
    lo = int(MIN_SHIFT_S / dt)
    shifts = rng.integers(lo, n - lo, N_SHIFT)
    a0 = (a - a.mean()) / a.std()
    b0 = (b - b.mean()) / b.std()
    return np.array([np.mean(a0 * np.roll(b0, s)) for s in shifts])


def _win(rel_t, a, b):
    return (rel_t >= a - 1e-6) & (rel_t < b - 1e-6)


# --------------------------------------------------------------------------- per session
def session_measures(sid: str, rng=None) -> tuple[dict, dict]:
    """Returns (scalar measures, aligned mean traces) for one session."""
    rng = np.random.default_rng(0) if rng is None else rng
    z, stim, _ = L.load_session(sid)
    t, dt, P, run = z["t_grid"], float(z["dt"]), z["pop"].astype(np.float64), z["run"].astype(np.float64)
    n_sst, n_vip = int(z["n_cells"][SST]), int(z["n_cells"][VIP])
    out = dict(session_id=sid, n_sst=n_sst, n_vip=n_vip, sst_ok=n_sst >= L.MIN_SST,
               n_omitted=int(stim.omitted.sum()))
    traces = {}
    if not out["sst_ok"]:
        return out, traces

    # ---- 2.1 continuous VIP-SST correlation within the task epoch
    m = _task_mask(t, stim)
    vip, sst, rn = P[m, VIP], P[m, SST], run[m]
    r_raw = _r(vip, sst)
    null_raw = _shift_null(vip, sst, dt, rng)
    rv = _regress_out(_stimulus_residual(P[:, VIP], t, stim, dt)[m], rn)
    rs = _regress_out(_stimulus_residual(P[:, SST], t, stim, dt)[m], rn)
    r_res = _r(rv, rs)
    null_res = _shift_null(rv, rs, dt, rng)
    out.update(
        r_raw=r_raw, r_raw_null_mean=null_raw.mean(), r_raw_z=(r_raw - null_raw.mean()) / null_raw.std(),
        p_raw=(np.sum(np.abs(null_raw - null_raw.mean()) >= abs(r_raw - null_raw.mean())) + 1) / (N_SHIFT + 1),
        r_resid=r_res, r_resid_null_mean=null_res.mean(), r_resid_z=(r_res - null_res.mean()) / null_res.std(),
        p_resid=(np.sum(np.abs(null_res - null_res.mean()) >= abs(r_res - null_res.mean())) + 1) / (N_SHIFT + 1),
        r_vip_run=_r(vip, rn), r_sst_run=_r(sst, rn),
    )
    # reference pairs (same residualisation) and VIP-SST partial r controlling for the
    # other two subclasses' residuals (a proxy for shared network/brain-state fluctuations)
    res = {s: _regress_out(_stimulus_residual(P[:, i], t, stim, dt)[m], rn) for i, s in enumerate(L.SUBCLASSES)}
    for a, b in [("Pvalb", "Sst"), ("Lamp5", "Sst"), ("Vip", "Pvalb"), ("Vip", "Lamp5"), ("Pvalb", "Lamp5")]:
        out[f"r_resid_{a}_{b}"] = _r(res[a], res[b])
    Zo = np.column_stack([res["Pvalb"], res["Lamp5"]])
    pv, ps = _regress_out(res["Vip"], Zo), _regress_out(res["Sst"], Zo)
    r_par = _r(pv, ps)
    null_par = _shift_null(pv, ps, dt, rng)
    out.update(r_partial=r_par, r_partial_z=(r_par - null_par.mean()) / null_par.std(),
               p_partial=(np.sum(np.abs(null_par - null_par.mean()) >= abs(r_par - null_par.mean())) + 1) / (N_SHIFT + 1))
    # full partial-correlation matrix (each pair controlling for the other two): is the
    # VIP-SST partial more negative than the other pairs'?
    prec = np.linalg.inv(np.corrcoef(np.vstack([res[s] for s in L.SUBCLASSES])))
    d = np.sqrt(np.diag(prec))
    pc = -prec / np.outer(d, d)
    for i, j in itertools.combinations(range(4), 2):
        out[f"pcorr_{L.SUBCLASSES[i]}_{L.SUBCLASSES[j]}"] = pc[i, j]
    # cross-correlation of residuals, lags -2..2 s (positive lag: SST follows VIP)
    lags = np.arange(-int(2 / dt), int(2 / dt) + 1)
    a0, b0 = (rv - rv.mean()) / rv.std(), (rs - rs.mean()) / rs.std()
    traces["ccf"] = np.array([np.mean(a0[max(0, -k):len(a0) - max(0, k)] * b0[max(0, k):len(b0) - max(0, -k)])
                              for k in lags])
    traces["ccf_lag_s"] = lags * dt

    # ---- 2.2 aligned to images and omissions
    rel = z["rel_t"]
    A = z["pop_aligned"]           # pres x rel x subclass
    RA = z["run_aligned"]
    om = stim.omitted.to_numpy()
    prev_om = stim.post_omission.to_numpy()
    reg = (~stim.is_change & ~stim.omitted & ~stim.post_omission & ~stim.pre_omission &
           (stim.flashes_since_change >= 3) & (stim.epoch_name == "change_detection")).to_numpy()
    chg = (stim.is_change & ~stim.omitted).to_numpy()
    valid = np.isfinite(A[:, :, VIP]).all(1) & np.isfinite(A[:, :, SST]).all(1)
    for name, mk in [("regular", reg), ("omitted", om), ("change", chg)]:
        mk = mk & valid
        if mk.sum() >= 5:
            traces[f"{name}_vip"] = A[mk, :, VIP].mean(0)
            traces[f"{name}_sst"] = A[mk, :, SST].mean(0)
            traces[f"{name}_run"] = np.nanmean(RA[mk], 0)
        out[f"n_{name}"] = int(mk.sum())
    traces["rel_t"] = rel

    # omission effect: [0, 0.75) after an omitted flash vs after a regular expected image
    post = _win(rel, 0, 0.75)
    if out["n_omitted"] >= 5 and (om & valid).sum() >= 5:
        for s, i in [("vip", VIP), ("sst", SST)]:
            out[f"omit_minus_reg_{s}"] = A[om & valid][:, post, i].mean() - A[reg & valid][:, post, i].mean()

    # ramp coupling across regular expected images
    early, late, resp = _win(rel, -0.5, -0.25), _win(rel, -0.25, 0), _win(rel, 0, 0.5)
    R = A[reg & valid]
    run_r = RA[reg & valid]
    vip_ramp = R[:, late, VIP].mean(1) - R[:, early, VIP].mean(1)
    sst_ramp = R[:, late, SST].mean(1) - R[:, early, SST].mean(1)
    sst_resp = R[:, resp, SST].mean(1)
    run_ramp = np.nanmean(run_r[:, late], 1) - np.nanmean(run_r[:, early], 1)
    run_lvl = np.nanmean(run_r[:, late], 1)
    Zr = np.column_stack([np.nan_to_num(run_ramp), np.nan_to_num(run_lvl)])
    out["ramp_coupling_r"] = _r(_regress_out(vip_ramp, Zr), _regress_out(sst_ramp, Zr))
    out["ramp_to_sst_resp_r"] = _r(_regress_out(vip_ramp, Zr), _regress_out(sst_resp, Zr))
    out["vip_ramp_mean"] = float(vip_ramp.mean())
    out["sst_ramp_mean"] = float(sst_ramp.mean())
    # SST trace conditioned on VIP-ramp quartile (for the figure)
    q1, q3 = np.quantile(vip_ramp, [0.25, 0.75])
    traces["sst_low_vip_ramp"] = R[vip_ramp <= q1][:, :, SST].mean(0)
    traces["sst_high_vip_ramp"] = R[vip_ramp >= q3][:, :, SST].mean(0)
    traces["vip_low_vip_ramp"] = R[vip_ramp <= q1][:, :, VIP].mean(0)
    traces["vip_high_vip_ramp"] = R[vip_ramp >= q3][:, :, VIP].mean(0)
    return out, traces


# --------------------------------------------------------------------------- statistics
def signflip_p(d: np.ndarray) -> float:
    """Exact two-sided sign-flip permutation p for the mean of paired differences."""
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 3:
        return np.nan
    obs = abs(d.mean())
    flips = np.array(list(itertools.product([1, -1], repeat=n)))
    null = np.abs((flips * d).mean(1))
    return float(np.mean(null >= obs - 1e-12))


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    if ok.sum():
        from scipy.stats import false_discovery_control
        q[ok] = false_discovery_control(p[ok])
    return q
