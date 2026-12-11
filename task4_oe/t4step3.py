"""Step 3 (Task 4): plasticity of typed inhibitory neurons tracked across sessions.

Responses are Step 1's per-presentation mean events in [0, 0.5) s (no baseline subtraction). Odd/even halves
split presentations by the parity of their trial id, so that a neuron's baseline and its change can be measured on
independent trials (guards against regression to the mean).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

import t4lib as L
import t4step2 as S2

MEASURES = ["image", "change", "repeat", "omission"]
TRANSITIONS = [("T3_A", "OPHYS1_A_familiar", "A familiarisation (T3→O1)"),
               ("OPHYS1_A_familiar", "OPHYS4_B_novel", "switch to novel B (O1→O4)"),
               ("OPHYS4_B_novel", "OPHYS4_B_second", "B familiarisation (O4→O4 2nd)"),
               ("OPHYS4_B_second", "OPHYS6_B_repeat", "B repeat / extinction (O4 2nd→O6)")]
MIN_CELLS = 8
N_PERM = 1000


# --------------------------------------------------------------------------- per neuron-session table
def _masks(st: pd.DataFrame) -> dict:
    reg = (~st.is_change & ~st.omitted & ~st.post_omission & ~st.pre_omission & (st.flashes_since_change >= 3)
           & (st.epoch_name == "change_detection"))
    return {"image": (~st.omitted).to_numpy(), "change": (st.is_change & ~st.omitted).to_numpy(),
            "repeat": reg.to_numpy(), "omission": st.omitted.to_numpy()}


def neuron_session_table(sessions: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for r in sessions.itertuples(index=False):
        z, st, nu = L.load_session(r.session_id)
        resp, pre = z["resp"], z["pre"]
        odd = (st.trials_id.to_numpy() % 2 == 1)
        mk = _masks(st)
        d = pd.DataFrame({"session_id": r.session_id, "mouse_id": r.mouse_id, "condition": r.condition,
                          "session_index": r.session_index, "hcr_id": nu.hcr_id.to_numpy(),
                          "subclass": nu.subclass.to_numpy(), "depth_um": nu.depth_um.to_numpy()})
        for m, k in mk.items():
            d[f"n_{m}"] = int(k.sum())
            if k.sum() < 10:
                continue
            d[f"{m}_all"] = np.nanmean(resp[k], 0)
            d[f"{m}_odd"] = np.nanmean(resp[k & odd], 0)
            d[f"{m}_even"] = np.nanmean(resp[k & ~odd], 0)
        # omission vs grey (late-grey pre-window of regular images), and a per-cell responsiveness test
        if mk["omission"].sum() >= 10:
            grey = pre[mk["repeat"]]
            om = resp[mk["omission"]]
            d["grey_all"] = np.nanmean(grey, 0)
            d["omission_vs_grey"] = d["omission_all"] - d["grey_all"]
            for h, hk in (("odd", odd), ("even", ~odd)):
                d[f"omvg_{h}"] = d[f"omission_{h}"] - np.nanmean(pre[mk["repeat"] & hk], 0)
            d["omvg_all"] = d["omission_vs_grey"]
            p = [stats.mannwhitneyu(om[:, j], grey[:, j], alternative="greater", nan_policy="omit").pvalue
                 if np.nanstd(om[:, j]) + np.nanstd(grey[:, j]) > 0 else 1.0 for j in range(om.shape[1])]
            d["omission_p_greater"] = p
        rows.append(d)
    ns = pd.concat(rows, ignore_index=True)
    # BH within session and subclass for omission responsiveness
    ns["omission_responsive"] = False
    if "omission_p_greater" in ns:
        for _, idx in ns.dropna(subset=["omission_p_greater"]).groupby(["session_id", "subclass"]).groups.items():
            q = S2.bh(ns.loc[idx, "omission_p_greater"].to_numpy())
            ns.loc[idx, "omission_responsive"] = q < 0.05
    return ns


def condition_table(ns: pd.DataFrame) -> pd.DataFrame:
    """Per neuron and condition: mean over that condition's sessions."""
    cols = [c for c in ns.columns if any(c.startswith(m + "_") for m in MEASURES + ["grey", "omvg"])] + ["omission_vs_grey"]
    cols = [c for c in dict.fromkeys(cols) if c in ns.columns and not c.startswith("n_")]
    out = ns.groupby(["mouse_id", "hcr_id", "subclass", "condition"])[cols].mean()
    out["omission_responsive_frac"] = ns.groupby(["mouse_id", "hcr_id", "subclass", "condition"]).omission_responsive.mean()
    return out


# --------------------------------------------------------------------------- homeostatic test
def _slope(x, y):
    x = x - x.mean()
    return float(x @ (y - y.mean()) / (x @ x))


def transition_pairs(ct: pd.DataFrame, measure: str, a: str, b: str) -> pd.DataFrame:
    """Tracked neurons present in both conditions; baseline (odd, a), change (even b − even a), naive (all)."""
    w = ct[[f"{measure}_odd", f"{measure}_even", f"{measure}_all"]].unstack("condition")
    need = [(f"{measure}_{h}", c) for h in ("odd", "even", "all") for c in (a, b)]
    if not all(n in w.columns for n in need):
        return pd.DataFrame()
    w = w[need].dropna()
    return pd.DataFrame({"baseline_odd": w[(f"{measure}_odd", a)], "delta_even": w[(f"{measure}_even", b)] - w[(f"{measure}_even", a)],
                         "baseline_all": w[(f"{measure}_all", a)], "delta_all": w[(f"{measure}_all", b)] - w[(f"{measure}_all", a)],
                         "level_a": w[(f"{measure}_all", a)], "level_b": w[(f"{measure}_all", b)]}).reset_index()


def homeostatic_slopes(pairs: pd.DataFrame, rng) -> pd.DataFrame:
    rows = []
    for (mouse, sc), g in pairs.groupby(["mouse_id", "subclass"]):
        if len(g) < MIN_CELLS or g.baseline_odd.std() == 0:
            continue
        x, y = g.baseline_odd.to_numpy(), g.delta_even.to_numpy()
        s = _slope(x, y)
        null = np.array([_slope(x, rng.permutation(y)) for _ in range(N_PERM)])
        rows.append(dict(mouse_id=mouse, subclass=sc, cells=len(g), slope_split=s,
                         slope_naive=_slope(g.baseline_all.to_numpy(), g.delta_all.to_numpy()),
                         perm_z=(s - null.mean()) / null.std(), perm_p=(np.sum(np.abs(null) >= abs(s)) + 1) / (N_PERM + 1),
                         mean_delta=y.mean()))
    return pd.DataFrame(rows)


def same_condition_pairs(ns: pd.DataFrame, measure: str, condition: str) -> pd.DataFrame:
    """Control transition with no stimulus change: first vs second session of the same condition."""
    s = ns[ns.condition == condition]
    order = s.drop_duplicates("session_id").sort_values("session_index").groupby("mouse_id").session_id.apply(list)
    rows = []
    for mouse, sids in order.items():
        if len(sids) < 2:
            continue
        a = s[s.session_id == sids[0]].set_index(["hcr_id", "subclass"])
        b = s[s.session_id == sids[1]].set_index(["hcr_id", "subclass"])
        idx = a.index.intersection(b.index)
        d = pd.DataFrame({"mouse_id": mouse, "baseline_odd": a.loc[idx, f"{measure}_odd"],
                          "delta_even": b.loc[idx, f"{measure}_even"] - a.loc[idx, f"{measure}_even"],
                          "baseline_all": a.loc[idx, f"{measure}_all"],
                          "delta_all": b.loc[idx, f"{measure}_all"] - a.loc[idx, f"{measure}_all"]}).dropna()
        rows.append(d.reset_index())
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


# --------------------------------------------------------------------------- model comparison
def lomo_models(df: pd.DataFrame) -> pd.DataFrame:
    """Leave-one-mouse-out prediction of delta_even for one subclass.
    null: intercept; H: intercept + slope x centred baseline; S: transition means; HS: both.
    Skill = 1 − MSE(model)/MSE(null) on the held-out mouse."""
    df = df.copy()
    df["xb"] = df.baseline_odd - df.groupby(["mouse_id", "transition"]).baseline_odd.transform("mean")
    trans = sorted(df.transition.unique())
    T = np.column_stack([(df.transition == t).to_numpy(float) for t in trans])
    designs = {"null": np.ones((len(df), 1)), "H": np.column_stack([np.ones(len(df)), df.xb]),
               "S": T, "HS": np.column_stack([T, df.xb])}
    y = df.delta_even.to_numpy()
    rows = []
    for m in df.mouse_id.unique():
        te = (df.mouse_id == m).to_numpy()
        if te.sum() < MIN_CELLS:
            continue
        mse = {}
        for k, X in designs.items():
            beta, *_ = np.linalg.lstsq(X[~te], y[~te], rcond=None)
            mse[k] = np.mean((y[te] - X[te] @ beta) ** 2)
        rows.append(dict(mouse_id=m, rows=int(te.sum()), **{f"skill_{k}": 1 - mse[k] / mse["null"] for k in ["H", "S", "HS"]}))
    return pd.DataFrame(rows)
