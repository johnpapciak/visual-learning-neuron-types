#!/usr/bin/env python
"""Is Vip's rise before an image an expectation signal, or recovery from stimulus-driven suppression?

The raw event traces (q1) show that familiar stimuli suppress Vip, that Vip steps up about 0.25 s after the image
goes off, and that the next image cuts the rise short. Three checks that need no new experiment:

1. Gray level. If the rise is release from suppression, Vip in a skipped slot should climb to its unsuppressed
   level, the level on a gray screen, and no higher. Per session with skipped images and a gray-screen
   ("spontaneous") epoch of at least 60 s: each typed cell's deconvolved events are averaged over the cell type in
   0.125 s bins tiling the gray epochs; running speed is averaged in the same bins. The gray level is taken at the
   running speeds of the skipped slots: gray bins are grouped into speed strata (edges SPEED_EDGES cm/s), and the
   stratum means are weighted by the share of skipped slots in each stratum (strata with gray bins only). Compared
   with: the skip plateau (raw level over [0.375, 0.75) s of clean skipped slots), the pre-image top (last bin
   before clean shown slots) and the trough ([0.125, 0.375) s after a shown image's onset).
2. First flashes of the rhythm. In each mouse's first flashed-grating session, the ramp in successive blocks of
   clean shown slots (1-50, 51-150, 151-400, 401+): is it there from the start, before timing could be learned?
3. Passive drifting gratings (end of each mouse's timeline: 2 s grating, 1 s gray, no task). Population event
   trace around grating offset in 0.125 s bins (the table's times are corrected by +20 s, see passive()).
   NOTE: the deconvolved events leak an upcoming response back about 0.25 s, so `late_rise` is biased downward
   before a grating; the causal estimate (causal.py) and the blank sweeps are the fair test. A rise locked to stimulus offset (about 0.25 s after it, as in the
   task) and present without any task supports release; a rise only just before the next onset supports timing.
   Measures per session: off_step = [0.25, 0.5) minus [0, 0.25) s after offset; late_rise = [0.75, 1.0) minus
   [0.5, 0.75) s (the last 0.25 s before the next grating); during = [-1.0, 0) s minus the gray-epoch level.

Mice are the unit (session values averaged within mouse; one-sample t).
Outputs: vip_sst/followup/output/q5_{gray,first_flashes,passive_traces,passive}.csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q5_release.py
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "vip_sst" / "code"))
sys.path.insert(0, str(HERE))
from common import DERIVED, FLASHES, MIN_EVENTS, NBINS, STEP, SUBCLASSES, Binner, across_mice, event_masks  # noqa: E402
import q1_gratings as q1  # noqa: E402

OUT = HERE / "output"
SPEED_EDGES = [-np.inf, 2.0, 5.0, 10.0, 20.0, 30.0, 45.0, np.inf]
MIN_GRAY_S, MARGIN = 60.0, 5.0
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)


def typed_rois(stages: list[str] | None = None) -> pd.DataFrame:
    typed = pd.read_csv(DERIVED / "typed_cells.csv", dtype={"subject_id": str, "cell_uid": str})
    cs = pd.read_csv(DERIVED / "cell_sessions.csv", low_memory=False,
                     usecols=["session_id", "roi_uid", "cell_uid", "stage", "subject_id"],
                     dtype={"subject_id": str, "cell_uid": str})
    cs = cs[cs["cell_uid"].isin(typed["cell_uid"])]
    if stages:
        cs = cs[cs["stage"].isin(stages)]
    return cs.merge(typed[["cell_uid", "hcr_subclass"]], on="cell_uid", how="left", validate="many_to_one")


def pop_binned(sid: str, g: pd.DataFrame, starts: np.ndarray) -> dict[str, np.ndarray]:
    """Per cell type: mean over its typed cells of the event trace in [start, start + STEP), for each start."""
    tr = np.load(DERIVED / "condensed" / sid / "traces.npz")
    plane = g["roi_uid"].str[len(sid) + 1:].str.rsplit("_", n=1).str[0].to_numpy()
    col = g["roi_uid"].str.rsplit("_", n=1).str[1].astype(int).to_numpy()
    cells = np.full((len(starts), len(g)), np.nan)
    for p in np.unique(plane):
        sel = plane == p
        cells[:, sel] = Binner(tr[f"{p}__t"], tr[f"{p}__events"][:, col[sel]].astype(np.float64))(starts, 0.0, STEP)
    sub = g["hcr_subclass"].to_numpy()
    out = {s: np.nanmean(cells[:, sub == s], axis=1) if (sub == s).any() else np.full(len(starts), np.nan) for s in SUBCLASSES}
    out["run"] = (Binner(tr["running__t"], tr["running__speed"].astype(np.float64)[:, None])(starts, 0.0, STEP)[:, 0]
                  if "running__t" in tr else np.full(len(starts), np.nan))
    return out


def gray_starts(sid: str) -> np.ndarray:
    ep = pd.read_csv(DERIVED / "condensed" / sid / "epochs.csv")
    ep = ep[ep["label"] == "spontaneous"]
    parts = [np.arange(a + MARGIN, b - MARGIN - STEP, STEP) for a, b in zip(ep["start_time"], ep["stop_time"]) if b - a > 2 * MARGIN + 1]
    return np.concatenate(parts) if parts else np.array([])


# ---------------------------------------------------------------- 1. gray level
def gray_level() -> pd.DataFrame:
    rois = typed_rois()
    df = q1.load("events")
    lab = q1.labels().set_index("session_id")["label"]
    rows = []
    for sid, s in df.groupby("session_id", sort=False):
        mk = event_masks(s)
        if mk["skipped"].sum() < MIN_EVENTS or sid not in lab.index:
            continue
        gs = gray_starts(sid)
        if len(gs) * STEP < MIN_GRAY_S:
            continue
        g = rois[rois["session_id"] == sid].sort_values("roi_uid").reset_index(drop=True)
        pb = pop_binned(sid, g, gs)
        run = s["run_speed"].to_numpy(float)
        ks, kh = np.flatnonzero(mk["skipped"]), np.flatnonzero(mk["shown"])
        kh = kh[kh >= 1]
        w = np.histogram(run[ks][np.isfinite(run[ks])], SPEED_EDGES)[0].astype(float)
        strat = np.digitize(pb["run"], SPEED_EDGES[1:-1])
        for sub in ("Vip", "Sst", "Pvalb", "Lamp5"):
            m = s[[f"{sub}_b{b}" for b in range(NBINS)]].to_numpy(float)
            if np.isnan(m).all():
                continue
            gm = np.array([np.nanmean(pb[sub][strat == i]) if (strat == i).sum() >= 40 else np.nan for i in range(len(w))])
            use = np.isfinite(gm) & (w > 0)
            rows.append({"session_id": sid, "mouse": s["subject_id"].iloc[0], "label": lab[sid], "subclass": sub,
                         "gray_matched": np.sum(gm[use] * w[use]) / w[use].sum() if use.any() else np.nan,
                         "gray_raw": np.nanmean(pb[sub]), "weight_covered": w[use].sum() / w.sum(),
                         "skip_plateau": np.nanmean(m[ks][:, 3:]), "pre_top": np.nanmean(m[kh - 1][:, 5]),
                         "trough": np.nanmean(m[kh][:, 1:3]), "run_skip": np.nanmean(run[ks]), "run_gray": np.nanmean(pb["run"]),
                         "gray_s": len(gs) * STEP})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 2. first flashes of the rhythm
def first_flashes() -> pd.DataFrame:
    df = q1.load("events")
    lab = q1.labels().set_index("session_id")["label"]
    blocks = [(0, 50), (50, 150), (150, 400), (400, 10**6)]
    rows = []
    for sid, s in df.groupby("session_id", sort=False):
        if lab.get(sid) not in ("G1", "A1", "B1"):
            continue
        k = np.flatnonzero(event_masks(s)["shown"])
        k = k[k >= 1]
        for sub in ("Vip", "Sst"):
            prev = s[[f"{sub}_b{b}" for b in range(NBINS)]].to_numpy(float)[k - 1]
            ramp = prev[:, 5] - prev[:, 3]
            for a, b in blocks:
                v = ramp[a:b]
                rows.append({"mouse": s["subject_id"].iloc[0], "label": lab[sid], "subclass": sub, "block": f"{a + 1}-{b if b < 10**6 else 'end'}",
                             "value": np.nanmean(v), "n": int(np.isfinite(v).sum()),
                             "last_slot_minutes": s["slot"].to_numpy(float)[k[min(b, len(k)) - 1]] * 0.75 / 60})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 3. passive drifting gratings
PASSIVE_OFFSET = 22.0
PASSIVE_LAG = 20.0
PT = np.arange(-20, 8) * STEP            # bin starts from 2.5 s before offset to 1.0 s after


def passive() -> tuple[pd.DataFrame, pd.DataFrame]:
    rois = typed_rois(["STAGE_1"])
    traces, meas = [], []
    for sid, g in rois.groupby("session_id"):
        g = g.sort_values("roi_uid").reset_index(drop=True)
        st = pd.read_csv(DERIVED / "condensed" / sid / "stimulus.csv").sort_values("start_time").reset_index(drop=True)
        dur = st["stop_time"] - st["start_time"]
        nxt = st["start_time"].shift(-1) - st["stop_time"]
        prv = st["start_time"] - st["stop_time"].shift(1)
        ok = dur.between(1.9, 2.1) & nxt.between(0.9, 1.1) & prv.between(0.9, 1.1)   # regular 2 s on / 1 s gray on both sides
        # The stimulus table of the passive sessions is 20.0 s early (independent check, 2026-12-10: the cell types'
        # 3 s cycle starts 20 s after the first row and continues 22 s after the last row of a block, in 18/18
        # sessions; start_frame begins at 0 here but at 1200 = 20 s in task sessions). On the screen a grating is
        # on over [start_time + 20, start_time + 22), so its offset is start_time + PASSIVE_OFFSET.
        off = st.loc[ok, "start_time"].to_numpy(float) + PASSIVE_OFFSET
        block = st.loc[ok, "movie_name"].to_numpy()
        gs = gray_starts(sid) + PASSIVE_LAG              # the gray epoch is on the screen 20 s after its table times
        gs = gs[gs < gs.max() - PASSIVE_LAG + 2 * MARGIN] if len(gs) else gs
        gray = pop_binned(sid, g, gs) if len(gs) * STEP >= MIN_GRAY_S else None
        starts = (off[:, None] + PT[None, :]).ravel()
        pb = pop_binned(sid, g, starts)
        for sub in SUBCLASSES:
            x = pb[sub].reshape(len(off), len(PT))
            for name, sel in (("all", np.ones(len(off), bool)), ("contrast", block == "drifting_gratings_contrast"), ("TF", block == "drifting_gratings_TF")):
                if sel.sum() < MIN_EVENTS or np.isnan(x[sel]).all():
                    continue
                m = np.nanmean(x[sel], axis=0)
                key = {"session_id": sid, "mouse": g["subject_id"].iloc[0], "subclass": sub, "block": name, "n": int(sel.sum())}
                traces.append({**key, **{f"{t:+.3f}": v for t, v in zip(PT, m)}})
                w = lambda a, b: m[(PT >= a - 1e-9) & (PT + STEP <= b + 1e-9)].mean()  # noqa: E731
                gl = np.nanmean(gray[sub]) if gray is not None else np.nan
                meas.append({**key, "off_step": w(0.25, 0.5) - w(0, 0.25), "late_rise": w(0.75, 1.0) - w(0.5, 0.75),
                             "during_minus_gray": w(-1.0, 0) - gl, "gap_end_minus_gray": w(0.75, 1.0) - gl, "gray": gl,
                             "during": w(-1.0, 0), "gap_end": w(0.75, 1.0)})
    return pd.DataFrame(traces), pd.DataFrame(meas)


def tests(d: pd.DataFrame, keys: list[str], cols: list[str]) -> pd.DataFrame:
    rows = []
    for key, g in d.groupby(keys):
        per = g.groupby("mouse")[cols].mean()
        for c in cols:
            rows.append({**dict(zip(keys, key if isinstance(key, tuple) else (key,))), "measure": c, **across_mice(per[c]),
                         "mouse_values": ", ".join(f"{m}:{v:+.4f}" for m, v in per[c].dropna().items())})
    return pd.DataFrame(rows)


def main() -> None:
    pd.set_option("display.width", 260); pd.set_option("display.max_colwidth", 120); pd.set_option("display.max_rows", 400)
    g = gray_level()
    g["group"] = g["label"].map(lambda l: l if l in ("famA", "B1") else "Bn")
    for c in ("skip_plateau", "pre_top", "trough"):
        g[f"{c}_minus_gray"] = g[c] - g["gray_matched"]
    g["skip_over_gray"] = g["skip_plateau"] / g["gray_matched"]
    g.to_csv(OUT / "q5_gray.csv", index=False)
    print("1. levels x1e3 (mean over mice of session means):")
    lv = g.groupby(["subclass", "group", "mouse"])[["gray_matched", "gray_raw", "trough", "pre_top", "skip_plateau", "run_skip", "run_gray", "weight_covered"]].mean()
    print((lv.groupby(["subclass", "group"]).mean() * [1e3, 1e3, 1e3, 1e3, 1e3, 1, 1, 1]).round(2).to_string())
    t = tests(g, ["subclass", "group"], ["skip_plateau_minus_gray", "pre_top_minus_gray", "trough_minus_gray"])
    print(t[t["subclass"].isin(["Vip", "Sst"])].round(5).to_string(index=False))
    f = first_flashes()
    f.to_csv(OUT / "q5_first_flashes.csv", index=False)
    print("\n2. ramp x1e3 in successive blocks of clean shown slots:")
    print((f.pivot_table(index=["subclass", "label", "mouse"], columns="block", values="value")[["1-50", "51-150", "151-400", "401-end"]] * 1e3).round(2).to_string())
    print(f[f.label == "G1"].groupby("block")["last_slot_minutes"].mean().round(1).to_dict())
    ft = pd.DataFrame([{"subclass": k[0], "label": k[1], "block": k[2], **across_mice(v["value"])} for k, v in f.groupby(["subclass", "label", "block"])])
    print(ft[ft.subclass == "Vip"].round(5).to_string(index=False))
    tr, m = passive()
    tr.to_csv(OUT / "q5_passive_traces.csv", index=False); m.to_csv(OUT / "q5_passive.csv", index=False)
    cols = [c for c in tr.columns if c[0] in "+-"]
    print("\n3. passive gratings: event level x1e3 around grating offset (0 = offset; next onset at +1.0), mean over mice:")
    a = tr[tr.block == "all"].groupby(["subclass", "mouse"])[cols].mean().groupby("subclass").mean() * 1e3
    print(a.round(1).to_string())
    pt = tests(m, ["subclass", "block"], ["off_step", "late_rise", "during_minus_gray", "gap_end_minus_gray"])
    print(pt[pt["subclass"].isin(["Vip", "Sst"])].round(5).to_string(index=False))


if __name__ == "__main__":
    main()
