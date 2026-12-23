#!/usr/bin/env python
"""How much of the pre-change state (results 24, 26, 28) is the image that has been repeating?

Within a trial the same image repeats until the change, and the window before a change holds the tail of that
image's response, which differs between images. If changes away from some images are detected more often, the
level before a change predicts the outcome through image identity alone, with no internal state. The image
sequence does not depend on behavior, so a state cannot be correlated with image identity: the between-image part
of an outcome difference is the image's doing, and only the within-image part can be a state.

Applied to the trials of q39_catch_state.py (hits and misses, false alarms and correct rejections, self-initiated
licks and lick-free slots; window [-0.5, 0) or [-3, 0) before the (sham) change or slot), with q39's pooled model
(base, or history: plus trial position and log time since the last lick and reward). Four versions of the
outcome coefficient:
  none      the level as in q39
  relative  the level minus the level expected for its session and pre-change image, estimated from all clean
            ordinary repeats of that image (common.event_masks "shown", at least MIN_SINCE slots after the last
            change; same window before the slot; thousands per session)
  image     the expected level itself: the part of the outcome difference due to which images the trials followed
            (none = relative + image exactly, as the regression is linear and the trials are the same)
  fixed     the level, with a fixed effect for each session x pre-change image in place of the session's (go and
            spontaneous only; false alarms are too few)
Then hit rate, false-alarm rate, d' and criterion by thirds of the relative state (q39.sdt_by_thirds), the
relative state's carry-over between consecutive change trials (q39.carryover), the same rates by thirds of the
image's typical level (the expected level; sdt_by_thirds residualizes it on running and time within session and
trial kind before cutting thirds within session, so a third can mix trials of several images: the fifth review
found 61% of session-images in more than one third), and,
per mouse across images (go trials), the rank correlation between an image's hit rate and the mean level before
changes away from it.

Signals: dF/F and the causal estimate (q29.window_means), raw fluorescence (q35.raw_planes, raw_all).
Output: vip_sst/followup/output/q42_state_images.csv, q42_sdt_thirds.csv, q42_sdt_image_thirds.csv,
q42_image_rates.csv
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q42_state_images.py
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
from common import FLASHES, REPO, Binner, across_mice, event_masks  # noqa: E402
from q24_latency import TYPES  # noqa: E402
from q29_state_running import window_means  # noqa: E402
from q35_state_raw import raw_planes  # noqa: E402
from q39_catch_state import MODELS, WINDOWS, carryover, pooled_coef, sdt_by_thirds  # noqa: E402

OUT = HERE / "output"
MIN_SINCE = 3
MEASURES = [f"{sig}_{ty}" for sig in ("dff", "causal", "raw") for ty in (*TYPES, "Vip-Sst")]
SDT_COLS = ("raw_Vip-Sst", "dff_Vip-Sst", "causal_Vip-Sst", "raw_Sst", "raw_Vip")
warnings.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
warnings.filterwarnings("ignore", "invalid value encountered", RuntimeWarning)


def levels(sid: str, g: pd.DataFrame, raw: list, on: np.ndarray, win: tuple) -> pd.DataFrame:
    """Population means per type and signal over win before each onset (as q39 computes them for its trials)."""
    wm = window_means(sid, g, on, win)
    d = pd.DataFrame({f"{sig}_{ty}": wm[(sig, ty)] for sig in ("dff", "causal") for ty in TYPES})
    acc = {ty: [] for ty in TYPES}
    for t, f, subs in raw:
        v = Binner(t, f)(on, *win)
        for ty in TYPES:
            if (subs == ty).any():
                acc[ty].append(v[:, subs == ty])
    for ty in TYPES:
        d[f"raw_{ty}"] = np.nanmean(np.hstack(acc[ty]), axis=1) if acc[ty] else np.nan
    for sig in ("dff", "causal", "raw"):
        d[f"{sig}_Vip-Sst"] = d[f"{sig}_Vip"] - d[f"{sig}_Sst"]
    return d


def with_expected() -> pd.DataFrame:
    """q39's trials with the pre-change image and, per measure, the expected level (exp_) and the level relative to
    it (rel_)."""
    trials = pd.read_csv(OUT / "q39_catch_trials.csv", dtype={"mouse": str})
    neurons = pd.read_csv(FLASHES / "neurons.csv", dtype={"cell_uid": str})
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False)
    parts = []
    for sid, tt in trials.groupby("session_id", sort=False):
        s = fl[fl["session_id"] == sid].sort_values("slot").reset_index(drop=True)
        image = s["image_name"].to_numpy()
        slot_pos = pd.Series(np.arange(len(s)), index=s["slot"].to_numpy())
        start = s["start_time"].to_numpy(float)
        g = neurons[neurons["session_id"] == sid]
        has_raw = (REPO / "allen_visual_learning_data" / "raw_neuropil" / f"{sid}.npz").exists()
        raw = raw_planes(sid, g, start.min())["raw_all"] if has_raw else []
        ref = np.flatnonzero(event_masks(s)["shown"] & (s["slots_since_change"].to_numpy(float) >= MIN_SINCE))
        for wname, win in WINDOWS.items():
            expected = levels(sid, g, raw, start[ref], win).groupby(image[ref - 1]).mean()
            x = tt[tt["window"] == wname].copy()
            i = slot_pos.loc[x["slot"].to_numpy()].to_numpy()
            x["pre_image"] = image[i - 1]
            x["session_image"] = x["session_id"] + "|" + x["pre_image"].astype(str)
            for meas in MEASURES:
                x[f"exp_{meas}"] = expected[meas].reindex(x["pre_image"]).to_numpy(float)
                x[f"rel_{meas}"] = x[meas].to_numpy(float) - x[f"exp_{meas}"].to_numpy(float)
            parts.append(x)
    return pd.concat(parts, ignore_index=True)


def main() -> None:
    d = with_expected()
    out = []
    for model, extra in MODELS.items():
        for w, x in d.groupby("window", sort=False):
            for meas in MEASURES:
                c = {}
                for kind in ("go", "catch", "spontaneous"):
                    y = x[x["kind"] == kind]
                    for ctrl, col in (("none", meas), ("relative", f"rel_{meas}"), ("image", f"exp_{meas}")):
                        c[(kind, ctrl)] = y.groupby("mouse").apply(lambda q: pooled_coef(q, col, extra=extra),
                                                                   include_groups=False).dropna()
                    if kind != "catch":
                        c[(kind, "fixed")] = y.groupby("mouse").apply(
                            lambda q: pooled_coef(q, meas, extra=extra, fe="session_image"), include_groups=False).dropna()
                for ctrl in ("none", "relative", "image"):
                    c[("go minus catch", ctrl)] = (c[("go", ctrl)] - c[("catch", ctrl)]).dropna()
                for (kind, ctrl), per in c.items():
                    if len(per) >= 3:
                        a = across_mice(per)
                        out.append({"model": model, "window": w, "kind": kind, "image_control": ctrl, "measure": meas,
                                    "mean": a["mean"] * 1e3, "n_pos": a["n_pos"], "n_mice": a["n_mice"], "p": a["p"],
                                    "mouse_values": " ".join(f"{v * 1e3:+.1f}" for v in per)})
    o = pd.DataFrame(out)
    o.to_csv(OUT / "q42_state_images.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 50)
    print(f"trials: {d[d.window == '0.5 s'].groupby(['kind', 'outcome']).size().to_dict()}")
    print("outcome coefficient x1e3: none, relative to the image's typical level, the image's part, and with session x "
          "image fixed effects; all types and models in q42_state_images.csv")
    show = o[(o.model == "base") & o.measure.isin(["dff_Vip", "dff_Sst", "dff_Vip-Sst", "raw_Vip", "raw_Sst", "raw_Vip-Sst",
                                                    "causal_Vip-Sst"])]
    print(show.drop(columns="model").sort_values(["window", "kind", "measure", "image_control"])
          .round({"mean": 1, "p": 3}).to_string(index=False))
    hist = o[(o.model == "history") & (o.image_control == "relative") & o.kind.isin(["catch", "go"])
             & o.measure.isin(["dff_Sst", "raw_Sst", "raw_Vip-Sst", "dff_Vip-Sst"])]
    print("\nhistory model, relative to the image's typical level")
    print(hist.drop(columns="model").round({"mean": 1, "p": 3}).to_string(index=False))

    # signal detection by thirds and carry-over, on the state relative to the image's typical level
    rel = d[(d.window == "0.5 s") & d.kind.isin(["go", "catch"])].copy()
    for col in SDT_COLS:
        rel[col] = rel[f"rel_{col}"]
    sdt_by_thirds(rel, name="q42_sdt_thirds.csv")
    carryover(rel[rel.kind == "go"].copy())
    # the same by thirds of the image's typical level: are the images after which Sst is high and Vip low harder?
    img = d[(d.window == "0.5 s") & d.kind.isin(["go", "catch"])].copy()
    for col in SDT_COLS:
        img[col] = img[f"exp_{col}"]
    print("\nby thirds of the pre-change image's typical level instead:")
    sdt_by_thirds(img, name="q42_sdt_image_thirds.csv")

    rates = []
    go = d[(d["window"] == "0.5 s") & (d["kind"] == "go")].copy()
    for meas in ("raw_Vip", "raw_Sst", "raw_Vip-Sst", "dff_Vip", "dff_Sst"):
        go["centered"] = go.groupby("session_id")[meas].transform(lambda v: v - v.mean())
        for m, g in go.groupby("mouse"):
            per = g.groupby("pre_image").agg(hit=("outcome", "mean"), level=("centered", "mean"), n=("outcome", "size"))
            per = per[per["n"] >= 20]
            if len(per) >= 5:
                rates.append({"measure": meas, "mouse": m, "n_images": len(per),
                              "rho": stats.spearmanr(per["level"], per["hit"]).statistic})
    r = pd.DataFrame(rates)
    r.to_csv(OUT / "q42_image_rates.csv", index=False)
    print("\nacross images within mouse (go trials, [-0.5, 0)): rank correlation of an image's hit rate with the mean "
          "level before changes away from it")
    for meas, g in r.groupby("measure", sort=False):
        a = across_mice(np.arctanh(g.set_index("mouse")["rho"].clip(-0.99, 0.99)))
        print(f"  {meas:12s} {np.tanh(a['mean']):+.2f} ({a['n_pos']}/{a['n_mice']}, p = {a['p']:.3f}); per mouse "
              + " ".join(f"{v:+.2f}" for v in g["rho"]) + f"; images per mouse {g['n_images'].min()}-{g['n_images'].max()}")


if __name__ == "__main__":
    main()
