#!/usr/bin/env python
"""Can a cell's molecular type be read from its activity in one session, well enough to type the cells of mice that
were never typed?

Our six mice are the project's only ones with HCR cell typing; the same project holds 21 more mice of the same line
(q139) whose cells cannot be typed. The line labels inhibitory cells (by HCR, 3.4% of the confidently labeled rows
are called excitatory and 2.9% ambiguous; they are in the class "other"). If a classifier trained on the typed mice
recognizes a held-out typed mouse's Vip, Sst, Pvalb and Lamp5 cells from one session's features, it can assign
putative types in the untyped mice, and results found in five or six typed mice can be tested once, with frozen
code, on mice that played no part in finding them.

Rows: somatic ROIs (is_soma) of image-task sessions (kind "task_images": TRAINING_3-5 and OPHYS), one row per ROI
and session, from cell_sessions.csv. Features, none of which uses a trial's outcome: the plane's depth; and, as
percentile ranks within the session (robust to a session's scale), the ROI's shape (radius, npix, aspect_ratio,
compact, solidity, soma_probability), its ongoing activity (task_dff_mean, task_event_mean, task_active_frac,
dff_p99, run_corr) and its mean responses (change_resp, change_resp_t, prechange_resp, change_minus_prechange,
repeat_resp, omission_resp, image_sparseness, change_event_resp). Classes: Vip, Sst, Pvalb, Lamp5 and "other"
(confidently labeled cells of any other kind). Model: sklearn's HistGradientBoostingClassifier with balanced class
weights (150 iterations, learning rate 0.06, early stopping off, so that nothing in the fit depends on a seed),
trained on the confidently labeled rows only. (Until the forty-third review the fit used sklearn's default early
stopping, which holds out a random tenth of the rows and stopped after 115 to 166 iterations: the seed then decided
about a fifth of the cells called Sst.) A ROI is typed only inside the range the model was trained on: its dff_p99
and task_dff_mean (absolute dF/F scales, which the ranks hide) must lie between the 0.5th and 99.5th percentiles of
the training rows, and its plane's depth between their shallowest and deepest (trees do not extrapolate). (The scale
rule was added after the first check on the typed mice, q143: of their 1,357 never-typed ROIs called Sst, 248 (18%)
had a dff_p99 above the training rows' 99.5th percentile (2.8), up to 23 times it, ROIs whose dF/F is not on the
typed cells' scale and which then dominate a population mean; the depth rule in the forty-third review. Both were
set on the typed mice, before any untyped mouse's activity was analyzed.)

validate  leave one typed mouse out: for each held-out mouse, the area under the ROC curve of each type among its
          labeled rows, and the precision and recall of "probability above THRESHOLD" (0.8, set here on the typed
          mice, before any untyped mouse's features existed); also the probabilities of every somatic ROI of the
          held-out mouse, labeled or not (output/q142_lomo_probs.csv.gz).
six       writes two datasets in the layout the analysis package reads (VL_DERIVED): putative_six (every somatic
          ROI typed by the model that never saw its mouse) and putative_six_newcells (the same, without any
          ROI-session that has an HCR label; no typed analysis used these ROI-sessions, though in the sessions that
          have no ROI-to-HCR mapping some of them are cells typed in other sessions).
more      types the untyped mice (derived/more_vgat, after its featurize and assemble steps) with the model trained
          on all typed mice, and writes the dataset putative_more.
In a written dataset each ROI of each session is its own "cell" (cell_uid = roi_uid; untyped mice have no tracking
across sessions), typed_cells.csv holds the ROIs whose largest probability exceeds THRESHOLD, condensed/ is a link
to the source's, and typing_summary.csv gives per mouse, without any trial's outcome, the share of somatic ROIs
inside the training range, the share typed, the share of the typed called Sst and the putative Sst cells per
session (q143 applies preset acceptance bounds to these). Writing a dataset removes its flash tables; the package's
own `build_data.py flashes` step then builds them for the new typing.

Result (2026-12-12; the pipeline verified by the forty-third review, verify43/, before the classifier was frozen;
the numbers here are the frozen classifier's): validate, six typed mice, 15,526 confidently labeled rows of 79
image-task sessions (44,131 somatic ROI rows). Held-out-mouse area under the ROC curve, pooled: Vip 0.922, Sst 0.905,
Pvalb 0.946, Lamp5 0.913. At probability above 0.8 and inside the training range: Vip precision 0.867 (recall
0.388), Sst 0.841 (0.408), Pvalb 0.890 (0.587), Lamp5 0.839 (0.457); see q142_lomo.csv for each held-out mouse (Sst
precision 0.73 to 0.97, recall 0.36 to 0.58). Those called Sst are 455 Sst, 51 Pvalb, 18 Lamp5 and 17 others; those
called Vip 1,787 Vip, 180 unlabeled-type ("none"), 48 Lamp5 and 46 others. Inside the training range: 97.8% of the
confidently labeled rows and 93.7% of the other somatic ROIs. Per session a median of 21 putative Sst, 65 Vip, 116
Pvalb and 51 Lamp5 cells over all somatic ROIs, a third to a half of them with a confident HCR label. Per held-out
mouse: 93.6 to 97.2% of somatic ROIs inside the range, 43.5 to 47.3% typed, 7.4 to 9.2% of the typed called Sst, at
least 7 putative Sst cells in every session. six: putative_six 19,933 typed ROI-sessions (Sst 1,670),
putative_six_newcells 11,447 (Sst 1,100).
The review (with the earlier fit, which differed in about a fifth of the cells called Sst but not in any pooled
measure): no feature uses a trial's outcome and nothing of the held-out mouse enters its model. The probability is
overconfident below 0.95 (of the rows with an Sst probability of 0.8-0.9, 68% are Sst; 0.9-0.95, 77%; above, 94%).
The Sst call is less precise in TRAINING_3-5 sessions, which have no omissions (precision 0.81, recall 0.34;
TRAINING_3 alone 0.76), than in OPHYS sessions (0.87, 0.48). Precision is measured only among HCR-labeled cells.
Among never-typed ROIs it is estimated: the labeled precision of the Sst call reweighted to their features is 0.84
(95% CI 0.74-0.91); a never-typed ROI called Sst is called Sst again in its other sessions about as often (0.56) as
an HCR-confirmed call (0.66; a refuted call 0.17), which puts the share of Sst-like cells at 0.80 (0.62-0.99); and
their trial-to-trial fluctuations and image profiles, which the classifier never saw, follow the HCR-typed Sst
population (0.74-0.82 by the same reasoning; one noise-sensitive measure 0.50). For the Vip and Lamp5 calls the
class mix implied for never-typed ROIs would put the precision near 0.65 and 0.57, a rough estimate. more: see q143.

Output: vip_sst/followup/output/q142_lomo.csv, q142_lomo_probs.csv.gz; datasets under
allen_visual_learning_data/derived/
Usage: VL_DERIVED=.../derived/six_mice python vip_sst/followup/q142_functional_typing.py validate|six|more
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "vip_sst" / "code"))
from common import DERIVED, REPO  # noqa: E402

OUT = HERE / "output"
ROOT = REPO / "allen_visual_learning_data" / "derived"
MORE = ROOT / "more_vgat"
SHAPE = ["radius", "npix", "aspect_ratio", "compact", "solidity", "soma_probability"]
ONGOING = ["task_dff_mean", "task_event_mean", "task_active_frac", "dff_p99", "run_corr"]
RESPONSE = ["change_resp", "change_resp_t", "prechange_resp", "change_minus_prechange", "repeat_resp", "omission_resp",
            "image_sparseness", "change_event_resp"]
FEATURES = ["depth_um"] + [f"r_{c}" for c in SHAPE + ONGOING + RESPONSE]
TYPES = ["Vip", "Sst", "Pvalb", "Lamp5"]
THRESHOLD = 0.8
DOMAIN = ["dff_p99", "task_dff_mean"]      # absolute scales that must lie inside the training rows' range
DOMAIN_Q = (0.005, 0.995)                  # (the depth must lie between the training rows' smallest and largest)


def rows(path: Path) -> pd.DataFrame:
    """The somatic ROIs of image-task sessions, with the features and the class of the confidently labeled ones."""
    cs = pd.read_csv(path / "cell_sessions.csv", low_memory=False, dtype={"subject_id": str})
    cs = cs[(cs["kind"] == "task_images") & cs["is_soma"].astype("boolean").fillna(False)].copy()
    for c in SHAPE + ONGOING + RESPONSE:
        cs[f"r_{c}"] = cs.groupby("session_id")[c].rank(pct=True)
    if "label_confident" not in cs:                         # an untyped dataset: no label columns at all
        cs["label_confident"], cs["hcr_subclass"] = False, None
    conf = cs["label_confident"].astype("boolean").fillna(False)
    cs["y"] = np.where(conf, np.where(cs["hcr_subclass"].isin(TYPES), cs["hcr_subclass"], "other"), None)
    return cs


def fit(train: pd.DataFrame) -> tuple[HistGradientBoostingClassifier, dict]:
    """The model and the training rows' range of the absolute scales."""
    clf = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.06, class_weight="balanced",
                                         early_stopping=False, random_state=0)
    bounds = {c: tuple(train[c].quantile(list(DOMAIN_Q))) for c in DOMAIN}
    bounds["depth_um"] = (train["depth_um"].min(), train["depth_um"].max())
    return clf.fit(train[FEATURES], train["y"]), bounds


def probabilities(model: tuple[HistGradientBoostingClassifier, dict], d: pd.DataFrame) -> pd.DataFrame:
    clf, bounds = model
    p = pd.DataFrame(clf.predict_proba(d[FEATURES]), columns=[f"p_{c}" for c in clf.classes_], index=d.index)
    best = p[[f"p_{t}" for t in TYPES]]
    p["in_domain"] = np.logical_and.reduce([d[c].between(lo, hi).to_numpy() for c, (lo, hi) in bounds.items()])
    p["putative"] = np.where(p["in_domain"] & (best.max(axis=1) > THRESHOLD), best.idxmax(axis=1).str[2:], None)
    return p


def lomo(cs: pd.DataFrame) -> pd.DataFrame:
    """Every somatic ROI's probabilities from the model trained without its mouse."""
    lab = cs[cs["y"].notna()]
    parts = [probabilities(fit(lab[lab["subject_id"] != m]), cs[cs["subject_id"] == m])
             for m in sorted(lab["subject_id"].unique())]
    return cs.join(pd.concat(parts))


def validate() -> None:
    d = lomo(rows(DERIVED))
    d[["session_id", "subject_id", "roi_uid", "hcr_subclass", "y", *[f"p_{t}" for t in TYPES], "p_other", "in_domain",
       "putative"]].to_csv(OUT / "q142_lomo_probs.csv.gz", index=False)
    lab = d[d["y"].notna()]
    out = []
    for m, g in [("all", lab), *lab.groupby("subject_id")]:
        for t in TYPES:
            y, p = (g["y"] == t).to_numpy(), g[f"p_{t}"].to_numpy()
            sel = (g["putative"] == t).to_numpy()
            out.append({"held-out mouse": m, "type": t, "labeled rows": len(g), "of the type": int(y.sum()),
                        "auc": roc_auc_score(y, p), "selected": int(sel.sum()),
                        "precision": y[sel].mean() if sel.any() else np.nan, "recall": sel[y].mean()})
    r = pd.DataFrame(out)
    r.to_csv(OUT / "q142_lomo.csv", index=False)
    pd.set_option("display.width", 200)
    print(f"{len(lab)} confidently labeled rows of {lab['subject_id'].nunique()} mice; {len(d)} somatic ROI rows of "
          f"{d['session_id'].nunique()} image-task sessions; threshold {THRESHOLD}")
    print(r.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    per = d.groupby("session_id")["putative"].value_counts().unstack(fill_value=0)
    print("putative cells per session over all somatic ROIs (median):", per.median().round(0).to_dict())
    print("inside the training range: labeled rows", round(lab["in_domain"].mean(), 3), "| unlabeled somatic ROIs",
          round(d.loc[d["y"].isna(), "in_domain"].mean(), 3))
    print("of the putative cells, the share with a confident HCR label:",
          d[d["putative"].notna()].groupby("putative")["y"].apply(lambda v: v.notna().mean()).round(2).to_dict())
    for t in TYPES:
        print(f"selected as {t}, true labels:", lab.loc[lab["putative"] == t, "hcr_subclass"].value_counts().to_dict())
    print("per held-out mouse, every somatic ROI:")
    print(summary(d).to_string(float_format=lambda v: f"{v:.3f}"))
    print("iterations of the fits:", [int(probabilities.__globals__["fit"](lab[lab["subject_id"] != m])[0].n_iter_)
                                      for m in sorted(lab["subject_id"].unique())[:1]], "(early stopping off)")


def summary(d: pd.DataFrame) -> pd.DataFrame:
    """Per mouse, without any trial's outcome: sessions, somatic ROI rows, the share inside the training range, the
    share typed, the share of the typed called Sst, and the median and smallest number of putative Sst per session."""
    sst = (d["putative"] == "Sst").groupby([d["subject_id"], d["session_id"]]).sum()
    g = d.groupby("subject_id")
    return pd.DataFrame({"sessions": g["session_id"].nunique(), "rois": g.size(),
                         "in_range": g["in_domain"].mean(), "typed": g["putative"].apply(lambda v: v.notna().mean()),
                         "sst_of_typed": g["putative"].apply(lambda v: (v == "Sst").sum() / max(v.notna().sum(), 1)),
                         "sst_per_session_median": sst.groupby("subject_id").median(),
                         "sst_per_session_min": sst.groupby("subject_id").min()})


def write_dataset(source: Path, typed: pd.DataFrame, name: str) -> None:
    """A dataset the package reads: each ROI-session its own cell, typed_cells.csv = the putatively typed ROIs."""
    target = ROOT / name
    target.mkdir(exist_ok=True)
    cs = pd.read_csv(source / "cell_sessions.csv", low_memory=False, dtype={"subject_id": str})
    cs["cell_uid"] = cs["roi_uid"]
    cs.to_csv(target / "cell_sessions.csv", index=False)
    t = typed[typed["putative"].notna()]
    t = t.assign(cell_uid=t["roi_uid"], hcr_subclass=t["putative"])
    t[["cell_uid", "subject_id", "session_id", "roi_uid", "plane", "depth_um", "hcr_subclass",
       *[f"p_{c}" for c in TYPES]]].to_csv(target / "typed_cells.csv", index=False)
    for f in ("condensed", "sessions.csv", "session_manifest.csv"):
        link = target / f
        if not link.exists() and not link.is_symlink():
            os.symlink((source / f).resolve(), link)
    summary(typed).to_csv(target / "typing_summary.csv")
    shutil.rmtree(target / "flashes", ignore_errors=True)   # flash tables of an earlier typing must not survive
    print(f"{name}: {len(t)} putatively typed ROI-sessions of {t['subject_id'].nunique()} mice, "
          f"{t['session_id'].nunique()} sessions; by type {t['hcr_subclass'].value_counts().to_dict()}")


def main() -> None:
    step = sys.argv[1]
    if step == "validate":
        validate()
    elif step == "six":
        d = lomo(rows(DERIVED))
        write_dataset(DERIVED, d, "putative_six")
        full = pd.read_csv(DERIVED / "cell_sessions.csv", low_memory=False, usecols=["roi_uid", "has_label"])
        labeled = set(full.loc[full["has_label"].astype("boolean").fillna(False), "roi_uid"])
        write_dataset(DERIVED, d[~d["roi_uid"].isin(labeled)], "putative_six_newcells")
    elif step == "more":
        train = rows(DERIVED)
        new = rows(MORE)
        assert new["plane"].str.startswith("VISp").all(), "a plane outside VISp: the typed mice have none"
        new = new.join(probabilities(fit(train[train["y"].notna()]), new))
        new[["session_id", "subject_id", "roi_uid", "depth_um", *[f"p_{t}" for t in TYPES], "p_other", "in_domain",
             "putative"]].to_csv(OUT / "q142_more_probs.csv.gz", index=False)
        print("inside the training range:", round(new["in_domain"].mean(), 3))
        write_dataset(MORE, new, "putative_more")
        print("per untyped mouse, every somatic ROI (q143 applies its preset acceptance bounds to these):")
        print(summary(new).to_string(float_format=lambda v: f"{v:.3f}"))
        per = new.groupby("session_id")["putative"].value_counts().unstack(fill_value=0)
        print("putative cells per session (median):", per.median().round(0).to_dict(),
              "| share of somatic ROIs typed:", round(new["putative"].notna().mean(), 3))
        ref = lomo(train)
        print("typed mice, same threshold (held-out models): share typed", round(ref["putative"].notna().mean(), 3),
              "| composition", ref["putative"].value_counts(normalize=True).round(3).to_dict())
        print("untyped mice composition", new["putative"].value_counts(normalize=True).round(3).to_dict())
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
