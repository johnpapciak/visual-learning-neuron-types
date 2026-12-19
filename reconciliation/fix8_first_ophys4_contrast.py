"""Task 1 fix 8: the "Set B minus familiar A" within-neuron contrast with only the FIRST OPHYS_4 session.

Reproduces the logic of subclass_analysis.ipynb cells 3 and 11 (typed soma cells, >= 5 valid events per measure,
per-cell median within a condition, paired deltas, per-mouse median delta, Wilcoxon signed-rank across mice, BH over
the full family of contrast x feature x subclass tests). It runs it twice:
  pooled -- as in the notebook: set B = both OPHYS_4 sessions (median across them)
  first  -- set B = each mouse's first OPHYS_4 session only (project definition of "novel B")
Familiar A is both OPHYS_1 sessions in both versions, as in the notebook. The other two contrasts (Training A,
Extinction minus B) are recomputed unchanged so the BH family matches the notebook's 92 tests.

Reads only results/neuron_features.csv. Writes reconciliation/fix8_first_ophys4_contrast.csv.
Run from the repo root:  python reconciliation/fix8_first_ophys4_contrast.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "reconciliation" / "fix8_first_ophys4_contrast.csv"

key = ["mouse_id", "neuron_id"]
group = ["mouse_id", "session_type", "inhibitory_subclass", "neuron_id"]
types = ["Pvalb", "Sst", "Vip", "Lamp5"]
events = ["image_change", "repeated_image", "omitted_image", "hit", "miss"]
features = ["mean_dff", *[e + "_response" for e in events], "hit_minus_miss_response", "running_correlation"]
familiar, novel, extinction = "OPHYS_1_images_A", "OPHYS_4_images_B", "OPHYS_6_images_B"

d = pd.read_csv(ROOT / "results" / "neuron_features.csv", low_memory=False)
typed = d[d.inhibitory_subclass.isin(types) & d.cell_class.eq("inhibitory")].copy()
for e in events:                                   # cell 3, measurements(5)
    typed[e + "_response"] = typed[e + "_response"].where(typed["n_valid_" + e] >= 5)
typed["hit_minus_miss_response"] = typed.hit_response - typed.miss_response

# First OPHYS_4 session per mouse (session_id sorts by mouse, then acquisition date and time)
o4 = typed[typed.session_type.eq(novel)].drop_duplicates("session_id")[["mouse_id", "session_id"]]
first_o4 = set(o4.sort_values("session_id").drop_duplicates("mouse_id").session_id)
typed["session_type_first"] = typed.session_type.where(
    ~typed.session_type.eq(novel) | typed.session_id.isin(first_o4), novel + "_second")


def aggregate(frame, type_col):
    g = frame.assign(session_type=frame[type_col])
    return g.groupby(group)[features].median().reset_index()


def mouse_tests(a, label):
    contrasts = {"Training A": ("TRAINING_3_images_A_10uL_reward", "TRAINING_4_images_A_training"),
                 "Set B minus familiar A": (familiar, novel), "Extinction minus B": (novel, extinction)}
    paired = []
    for name, (before, after) in contrasts.items():
        idx = key + ["inhibitory_subclass"]
        e = a[a.session_type == before].set_index(idx)[features]
        l = a[a.session_type == after].set_index(idx)[features]
        shared = e.index.intersection(l.index)
        paired.append((l.loc[shared] - e.loc[shared]).reset_index().assign(session_type=name))
    delta = pd.concat(paired)
    within = delta.melt(group, features, var_name="feature").dropna(subset=["value"]).groupby(
        ["session_type", "feature", "inhibitory_subclass", "mouse_id"]).value.agg(n_paired="count", change="median")
    rows = []
    for ids, g in within.groupby(level=[0, 1, 2]):
        if len(g) >= 3 and g.change.abs().sum() > 0:
            rows.append([*ids, len(g), g.n_paired.sum(), g.change.median(), int((g.change > 0).sum()),
                         int((g.change < 0).sum()), stats.wilcoxon(g.change).pvalue])
    t = pd.DataFrame(rows, columns=["contrast", "feature", "subclass", "mice", "paired_cells",
                                    "median_mouse_change", "mice_up", "mice_down", "p"])
    t["q"] = stats.false_discovery_control(t.p)
    return t.assign(version=label)


pooled = mouse_tests(aggregate(typed, "session_type"), "pooled (both OPHYS_4)")
first = mouse_tests(aggregate(typed, "session_type_first"), "first OPHYS_4 only")
both = pd.concat([pooled, first], ignore_index=True)
both.to_csv(OUT, index=False)

# Comparison for the A -> B contrast
ab = both[both.contrast.eq("Set B minus familiar A")]
w = ab.pivot_table(index=["feature", "subclass"], columns="version",
                   values=["median_mouse_change", "mice_up", "mice_down", "mice", "q"], aggfunc="first")
P, F = "pooled (both OPHYS_4)", "first OPHYS_4 only"
cmp = pd.DataFrame({
    "mice": w[("mice", F)].astype(int),
    "pooled_change": w[("median_mouse_change", P)], "first_change": w[("median_mouse_change", F)],
    "pooled_up_down": w[("mice_up", P)].astype(int).astype(str) + "/" + w[("mice_down", P)].astype(int).astype(str),
    "first_up_down": w[("mice_up", F)].astype(int).astype(str) + "/" + w[("mice_down", F)].astype(int).astype(str),
    "pooled_q": w[("q", P)], "first_q": w[("q", F)]})
cmp["sign_flip"] = np.sign(cmp.pooled_change) != np.sign(cmp.first_change)
allsame = lambda s: s.str.split("/").map(lambda x: x[0] == "0" or x[1] == "0")
cmp["pooled_all_mice_same_sign"] = allsame(cmp.pooled_up_down)
cmp["first_all_mice_same_sign"] = allsame(cmp.first_up_down)
pd.set_option("display.width", 200)
print(f"Tests per version: {len(pooled)} (notebook: 92). Passing BH: pooled {int((pooled.q < .05).sum())}, "
      f"first-only {int((first.q < .05).sum())}.")
print("\nSet B minus familiar A, per subclass and feature:")
print(cmp.round(4).to_string())
print(f"\nSign flips between versions: {int(cmp.sign_flip.sum())} of {len(cmp)}.")
print(f"All-mice-same-sign comparisons: pooled {int(cmp.pooled_all_mice_same_sign.sum())}, "
      f"first-only {int(cmp.first_all_mice_same_sign.sum())}.")
