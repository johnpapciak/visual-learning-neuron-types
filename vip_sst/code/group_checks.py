#!/usr/bin/env python
"""Three checks that put this package next to the group's two other analyses of the same data: task 1 (the
subclass comparison: subclass_analysis.ipynb, results/neuron_features.csv) and task 2 (genes beyond the subclass
label: branch thilinabalasooriya-task-2).

1. group_chat.csv: is the Vip-Chat link independent of the mice it was found in?
   The link (Vip cells with more Chat show a larger growth of the response to skipped images from the first
   session with image set B to the later ones) was found in four mice: 788406, 790322, 800995 and 804363. The
   other two, 782149 and 800792, are new to it. Outcomes, per Vip cell, from the binned dF/F (b0-b5 are the
   six 0.125 s bins of a slot; a session needs MIN_SKIPS slots of a kind):
     om_resp    the original measure: mean over the skipped slot (0-0.75 s) minus the 0.5 s before it (b2-b5 of
                the slot before), over skipped slots between two ordinary repeats.
                Outcome: mean over the later B sessions (novel_B_repeat) minus the first B session.
     om_excess  the original baseline-free measure: b4-b5 (0.5-0.75 s) of those skipped slots minus b4-b5 of
                ordinary repeats between two ordinary repeats. Same outcome.
     om_task2   the measure of task 2's confirmatory test: mean over the skipped slot minus the 0.25 s before it
                (b4-b5 of the slot before), over all skipped slots that follow the slot before without a
                gap. Outcome: second OPHYS_4 session minus the first (task 2 left out the OPHYS_6 sessions,
                in which the mice almost stop licking).
   Approximations: every window is whole bins (the original averaged frames; task 2 interpolated dF/F to a
   0.05 s grid and averaged the grid points 0 to 0.70 s and -0.25 to -0.05 s). Cells and Chat are this
   package's (typed_cells.csv: tracked cells, gene_Chat = normalized HCR value); task 2 used HCR cells from
   another mapping table and log counts z-scored within mouse. In the six-mouse build 782149 has no typed cells
   in its first B session, so it has no outcome and the new set rests on 800792.
   Per mouse (at least MIN_CELLS cells): Spearman correlation of the outcome with Chat (form raw), and the
   same with the ranks of depth, GFP and total HCR counts regressed out of both ranks (form partial). Rows with
   mouse "pooled" combine a set of mice (discovery: the four; new: the two; all): mean Fisher z weighted by
   n - 3 (minus the number of covariates for partial), back-transformed. p: N_PERM shuffles of Chat among the
   Vip cells of the same mouse, two-sided; p_pos: one-sided for the predicted positive sign. Cells are the unit
   of this test (the original check pooled mice as random effects), and for the partial form the shuffle is
   approximate, because it also breaks the relation between Chat and the covariates. n_pos: mice with a
   positive correlation. A mouse without enough cells keeps a row with n_cells and the reason in `note`.

2. group_omission_measures.csv: the three "omission responses" on a common footing.
   Every measure uses the same slots (common.event_masks: clean skipped and shown slots), the same cells
   (population mean of a session's typed cells of a type, as in responses.py) and the same sessions; session
   values are averaged within mouse. Each window is the whole 0.125 s bins inside the analysis's own window,
   in seconds from the (expected) image onset; the column `window` states the bins used:
     task1_om     task 1's event response at a skipped image: dF/F, [0, 0.375) minus [-1, -0.125)
                  (task 1: 0 to 0.4 s minus -1.0 to -0.1 s)
     task2_om     task 2's omission response: dF/F, [0, 0.75) minus [-0.25, 0) (task 2's own windows)
     skip_excess  this package's measure: skipped minus shown over [0.375, 0.75), no baseline; events and dF/F
     task1_image  for reference, task 1's event response at a shown image: dF/F, windows as task1_om
   Rows: one per mouse, and mouse "all" with the mean across mice, n_mice, n_pos (mice above zero) and p
   (one-sample t, uncorrected). Stage "familiar_A -> novel_B_first" is the change within mouse.

3. group_sign_tests.csv: recount of task 1's across-mouse comparisons.
   Rebuilt from results/neuron_features.csv by the steps of task 1's notebook: typed inhibitory cells; an event
   response needs at least 5 valid events; a cell's value in a condition (session type) is its median over
   sessions; a cell's change is condition_b minus condition_a (cells with both); a mouse's change is the median
   over its cells; Wilcoxon signed-rank test across mice (at least 3), Benjamini-Hochberg over all comparisons (q).
   One row per comparison: n_mice, n_pos and n_neg (mice with a positive or negative change), median_diff
   (median of the mouse changes), p, q and p_min, the smallest p the exact two-sided test can give with that
   many mice (2 / 2^n_mice).

Inputs: derived/flashes/{flashes.csv, neurons.csv, arrays/<session>.npy, population.csv,
population_events.csv}, derived/typed_cells.csv, derived/sessions.csv, results/neuron_features.csv (repo root).
Outputs (vip_sst/results/):
  group_chat.csv               outcome, form, set, mouse, n_mice, n_cells, rho, n_pos, p, p_pos, note
  group_omission_measures.csv  measure, signal, window, subclass, stage, mouse, value, n_mice, n_pos, p
  group_sign_tests.csv         contrast, condition_a, condition_b, subclass, feature, n_mice, n_pos, n_neg,
                               median_diff, p, q, p_min
Usage: VL_DERIVED=<six-mouse derived folder> python vip_sst/code/group_checks.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CYCLE, DERIVED, FLASHES, REPO, STEP, SUBCLASSES, T, across_mice, save, window  # noqa: E402
from responses import load, session_traces  # noqa: E402

# Check 1
SEED, N_PERM = 0, 10000
SETS = {"discovery": ["788406", "790322", "800995", "804363"], "new": ["782149", "800792"]}
SETS["all"] = sorted(SETS["discovery"] + SETS["new"])
COVARIATES = ["depth_um", "gene_GFP", "hcr_total_counts"]
MIN_SKIPS, MIN_CELLS = 20, 15            # as in the original check: slots of a kind per session, cells per mouse
VALUES = ["om_resp", "om_excess", "om_task2"]
FIRST_B, LATER_B = "novel_B_first", "novel_B_repeat"
# Check 2: measure, signal, (trace, window) added, (trace, window) subtracted
MEASURES = [("task1_om", "dff", ("skipped", 0.0, 0.4), ("skipped", -1.0, -0.1)),
            ("task2_om", "dff", ("skipped", 0.0, 0.75), ("skipped", -0.25, 0.0)),
            ("skip_excess", "events", ("skip_minus_shown", 0.375, 0.75), None),
            ("skip_excess", "dff", ("skip_minus_shown", 0.375, 0.75), None),
            ("task1_image", "dff", ("shown", 0.0, 0.4), ("shown", -1.0, -0.1))]
OM_STAGES = ["familiar_A", FIRST_B, LATER_B]
CHANGE = ("familiar_A", FIRST_B)
# Check 3: task 1's events, features and contrasts (condition_a, condition_b)
T1_EVENTS = ["image_change", "repeated_image", "omitted_image", "hit", "miss"]
T1_FEATURES = ["mean_dff", *[f"{e}_response" for e in T1_EVENTS], "hit_minus_miss_response", "running_correlation"]
T1_CONTRASTS = {"Training A": ("TRAINING_3_images_A_10uL_reward", "TRAINING_4_images_A_training"),
                "Set B minus familiar A": ("OPHYS_1_images_A", "OPHYS_4_images_B"),
                "Extinction minus B": ("OPHYS_4_images_B", "OPHYS_6_images_B")}


# ------------------------------------------------------------------------------------------- 1. Vip-Chat
def level(x: np.ndarray, slots: np.ndarray, bins: slice) -> np.ndarray:
    """Per cell: mean over the chosen slots of x [slot, cell, bin] averaged over the chosen bins."""
    if slots.sum() < MIN_SKIPS:
        return np.full(x.shape[1], np.nan)
    return np.nanmean(x[slots][:, :, bins].mean(axis=2), axis=0)


def vip_session_values() -> pd.DataFrame:
    """One row per Vip cell and B session: om_resp, om_excess and om_task2 of that session (dF/F)."""
    fl = pd.read_csv(FLASHES / "flashes.csv", low_memory=False,
                     usecols=["session_id", "stage_group", "slot", "gap_before", "is_change", "omitted"])
    fl = fl[fl["stage_group"].isin([FIRST_B, LATER_B])].sort_values(["session_id", "slot"])
    neurons = pd.read_csv(FLASHES / "neurons.csv")
    neurons = neurons[neurons["hcr_subclass"] == "Vip"]
    ophys4 = pd.read_csv(DERIVED / "sessions.csv").set_index("session_id")["stage"] == "OPHYS_4"
    out = []
    for sid, f in fl.groupby("session_id"):
        nrn = neurons[neurons["session_id"] == sid]
        x = np.load(FLASHES / "arrays" / f"{sid}.npy")[:, nrn["neuron"].to_numpy(), :].astype(float)
        before = np.concatenate([np.full_like(x[:1], np.nan), x[:-1]])          # the slot before each slot
        om, ch = f["omitted"].to_numpy(bool), f["is_change"].to_numpy(bool)
        quiet = ~om & ~ch                                                         # an ordinary repeat
        between = np.r_[False, quiet[:-1]] & np.r_[quiet[1:], False]             # ordinary repeats either side
        joined = np.abs(f["gap_before"].to_numpy(float) - CYCLE) < 0.05          # the slot before ends at this onset
        skip, skip_all, repeat = om & between & joined, om & joined, quiet & between
        out.append(pd.DataFrame({
            "cell_uid": nrn["cell_uid"].to_numpy(), "stage": f["stage_group"].iloc[0], "ophys4": ophys4[sid],
            "om_resp": level(x, skip, slice(0, 6)) - level(before, skip, slice(2, 6)),
            "om_excess": level(x, skip, slice(4, 6)) - level(x, repeat, slice(4, 6)),
            "om_task2": level(x, skip_all, slice(0, 6)) - level(before, skip_all, slice(4, 6))}))
    return pd.concat(out, ignore_index=True)


def spearman(x: np.ndarray, y: np.ndarray, covs: np.ndarray, idx: np.ndarray) -> tuple[float, np.ndarray]:
    """Spearman correlation of x and y with the ranks of the covariates (columns of covs; none gives the plain
    correlation) regressed out of both ranks: for x as given, and for x shuffled by each row of idx."""
    q = np.linalg.qr(np.column_stack([np.ones(len(x))] + [stats.rankdata(c) for c in covs.T]))[0]

    def resid(r: np.ndarray) -> np.ndarray:       # r (or its rows) without the part explained by q, unit length
        r = r - (r @ q) @ q.T
        return r / np.linalg.norm(r, axis=-1, keepdims=True)
    rx, ry = stats.rankdata(x), resid(stats.rankdata(y))
    return float(resid(rx) @ ry), resid(rx[idx]) @ ry


def pool(rho: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Correlations of several mice (last axis) as one: weighted mean of Fisher z, back-transformed."""
    return np.tanh((np.arctanh(np.clip(rho, -0.999, 0.999)) * w).sum(axis=-1) / w.sum())


def perm_p(rho: float, shuffled: np.ndarray) -> dict:
    """Two-sided and one-sided (positive) permutation p of rho against its shuffled values."""
    return {"p": (1 + (np.abs(shuffled) >= abs(rho) - 1e-12).sum()) / (1 + len(shuffled)),
            "p_pos": (1 + (shuffled >= rho - 1e-12).sum()) / (1 + len(shuffled))}


def chat_table() -> pd.DataFrame:
    v = vip_session_values()
    v.loc[~v["ophys4"], "om_task2"] = np.nan                    # task 2's outcome: the two OPHYS_4 sessions only
    stage = v.groupby(["cell_uid", "stage"])[VALUES].mean().unstack("stage")     # a cell's mean over its sessions
    typed = pd.read_csv(DERIVED / "typed_cells.csv", dtype={"subject_id": str})
    vip = typed[typed["hcr_subclass"] == "Vip"].set_index("cell_uid")
    set_of = {m: name for name in ("discovery", "new") for m in SETS[name]}
    rows = []
    for k, outcome in enumerate(VALUES):
        d = vip.assign(first=stage[outcome][FIRST_B], later=stage[outcome][LATER_B])   # aligned on cell_uid
        d["change"] = d["later"] - d["first"]
        res = {}                                                 # (form, mouse): n, rho, shuffled rho, weight
        for mouse, g in d.groupby("subject_id"):
            ok = g.dropna(subset=["change", "gene_Chat", *COVARIATES])
            key = {"outcome": outcome, "set": set_of[mouse], "mouse": mouse, "n_cells": len(ok)}
            if len(ok) < MIN_CELLS:
                note = (f"{g['first'].notna().sum()} Vip cells with a value in the first B session, "
                        f"{g['later'].notna().sum()} later, {len(ok)} with both")
                rows += [{**key, "form": form, "note": note} for form in ("raw", "partial")]
                continue
            rng = np.random.default_rng([SEED, k, int(mouse)])
            idx = rng.permuted(np.tile(np.arange(len(ok)), (N_PERM, 1)), axis=1)
            for form, covs in (("raw", []), ("partial", [c for c in COVARIATES if ok[c].nunique() > 1])):
                rho, shuffled = spearman(ok["gene_Chat"].to_numpy(), ok["change"].to_numpy(),
                                         ok[covs].to_numpy(float), idx)
                res[form, mouse] = (len(ok), rho, shuffled, len(ok) - 3 - len(covs))
                rows.append({**key, "form": form, "rho": rho, **perm_p(rho, shuffled)})
        for form in ("raw", "partial"):
            for name, mice in SETS.items():
                have = [m for m in mice if (form, m) in res]
                key = {"outcome": outcome, "form": form, "set": name, "mouse": "pooled", "n_mice": len(have),
                       "n_cells": sum(res[form, m][0] for m in have),
                       "note": "; ".join(f"no value for {m}" for m in mice if m not in have)}
                if have:
                    w = np.array([res[form, m][3] for m in have], float)
                    rho = np.array([res[form, m][1] for m in have])
                    shuffled = pool(np.column_stack([res[form, m][2] for m in have]), w)
                    key.update(rho=pool(rho, w), n_pos=int((rho > 0).sum()), **perm_p(pool(rho, w), shuffled))
                rows.append(key)
    out = pd.DataFrame(rows).astype({"n_mice": "Int64", "n_pos": "Int64"})
    return out[["outcome", "form", "set", "mouse", "n_mice", "n_cells", "rho", "n_pos", "p", "p_pos", "note"]]


# ------------------------------------------------------------------------------ 2. omission measures
def omission_measures() -> pd.DataFrame:
    idx = ["event", "subclass", "stage_group", "subject_id", "session_id"]
    traces = {s: session_traces(load(s)).set_index(idx) for s in ("dff", "events")}   # mean trace per session

    def part(signal: str, event: str, a: float, b: float) -> tuple[pd.Series, str]:
        """Per session: the event's mean trace over the bins inside [a, b), and those bins as text."""
        m = window(a, b)
        name = event.replace("skip_minus_shown", "skipped - shown")
        return traces[signal].loc[event].loc[:, m].mean(axis=1), f"{name} [{T[m][0]:g}, {T[m][-1] + STEP:g})"
    rows = []
    for measure, signal, plus, minus in MEASURES:
        val, text = part(signal, *plus)
        if minus:
            base, base_text = part(signal, *minus)
            val, text = val - base, f"{text} - {base_text}"
        mice = val.groupby(level=["subclass", "stage_group", "subject_id"]).mean().unstack("stage_group")[OM_STAGES]
        mice[" -> ".join(CHANGE)] = mice[CHANGE[1]] - mice[CHANGE[0]]
        key = {"measure": measure, "signal": signal, "window": text}
        for sub in SUBCLASSES:
            for stage in mice.columns:
                v = mice.loc[sub, stage].dropna()
                rows += [{**key, "subclass": sub, "stage": stage, "mouse": m, "value": x} for m, x in v.items()]
                a = across_mice(v)
                rows.append({**key, "subclass": sub, "stage": stage, "mouse": "all", "value": a["mean"],
                             "n_mice": a["n_mice"], "n_pos": a["n_pos"], "p": a["p"]})
    return pd.DataFrame(rows).astype({"n_mice": "Int64", "n_pos": "Int64"})


# ------------------------------------------------------------------------------------ 3. sign tests
def sign_tests() -> pd.DataFrame:
    d = pd.read_csv(REPO / "results" / "neuron_features.csv", low_memory=False)
    d = d[d["inhibitory_subclass"].isin(SUBCLASSES) & (d["cell_class"] == "inhibitory")].copy()
    for e in T1_EVENTS:
        d[f"{e}_response"] = d[f"{e}_response"].where(d[f"n_valid_{e}"] >= 5)
    d["hit_minus_miss_response"] = d["hit_response"] - d["miss_response"]
    cell = d.groupby(["session_type", "inhibitory_subclass", "mouse_id", "neuron_id"])[T1_FEATURES].median()
    rows = []
    for contrast, (a, b) in T1_CONTRASTS.items():
        change = (cell.loc[b] - cell.loc[a]).groupby(level=["inhibitory_subclass", "mouse_id"]).median()
        for sub in SUBCLASSES:
            for feature in T1_FEATURES:
                v = change.loc[sub, feature].dropna()               # one value per mouse
                if len(v) >= 3 and v.abs().sum() > 0:
                    rows.append({"contrast": contrast, "condition_a": a, "condition_b": b, "subclass": sub,
                                 "feature": feature, "n_mice": len(v), "n_pos": int((v > 0).sum()),
                                 "n_neg": int((v < 0).sum()), "median_diff": v.median(),
                                 "p": stats.wilcoxon(v).pvalue, "p_min": 2.0 ** (1 - len(v))})
    res = pd.DataFrame(rows)
    res["q"] = stats.false_discovery_control(res["p"])
    return res[["contrast", "condition_a", "condition_b", "subclass", "feature", "n_mice", "n_pos", "n_neg",
                "median_diff", "p", "q", "p_min"]]


def main() -> None:
    pd.set_option("display.width", 200)
    chat = chat_table()
    save(chat, "group_chat")
    print(chat[chat["mouse"] == "pooled"].drop(columns="mouse").to_string(index=False))

    om = omission_measures()
    save(om, "group_omission_measures")
    show = om[(om["mouse"] == "all") & om["stage"].isin(["familiar_A", " -> ".join(CHANGE)])]
    print(show.drop(columns=["window", "mouse"]).to_string(index=False))

    tests = sign_tests()
    save(tests, "group_sign_tests")
    six = tests[tests["n_mice"] == 6]
    same = six[(six["n_pos"] == 6) | (six["n_neg"] == 6)]
    print(f"{len(tests)} comparisons, smallest p {tests['p'].min():.5f}, smallest q {tests['q'].min():.3f}; "
          f"{len(six)} with six mice, {len(same)} of them with one sign in all six:")
    print(same[["contrast", "subclass", "feature", "n_pos", "median_diff", "p", "q"]].to_string(index=False))
    med = tests.pivot(index=["subclass", "feature"], columns="contrast", values="median_diff")
    ba, ext = med["Set B minus familiar A"], med["Extinction minus B"]
    print(f"Extinction minus B against Set B minus familiar A, same subclass and feature: "
          f"{int((ba * ext < 0).sum())} of {int((ba * ext).notna().sum())} median changes have opposite signs")


if __name__ == "__main__":
    main()
