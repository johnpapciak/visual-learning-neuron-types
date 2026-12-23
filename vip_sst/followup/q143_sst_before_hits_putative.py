#!/usr/bin/env python
"""Is Sst lower before detected changes in cells and mice that no typed analysis ever used?

Results 24, 26 and 28 (verified): in the six HCR-typed mice the Sst cells' activity over the 0.5 s before a change
is lower before hits than before misses, within the image that was repeating (q39_catch_state.py, q42_state_images.py;
dF/F with a fixed effect for each session x pre-change image: -29, 0/6 mice above zero, p = 0.019; causal estimate
-7.3, 0/6, p = 0.003). The Allen Sst imaging mice and the optotagged Sst units could not test it (results 48, 50).
q142 types cells from one session's features, validated across the typed mice, so the result can be tested on

  putative_six_newcells   the six mice's own somatic ROIs that have NO HCR label (never part of result 24), typed by
                          the model that never saw their mouse: a check that putative types carry the effect;
  putative_six            the same over every somatic ROI (a consistency check; these overlap result 24's cells);
  putative_more           the project's other mice (q139), typed by the model trained on the six: the replication.

This script changes nothing in q39 and q42: it runs their main() on the dataset VL_DERIVED points to (the putative
types stand in for the HCR ones in the flash tables q142 and the package's flashes step wrote) and sends their
outputs to output/q143/<dataset>/, so the verified six-mouse outputs are not touched. It first checks that the flash
tables are those of the current typing (q39 reads flashes/neurons.csv, not typed_cells.csv). Between q39 and q42 it
applies the inclusion rules below to q39's trial table (the unfiltered table is kept as q39_catch_trials_all.csv;
q39's own summary table is over every session and is not used). Raw fluorescence was extracted only for the
HCR-typed cells: in putative_six_newcells, and in any dataset of untyped mice, q39's raw columns are empty and its
two side analyses that need them (hit rate by thirds of the raw state, and the state's carry-over) are skipped with
a note; in putative_six the putative cells that also have an HCR label have raw traces, so the raw columns and the
two side analyses there describe that subset under its putative label and are not to be used.

Preset for the untyped mice (2026-12-11; completed on 2026-12-12 after the forty-third review and amended after its
follow-up, which checked this implementation. The amendments came after q142's `more` step had typed the untyped mice
and its outcome-free summary had been read (13 mice with image sessions; one, 785054, outside the Sst bound below,
which was already in the code), and before this script was run on them. No trial outcome of an untyped mouse had
been analyzed. There is one test; everything else is descriptive.)
- Primary: dataset putative_more, q42's coefficient of the outcome (hit against miss) on the putative Sst cells'
  dF/F over [-0.5, 0) s, base model, with the fixed effect for each session x pre-change image ("fixed"), across the
  included mice, two-sided t-test, alpha 0.05 (predicted: negative).
- Sessions: the package's five stage groups (TRAINING_3-5, OPHYS_1, OPHYS_4, OPHYS_6; 77 of the typed mice's 79
  image-task sessions). Three untyped mice have no image session and cannot enter (747667, 749315, 783551).
- Inclusion, from behavior and cell counts alone (no trial outcome enters it; the cell counts come from the typing):
  q39's own rules (sessions with at least one clean false alarm and one clean correct rejection, and with both hits
  and misses); a session counts with at least 5 putative Sst cells; a mouse with at least 4 such sessions and at
  least 40 hits and 40 misses that share their session and pre-change image with a trial of the other outcome (the
  only trials the fixed-effect model learns from). Set from the typed mice, which all pass (6 to 11 sessions, 44 to
  240 such misses). q39's other kinds (catch, spontaneous) are computed over the included sessions too.
- Typing acceptance per mouse, from q142's typing_summary.csv (no outcome; over all image-task sessions): the share
  of somatic ROIs inside the training range at least 0.85 (typed mice 0.94 to 0.97; ROIs of planes outside the
  training depths count as outside, at most 2.4% of an untyped mouse's ROIs), the share typed 0.30 to 0.60 (0.44 to
  0.47), the share of the typed called Sst 0.04 to 0.18 (0.07 to 0.09). A mouse outside any bound is left out and
  named.
- Reading, in this order: replicated if the mean is negative with p < 0.05; otherwise not replicated if the 95%
  confidence interval (t interval across the included mice) excludes the typed mice's value under this same
  pipeline (putative_six: -21.8, read from output/q143_putative_six.csv; it pools 30 TRAINING_3-5 sessions, where
  the typed mice give -16.9, and 17 OPHYS sessions, -31.3; the untyped mice have the same stages, and the pooled
  value is used as it is); otherwise undecided. With fewer than 3 included mice: undecided.
- One robustness analysis: the same with each ROI's dF/F divided by its standard deviation over the task, so that
  no ROI's scale can dominate a population mean whatever the range rule misses. If its sign disagrees with the
  primary's, the result is reported as scale-dependent.
- Secondary: the causal estimate; the level relative to the image's typical level ("relative"); no image control;
  the history model; the 3 s window; Vip, Pvalb, Lamp5 and Vip minus Sst; false alarms against correct rejections
  and self-initiated licks (q39's kinds).
Check set with it: the same on putative_six_newcells (predicted: negative).

Result (2026-12-12; the checks on the six typed mice, with the frozen classifier and the preset rules; the
pipeline before these was verified by the forty-third review, verify43/, which recomputed every number from the
traces): 47 image sessions with false alarms and correct rejections (3,404 hits, 809 misses; 42 of the sessions are
result 24's, the other 5 have no ROI-to-HCR mapping). putative_six (every somatic ROI; all six mice included):
putative Sst dF/F, fixed -21.8 (0/6 mice above zero, 95% CI -25.0 to -18.5, p < 0.001; the benchmark of the reading
rule); each ROI divided by its SD -61.2 x 1e-3 SD (0/6, p < 0.001); causal estimate -5.4 (0/6, p = 0.004); relative
-20.9 (0/6); no image control -31.1 (0/6). putative_six_newcells (ROI-sessions without an HCR label; five mice
included, 790322 has 27 informative misses in its sessions with at least 5 such cells): fixed -24.1 (0/5, 95% CI
-32.4 to -15.7, p = 0.001); divided by the SD -65.3 (0/5, p = 0.002); causal estimate -6.4 (0/5, p = 0.03);
relative -20.8 (0/5, p = 0.004); no image control -33.1 (0/5, p = 0.003).
What the check shows and does not (the review, with the earlier fit: seed 0 of an early-stopped fit, no inclusion
rules; there never-typed ROIs gave -15.8, 1/6, p = 0.024, and every ROI -21.9): (1) the earlier never-typed value
was the weakest of the variants tried (-21.8 to -26.8, 0/6, with other seeds; -20.4 to -25.2 without early
stopping; -20.6 with a logistic regression), one mouse (790322, as few as one such cell in a session) having a
standard error of 40; over every somatic ROI all variants gave -21.1 to -25.0 (0/6). (2) The session's own data did
not choose the effect: cells chosen by the classifier's call in the same cell's other sessions give -21.0 (0/6, p <
0.001), and a classifier without the five features built from change trials -16.3 (0/6, p = 0.006). (3) It is
specific: random never-typed ROIs matched in number give -3.9 (95% of draws -14.5 to +7.8); the effect grows with
the Sst probability (below 0.02, -1.0; 0.3-0.5, -16.9; above 0.95, -29.0). (4) It is not independent evidence: the
same mice and trials as result 24; the never-typed population's level correlates 0.50 trial to trial with the
HCR-typed Sst level, and with that as a covariate nothing is left (+0.8). (5) It follows Sst-like activity rather
than the HCR label: HCR-labeled cells of other types with an Sst probability above 0.5 show it (-19.6, 0/6, p =
0.008; Pvalb cells above 0.3, -26.3; below 0.02, -3.1, n.s.) although they fluctuate with the Pvalb population. A
replication in putative Sst cells therefore tests a class of cells with Sst-like activity, an estimated three
quarters or more of them Sst, not Sst cells as such. (6) The training-range rule matters for means of dF/F only:
without it one ROI carries more than half of the population's variance in 23 of 47 sessions and the result is lost
(never-typed ROIs +55.7, 3/6; every ROI +2.7), while divided by each ROI's SD the result is there with and without
the rule. (7) Power for the untyped mice (resampling the typed mice): with 4 sessions a mouse and the full effect,
0.99 for 12 mice; with half the effect 0.64 (12 mice) to 0.79 (16); the effect in the typed mice's TRAINING_3-5
sessions is about half that of their OPHYS sessions (-16.9 against -31.3 under the frozen classifier; -15.4 against
-35.0 with the earlier fit), and the Sst call less precise there. The follow-up (verify43/v2_*.log) recomputed the
frozen pipeline's numbers above, both passes, from the traces and tested the inclusion and the guards.
Result for the untyped mice (putative_more; run once, on 2026-12-13, under the preset above; the forty-sixth review,
verify43/v3_*.log, repeated the typing with its own fit and recomputed the numbers below from the traces).
Typing: 13 mice with image sessions, 87,718 somatic ROI rows in 157 sessions, 37,331 typed, 3,344 called Sst (9.0%
of the typed; typed mice 8.4%). 83 sessions pass q39's rules (4,435 hits, 1,351 misses). Included: 10 mice, 66
sessions (41 TRAINING_3-5, 25 OPHYS_1 and OPHYS_4; 3,808 hits, 1,137 misses). Left out by the preset rules: 767018
(3 sessions with at least 5 putative Sst cells), 779891 (29 informative misses), 785054 (1 such session, 33
informative misses, Sst share 0.020).
PRIMARY: putative Sst dF/F, fixed, -27.4 (1/10 mice above zero, 95% CI -43.2 to -11.6, p = 0.0035). Reading by the
preset rule: REPLICATED (the typed mice's -21.8 lies inside the interval). Robustness: each ROI divided by its SD,
-75.8 x 1e-3 SD (1/10, p = 0.003), the same sign. Secondary: causal estimate -8.3 (1/10, p = 0.002); relative -31.9
(1/10, p = 0.0015); no image control -31.9 (1/10, p = 0.007); history model -24.6 (1/10, p = 0.003); 3 s window
-19.5 (1/10, p = 0.010); Vip -20.4 (4/10, p = 0.10), Pvalb -12.5 (2/10, p = 0.07), Lamp5 -13.4 (3/10, p = 0.04), Vip
minus Sst +7.0 (6/10, p = 0.56); self-initiated licks -19.8 (0/10, p = 0.008); false alarms against correct
rejections n.s. (9 mice).
What the review adds (post hoc; nothing below was preset). (1) The exclusions did not make the result: the three
mice left out are negative too (-18.8, -23.3 and, in its one session, -121.5), and all 13 mice give -33.6 (1/13, p =
0.003). The thresholds and bounds stood in this file before the untyped mice were typed, and the later amendments
changed none. (2) It is robust: without any one mouse -23.7 to -30.9 (each p < 0.01), without the two most negative
-19.2 (1/8, p = 0.011); the median across cells -22.9 (p = 0.013); thresholds 0.5 to 0.95, -23.6 to -27.4. The
session's own change trials did not choose it: a classifier without the five features built from them gives -22.2
(1/10, p = 0.007), and other ROIs matched on the response to the flash before the change -8.5 (95% of draws -12.4 to
-4.6). Without the range rule the mean of dF/F is noisy (-23.7, 2/10, p = 0.07; 290 more ROI-sessions, dff_p99 up
to 99) and the SD-standardized measure is not (-67.9, 0/10, p < 0.001). (3) It is less specific than in the typed
mice. Here every population tends lower before hits: the rest of the ROIs in range -11.7 (4/10 above zero, p =
0.09; typed mice -3.3), mostly in two mice whose every population falls (736963, which hardly runs, and 822867: -52
and -40 in the rest of their ROIs). Putative Sst minus the rest: -15.6 (3/10 above zero, 95% CI -33.1 to +1.8, p =
0.07; typed mice -18.5, 0/6); with the causal estimate -5.6 (1/10, p = 0.016). Random sets of other ROIs matched in
number give -11.7 (95% of draws -16.4 to -7.6; none of 300 as low as -27.4; typed mice -3.2). By Sst probability:
-10 to -14 below 0.8, -23 to -29 above (a step, not the gradient of the typed mice). The Sst effect does not ride on
the shared one: with the Vip, Pvalb and Lamp5 levels as covariates it is -23.1 (0/10, p = 0.0015). (4) Not
confirmed: Vip against Sst within image (+7.0, 95% CI -18.9 to +32.9; typed mice +25.8, 6/6; with no image control
+34.6, 8/10, p = 0.049, from the Sst side alone, Vip itself +2.7); the image-expected part of the Sst effect (+0.0;
typed mice -10.2); a larger effect in OPHYS than in TRAINING_3-5 sessions (-29.3, 3/8 above zero, against -23.7,
3/10; neither part alone is significant; typed mice -31.3 against -16.9). The image-expected rise of Vip before hits
is there (+20.3, 10/10). (5) The mice differ more than the typed mice did (SD across mice 22 against 3): two are
near zero (+4.0, -1.5), two near -60.
Reading: in ten mice that had no part in finding it, cells with Sst-like activity are less active over the 0.5 s
before a change the mouse detects than before one it misses, within the image that was repeating, by about as much
as in the typed mice. These are putative cells: in the typed mice an estimated three quarters or more of such cells
are Sst, and in the untyped mice that cannot be checked. That the effect is specific to them is supported (random
sets, covariates, the causal estimate) but not shown across mice for the primary measure (p = 0.07), and the
opposition of Vip and Sst is not confirmed. The same lower level precedes self-initiated licks, so a readiness to
lick is not excluded. New mice of the same line, rig and pipeline: not a new method.
(Text from the forty-sixth review's draft, verify43/v3_docstring_result.txt; its logs are complete, but its report
was cut off by a usage limit before it was sent.)

Output: vip_sst/followup/output/q143/<dataset>/ (q39's and q42's tables, inclusion.csv; sd/ = the same with each
ROI divided by its SD), q143_<dataset>.csv, q143_<dataset>_sd.csv
Usage: VL_DERIVED=.../derived/<dataset> python vip_sst/followup/q143_sst_before_hits_putative.py
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "vip_sst" / "code"))
from common import DERIVED, FLASHES, Binner  # noqa: E402
import q29_state_running as q29  # noqa: E402
import q39_catch_state as q39  # noqa: E402
import q42_state_images as q42  # noqa: E402

OUT = HERE / "output"
MIN_SST, MIN_SESSIONS, MIN_TRIALS = 5, 4, 40
ACCEPT = {"in_range": (0.85, 1.0), "typed": (0.30, 0.60), "sst_of_typed": (0.04, 0.18)}
PRIMARY = {"model": "base", "window": "0.5 s", "kind": "go", "image_control": "fixed", "measure": "dff_Sst"}


def tolerant(fn):
    """q39's side analyses on raw fluorescence fail where there is none; report that and go on."""
    def run(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except (KeyError, ValueError) as err:
            print(f"skipped {fn.__name__} (needs raw fluorescence, absent for these cells): {err!r}")
    return run


def check_tables() -> None:
    """The flash tables must be those of the current typing: q39 reads flashes/neurons.csv, not typed_cells.csv."""
    typed = pd.read_csv(DERIVED / "typed_cells.csv")
    neurons = pd.read_csv(FLASHES / "neurons.csv")
    a = typed[typed["session_id"].isin(set(neurons["session_id"]))].set_index("roi_uid")["hcr_subclass"].sort_index()
    b = neurons.set_index("roi_uid")["hcr_subclass"].sort_index()
    if not a.equals(b):
        raise SystemExit("flashes/neurons.csv does not match typed_cells.csv: rebuild the flash tables "
                         "(VL_DERIVED=<dataset> python vip_sst/code/build_data.py flashes)")


def inclusion(trials: pd.DataFrame) -> tuple[pd.DataFrame, set]:
    """The preset inclusion rules, from behavior and cell counts alone (no activity): the per-mouse table and the
    sessions kept. A session counts with at least MIN_SST putative Sst cells; a mouse with at least MIN_SESSIONS
    such sessions, at least MIN_TRIALS hits and MIN_TRIALS misses that share their session and pre-change image
    with a trial of the other outcome (the only trials the fixed-effect model learns from), and
    typing shares inside ACCEPT (q142's typing_summary.csv, which must exist)."""
    neurons = pd.read_csv(FLASHES / "neurons.csv")
    n_sst = neurons[neurons["hcr_subclass"] == "Sst"].groupby("session_id").size()
    fl = pd.read_csv(FLASHES / "flashes.csv", usecols=["session_id", "slot", "image_name"])
    fl = fl.sort_values(["session_id", "slot"])
    fl["pre_image"] = fl.groupby("session_id")["image_name"].shift(1)          # the slot before, as q42 takes it
    go = trials[(trials["kind"] == "go") & (trials["window"] == "0.5 s")]
    go = go.merge(fl[["session_id", "slot", "pre_image"]], on=["session_id", "slot"], how="left")
    go = go[go["session_id"].map(n_sst).fillna(0) >= MIN_SST].copy()
    go["both"] = go.groupby(["session_id", "pre_image"])["outcome"].transform("nunique") == 2
    g, both = go.groupby("mouse"), go[go["both"]].groupby("mouse")
    t = pd.DataFrame({"sessions": g["session_id"].nunique(), "hits": g["outcome"].sum(),
                      "misses": g["outcome"].apply(lambda v: int((v == 0).sum())),
                      "informative_hits": both["outcome"].sum(),
                      "informative_misses": both["outcome"].apply(lambda v: int((v == 0).sum())),
                      "sst_per_session_min": g["session_id"].apply(lambda v: int(n_sst.reindex(v).min()))})
    summary = DERIVED / "typing_summary.csv"
    if not summary.exists():
        raise SystemExit("typing_summary.csv is missing: write the dataset with the current q142")
    ty = pd.read_csv(summary, dtype={"subject_id": str}).set_index("subject_id")
    t = t.reindex(ty.index.union(t.index)).fillna(0)        # a mouse with no session that counts is named too
    t.index.name = "mouse"
    t["included"] = ((t["sessions"] >= MIN_SESSIONS) & (t["informative_hits"] >= MIN_TRIALS)
                     & (t["informative_misses"] >= MIN_TRIALS))
    for c, (lo, hi) in ACCEPT.items():
        t[c] = ty[c].reindex(t.index)
        t["included"] &= t[c].between(lo, hi)
    sessions = set(go.loc[go["mouse"].isin(t.index[t["included"]]), "session_id"])
    return t, sessions


def standardized_means(sid: str, g: pd.DataFrame, on: np.ndarray, win: tuple = q29.WIN) -> dict:
    """q29.window_means with each ROI's dF/F divided by its standard deviation over the task (from the session's
    first flash to its last), so that no ROI's scale dominates a population mean."""
    tr = np.load(DERIVED / "condensed" / sid / "traces.npz")
    lo, hi = TASK[sid]
    plane = g["roi_uid"].str[len(sid) + 1:].str.rsplit("_", n=1).str[0].to_numpy()
    col = g["roi_uid"].str.rsplit("_", n=1).str[1].astype(int).to_numpy()
    sub = g["hcr_subclass"].to_numpy()
    acc = {(sig, ty): [] for sig in ("dff", "causal") for ty in q29.TYPES}
    for p in np.unique(plane):
        sel = plane == p
        t = tr[f"{p}__t"]
        f = tr[f"{p}__dff"][:, col[sel]].astype(np.float64)
        sd = np.nanstd(f[(t >= lo) & (t <= hi)], axis=0)
        f = f / np.where(sd > 0, sd, np.nan)
        for sig, x in (("dff", f), ("causal", q29.causal.causal_trace(t, f, q29.TAU))):
            v = Binner(t, x)(on, *win)
            for ty in q29.TYPES:
                if (sub[sel] == ty).any():
                    acc[(sig, ty)].append(v[:, sub[sel] == ty])
    out = {k: np.nanmean(np.hstack(v), axis=1) if v else np.full(len(on), np.nan) for k, v in acc.items()}
    out["run"] = Binner(tr["running__t"], tr["running__speed"].astype(np.float64)[:, None])(on, *win)[:, 0]
    return out


TASK: dict = {}


def run(target: Path) -> pd.DataFrame:
    """q39 on every session; the preset inclusion; q42 on the included trials. Returns q42's table."""
    target.mkdir(parents=True, exist_ok=True)
    q39.OUT = q42.OUT = target
    q39.main()
    trials = pd.read_csv(target / "q39_catch_trials.csv", dtype={"mouse": str})
    table, sessions = inclusion(trials)
    shutil.copy(target / "q39_catch_trials.csv", target / "q39_catch_trials_all.csv")
    trials[trials["session_id"].isin(sessions)].to_csv(target / "q39_catch_trials.csv", index=False)
    table.to_csv(target / "inclusion.csv")
    print(f"\n===== inclusion (at least {MIN_SST} putative Sst cells a session; per mouse at least {MIN_SESSIONS} such "
          f"sessions and {MIN_TRIALS} informative hits and misses; typing shares inside {ACCEPT})")
    print(table.to_string(float_format=lambda v: f"{v:.3f}"))
    print(f"included: {int(table['included'].sum())} of {len(table)} mice, {len(sessions)} sessions")
    q42.main()
    return pd.read_csv(target / "q42_state_images.csv")


def pick(o: pd.DataFrame, **change) -> pd.Series | None:
    """The row of q42's table for the primary's settings, with any changed; None if q42 wrote none (fewer than 3
    mice)."""
    want = {**PRIMARY, **change}
    rows = o[np.logical_and.reduce([o[k] == v for k, v in want.items()])]
    return rows.iloc[0] if len(rows) else None


def describe(r: pd.Series | None) -> tuple[str, float, float]:
    """The across-mouse mean with its 95% t interval, recovered from q42's mean, p and number of mice."""
    if r is None:
        return "no test (fewer than 3 mice)", np.nan, np.nan
    n, mean = int(r["n_mice"]), float(r["mean"])
    h = stats.t.ppf(0.975, n - 1) * abs(mean) / stats.t.isf(r["p"] / 2, n - 1)
    return (f"{mean:+.1f} ({int(r['n_pos'])}/{n} mice above zero, 95% CI {mean - h:+.1f} to {mean + h:+.1f}, "
            f"p = {r['p']:.2g})"), mean - h, mean + h


def main() -> None:
    name = DERIVED.name
    if not name.startswith("putative_"):
        raise SystemExit("VL_DERIVED must point to a putative-type dataset written by q142")
    check_tables()
    fl = pd.read_csv(FLASHES / "flashes.csv", usecols=["session_id", "start_time"])
    TASK.update({sid: (v.min(), v.max() + 0.75) for sid, v in fl.groupby("session_id")["start_time"]})
    q39.sdt_by_thirds = q42.sdt_by_thirds = tolerant(q39.sdt_by_thirds)
    q39.carryover = q42.carryover = tolerant(q39.carryover)
    o = run(OUT / "q143" / name)
    keep = o[(o["kind"] == "go") & o["measure"].isin(["dff_Sst", "causal_Sst", "dff_Vip", "causal_Vip", "dff_Pvalb",
                                                        "dff_Lamp5", "dff_Vip-Sst", "causal_Vip-Sst"])]
    keep.to_csv(OUT / f"q143_{name}.csv", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 200)
    print(f"\n===== q143 summary, dataset {name}: hit minus miss before the change (x 1e3), by image control")
    print(keep.to_string(index=False))
    q39.window_means = q42.window_means = standardized_means
    sd = run(OUT / "q143" / name / "sd")
    sd[sd["kind"] == "go"].to_csv(OUT / f"q143_{name}_sd.csv", index=False)
    text, lo, hi = describe(pick(o))
    print(f"\nPRIMARY ({name}): putative Sst dF/F, fixed: {text}")
    print(f"ROBUSTNESS ({name}): each ROI's dF/F divided by its SD over the task (x 1e3 SD): {describe(pick(sd))[0]}")
    print("SECONDARY: causal estimate, fixed:", describe(pick(o, measure="causal_Sst"))[0], "| relative:",
          describe(pick(o, image_control="relative"))[0], "| no image control:",
          describe(pick(o, image_control="none"))[0])
    if name == "putative_more":
        ref = pick(pd.read_csv(OUT / "q143_putative_six.csv"))["mean"]
        p = pick(o)
        verdict = ("UNDECIDED (fewer than 3 included mice)" if p is None else
                   "REPLICATED" if p["mean"] < 0 and p["p"] < 0.05 else
                   "NOT REPLICATED" if not lo <= ref <= hi else "UNDECIDED")
        print(f"READING (preset): {verdict} (the typed mice under this pipeline: {ref:+.1f})")


if __name__ == "__main__":
    main()
