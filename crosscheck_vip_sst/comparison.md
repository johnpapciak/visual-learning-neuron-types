# VIP vs SST: cross-check of two independent analyses

**Analyses compared:** `task4_oe/` ("A", Omar) and `vip_sst/` ("B", Charan). Same dataset (Allen Visual Learning,
6 HCR-typed mice). This note aims to reconcile the two, not to judge between them. Every number below comes from a
saved output of A or B, or from a local script (`step2_compare.py`, `step3a_omission_dip.py`,
`step3b_cell_coupling.py`, `step3c_sst_baseline.py`). The scripts and their logs are local only and not shared; the
tracked tables in `out/` carry every number. Neither analysis
folder was modified or re-run. B's derived data are not on this machine (about a 10 GB download), so B's numbers are
taken from its saved CSVs and its code was not re-run.

---

## Summary

**Mostly yes, on the data.** Where both analyses measure the same thing, the numbers agree in direction and usually in
size, mouse by mouse:
* Vip, Pvalb and Lamp5 image responses fall with training, jump for novel images and fall again on re-exposure. Sst does
  not jump.
* The Vip omission / skipped-image response is strong with familiar images, much smaller for novel B, and returns on
  re-exposure.
* After removing task-locked activity and running, Vip–Sst is Sst's weakest pairing (about 0 to +0.09). It turns
  negative in 6/6 mice only after also removing Pvalb and Lamp5 activity (A −0.12, B −0.18 on events). The mice line up
  the same way in both: 800995 most positive, 782149 most negative.

**The headline disagreement is mostly framing, not data.** A headlines the *partial* correlation ("opposed"); B
headlines the *residual* correlation ("not anticorrelated"). Both computed both numbers, and they match. Both also
find the partial Vip–Sst value is **not** significantly more negative than the partial Lamp5–Sst value. A sentence both
can sign:

> Vip and Sst are not anticorrelated in raw or task-residual activity (r ≈ 0 to +0.09). Vip–Sst is Sst's weakest
> pairing in every mouse, and it becomes negative (≈ −0.12 to −0.18) only after removing shared Pvalb/Lamp5 activity.
> That step also pushes Lamp5–Sst slightly negative, so specificity to Vip is not established.

**Two of A's claims change after the re-computations here:**
1. **The SST "24 % dip below grey during an omitted image" is not a timed dip.**
   * SST in the omission window is at the same level as in the 0.25 s *before* the omission (+6.7 %, only 1/6 mice
     lower).
   * The apparent dip comes from comparing against grey periods before *regular* images. In event traces those
     periods carry part of the coming image response (deconvolution leaks backward in time).
   * B's dF/F traces, which have no such leak, show no SST deficit before skipped images.
2. **"Most single SST cells (150/199) are anti-coupled to VIP" is robust to null calibration but not to the choice of
   quantity.**
   * With B's calibration the count is 149/199.
   * Without removing Pvalb/Lamp5 activity it is 49/199, close to B's 60/163.
   * Only 51 cells are anti-coupled to VIP but not to Lamp5.

**One more apparent disagreement dissolves.** A's "SST responses rise with training (+13 %, 6/6)" uses the raw 0–0.5 s
level from T3 to O1. Measured as B does (late training T4+T5, or subtracting the pre-image level), the rise is
+7–12 % in only 4/6 mice and not significant. That is the same as B's 4/6, p = 0.21.

**Statistics of B.** Most of B's significant claims survive BH correction. The exceptions:
* the Vip–Sst drop while running (q = 0.073; also depends on mouse 782149);
* Vip higher before detected changes (q = 0.057);
* the skipped-image drop and recovery for Vip, which are borderline (q = 0.050 and 0.051).

---

## 1. Inventory

**A (`task4_oe/`)**
* 4 executed notebooks (all code cells have saved outputs, no errors), plus scripts, 11 figures, a summary
  (`vip_sst_summary.md`) and a candidate NEMO rule (`inhibition_rule.md`).
* Cached data are in `task4_oe/data` → `~/task4_data`.

**B (`vip_sst/`)**
* **No notebooks.** 11 Python scripts (`code/`) write 22 result CSVs (`results/`) and 7 figures, documented in
  `README.md`.
* Questions covered:
  * Vip/Sst responses around shown, skipped and changed images across learning;
  * novelty vs image identity in the separate Allen Visual Behavior dataset (A-first and B-first mice);
  * Vip–Sst residual correlations, and single Sst cells with a calibrated null;
  * hits vs misses before a change;
  * running on grey screen vs during images;
  * replay at skipped images and settling of new-image patterns;
  * NEMO, with 321 simulations;
  * group checks (`group_checks.py`).
* A combined group draft quoting B's results is at `combined_findings_draft.md`.

## 2. Methods side by side

| | **A (`task4_oe/`)** | **B (`vip_sst/`)** |
|---|---|---|
| Signal | Deconvolved events | Events for responses. Events **and dF/F** for correlations (dF/F is the headline for coupling, single cells and running) |
| Time base | Native frame grid (dt 0.093 / 0.105 s); windows in seconds; traces averaged across sessions are interpolated to a common grid | 0.125 s bins in seconds (six per 0.75 s slot), so both frame rates map to the same bins |
| Image response | Mean events 0–0.5 s, **no baseline subtraction**, per tracked cell (within-cell % change) | Population mean over 0.125–0.375 s **minus the pre-image trough** (−0.375 to −0.25 s) |
| Omission measure | 0–0.75 s after omission minus after a regular image; omission 0–0.25 s and 0.25–0.75 s minus **late grey (−0.25 to 0 s) before regular images** | "Skip excess": 0.375–0.75 s of skipped minus shown slots, no baseline (window chosen to avoid the backward leak of event deconvolution) |
| Correlation timescale | Frame by frame within the task epoch | One value per 0.75 s slot |
| Removed before correlating | Stimulus template (presentation type × time since onset), then running | Context template (slot kind × **image identity × lick × reward**) per bin, then running and its change |
| Partial correlation | Controls for Pvalb + Lamp5 residuals (and the full 4×4 partial matrix) | Same: each pair controls for the other two types |
| Mice | 6 | 6 (plus 49 different mice in Allen Visual Behavior, for novelty) |
| Sessions | 76 extracted image sessions; **69 used for SST populations (≥ 5 SST cells)** | 65 typed image sessions; **no SST minimum** |
| Stages | T3, T4, T5, O1, O4 first, O4 second, O6, all **separate** | early = T3; late = **T4 + T5**; familiar_A = O1; novel_B_first; **novel_B_repeat = O4 second + O6** |
| Coverage gaps | 782149: 7 of 14 sessions below 5 SST cells (including its novel-B session) | familiar_A has no typed cells for **804363**; novel_B_first has none for **782149** |
| Neuron identity | (mouse, hcr_id) via `results/neuron_features.csv`; duplicate ROIs of one HCR cell averaged | Labels joined per mouse; cell = mouse + ROICaT track. HCR ids claimed by > 1 track or ROI are **dropped**; label must be confident in **every** session; plane joined only if ROI counts match |
| SST cells (single-cell analysis) | 199 | 163 |
| Controls / nulls | Circular shift null (≥ 60 s); partial r; Lamp5–SST and Pvalb–SST control pairs; no-stimulus-change control for homeostasis | Vip–Sst ranked against Pvalb–Sst and Lamp5–Sst; shift null **calibrated** on mismatched sessions; A-first vs B-first mice |
| Statistics | Mouse = unit; t-test primary, exact sign-flip, n mice agreeing; **BH within each table** | Mouse = unit; one-sample t-test, n mice agreeing; **uncorrected** |
| Omissions at the end of a recording | Windows outside the recording are NaN and dropped | Slot needs intact neighbours and a full window; NaN dropped |

**Comparability**
* **Directly comparable:** raw / residual / partial Vip–Sst correlation; image-response changes with training, novelty
  and re-exposure; Vip omission response vs familiarity.
* **Roughly comparable:** SST at omissions; SST change with training; when opposition is strongest; single SST cells'
  coupling.
* **Only in A:** VIP-leads-SST lag; opposition by stage; engagement epochs; same-cell omission tracking; per-cell
  plasticity and the homeostasis test; gene predictors of SST coupling; the inhibition rule.
* **Only in B:** Allen Visual Behavior novelty test (including excitatory cells); hits vs misses; grey-screen running;
  Pvalb/Lamp5 ramps; change-vs-repeat responses; replay decoding; pattern settling; Vip–Chat; NEMO simulations.

## 3. Findings compared

A's numbers were rebuilt on B's stage grid from A's cached tables (`step2_compare.py`). Every original A number quoted
in `vip_sst_summary.md` that was checked (raw +0.064, partial −0.123 in 6/6, stage table, SST +13 % T3→O1, Vip/Lamp5/
Pvalb +78/83/62 % for novel B) reproduced exactly, so the re-pooled values below come from the same pipeline.
"q (B, BH)" is B's p after BH within the corresponding B result file (per signal). That correction is ours: B reports
uncorrected p.

| # | A's claim | A (numbers) | B (numbers) | Verdict |
|---|---|---|---|---|
| 1 | Raw VIP–SST slightly positive; partial negative in all 6 mice | Raw +0.064 (5/6 > 0, n.s.); residual +0.064; **partial −0.123 (0/6 > 0, p = 0.0003)** | Residual events +0.09 (5/6, p = 0.12), dF/F −0.04 (1/6); **partial events −0.18 (0/6, p = 0.004, q 0.016)**, dF/F −0.25 (0/6, q 0.037) | **Agree on numbers; differ on headline** (see 3.1) |
| 1b | (related) Vip–Sst is Sst's weakest pairing | Residual Vip–Sst minus Pvalb–Sst −0.25 (6/6, p = 0.0015). **Partial** Vip–Sst minus Lamp5–Sst −0.078 (4/6 more negative, p = 0.15) | Events: minus Pvalb–Sst −0.28 (6/6, q 0.016); partial minus Lamp5–Sst −0.12 (4/6, p = 0.076, n.s.) | **Agree**, including that the partial is not significantly specific vs Lamp5 |
| 2 | Opposition strongest while images are on; present in all epochs | Partial image −0.161 vs grey −0.108 (5/6, p = 0.012); every epoch 0/6 > 0. Running −0.122 vs stationary −0.142 (stationary more negative in 5/6, p = 0.23) | No image/grey split (a 0.75 s slot contains both). Residual (not partial) Vip–Sst: **running lower than still** (dF/F −0.15 vs +0.12, p = 0.044, **q 0.073**, without 782149 p = 0.10); grey screen outside the task −0.01 (dF/F) | **Not comparable** for image vs grey. Running vs still points opposite ways, but A uses partial and B residual (pitfall 5) |
| 3 | VIP leads SST (~0.07 s), control pairs not | 6/6, q 0.031–0.034 (sub-frame) | Not analysed | **Not comparable** (A only) |
| 4a | VIP rises during omissions | +60 % (0–0.25 s) to +88 % vs late grey; **+48 % vs the omission's own pre-window, 6/6** (Step 3) | Skip excess events familiar +0.0123 (5/5, q 0.003); every stage 5/5–6/6 | **Agree** (size depends on reference: +48 % to +100 %) |
| 4b | SST dips ~24 % below grey during 0–0.25 s, then returns | −0.0016 vs grey (6/6); returns by 0.25–0.75 s | Skip excess ≈ 0.000 at 0.375–0.75 s (p ≥ 0.67), which agrees with "returns". README: Sst "lacks its image response"; its small dip before the skip is "a deconvolution artifact" | **Disagree on the dip; Step 3 sides with B's reading** (see 4.1) |
| 5 | VIP omission response drops with novel images, recovers with re-exposure, mostly same cells | Per cell: −57 % familiar→novel (6/6, q 0.0008); +118 % novel→repeat (6/6, q 0.014). Population omitted−regular −0.0078 (5/5, q 0.008), +0.0058 (5/5, q 0.003). Unpooled: second O4 +100 % (6/6), O6 +123 % (6/6) | Skip excess familiar→novel −0.0056 (0/4 up, p = 0.028, **q 0.050**); novel→repeat +0.0036 (5/5, p = 0.029, **q 0.051**). Novel ≈ 50 % of familiar. Vip ramp shows the same drop/recovery (q 0.023) | **Agree.** "Emerges with familiarity" cannot be tested by either (omissions exist only in OPHYS); B's learned ramp (6/6, q 0.020) is the closest evidence. "Same cells" is A only |
| 6 | Opposition strength rises T3→O1, weakens for novel, recovers on 2nd exposure | On B's grid: T3→T4+T5 partial −0.039 (5/6, p = 0.12); T3→O1 −0.052 (5/6, p = 0.024); familiar→novel +0.079 (5/5, p = 0.069); novel→repeat −0.045 (4/5, n.s.). Stationary: novel +0.15 (5/5, q 0.005), recovery −0.10 (q 0.035; 2nd O4 alone q 0.011, O6 alone q 0.047) | Not analysed by stage | **Not comparable** (A only). Raw and partial move the same way here (raw T3→O1 −0.18, familiar→novel +0.29) |
| 7a | Pvalb/Vip/Lamp5 responses fall with familiarity | T3→T4+T5: Pvalb −18 % (0/6, q 0.028), Lamp5 −23 % (0/6, q 0.018), Vip −16 % (1/6, p = 0.064). Novel B: Vip +78 %, Lamp5 +83 % (6/6), Pvalb +62 % (6/6, p = 0.08). Re-exposure: −28 to −35 % (0/6 each) | Events early→late: 0/6 up each (p 0.02–0.05; q 0.04–0.07). Novel: 5/5 up each (q 0.018–0.037). Re-exposure 0/5 up each (q 0.02) | **Agree** |
| 7b | SST responses rise with familiarity | Raw T3→O1 +13.6 % (6/6, q 0.008). Raw T3→T4+T5 +7.7 % (4/6, p = 0.16). Baseline-subtracted T3→O1 +11.7 % (4/6, p = 0.20) | Early→late +0.0029 (4/6, p = 0.21); novel: no rise (1/4 up). Allen Visual Behavior: novel images cut Sst (dF/F 0/10 up, q 0.019) | **Partly agree.** The significant A result needs both the O1 endpoint and the raw level (see 4.3). Both agree Sst does not jump for novel B |

### 3.1 Which anticorrelation number to headline

Raw, residual and partial are three different questions, and both analyses agree on all three.

| | A (events, frames) | B events (slots) | B dF/F (slots) |
|---|---|---|---|
| Raw | +0.064 (5/6 > 0) | — | — |
| Residual (task + running removed) | +0.064 (5/6) | +0.09 (5/6) | −0.04 (1/6; −0.003 without 782149) |
| Partial (also Pvalb + Lamp5 removed) | **−0.123 (0/6)** | **−0.18 (0/6)** | **−0.25 (0/6)** |
| Partial Lamp5–Sst (control) | −0.044 (1/6 > 0, n.s.) | −0.06 (1/6, n.s.) | −0.11 (1/6, n.s.) |
| Partial Vip–Sst minus Lamp5–Sst | −0.078 (p = 0.15) | −0.12 (p = 0.076) | −0.15 (p = 0.11) |

Per mouse (A partial / B events partial): 782149 −0.14/−0.14, 788406 −0.11/−0.15, 790322 −0.15/−0.28,
800792 −0.16/−0.31, 800995 −0.09/−0.14, 804363 −0.08/−0.08.

Suggested headline: the sentence in the summary at the top. "Opposed after removing shared activity" is accurate.
"Anticorrelated" without that qualifier is not, and "VIP-specific" is not established by either analysis. In both, the
partial control step also pushes the Lamp5–Sst value below zero. VIP–Pvalb–Lamp5 residuals are strongly correlated
(B: r ≈ 0.66–0.77 on grey screen), so regressing them out can induce negative partial correlations.

### 3.2 What pooling hides

* **Second O4 vs O6.** For the VIP omission response and stationary opposition, recovery is already present on the
  second O4 session and also in O6 (numbers in row 5 and 6). B's pooled "novel_B_repeat" therefore does not hide a
  difference here. What pooling does hide is that recovery happens on the **second exposure**, before the
  low-engagement O6 sessions.
* **T4 vs T5.** Most of the training effects need T5 or O1 (for example Vip T3→T4 −4 % n.s. vs T3→T5 −21 %,
  p = 0.024). Pooling T4 with T5 (and stopping before O1) weakens training effects, notably SST's.

### 3.3 B's significant claims after BH, and dependence on mouse 782149

BH applied within each B result file per signal (`out/step2_theirs_*_bh.csv`). "No 782149" = recomputed from B's
per-mouse tables without that mouse.

| B claim | p (B) | q (BH) | Without 782149 |
|---|---|---|---|
| Vip ramp grows with training (6/6) | 0.007 | 0.020 | p 0.025 |
| Vip ramp drops for novel (5/5); returns (5/5) | 0.011; 0.010 | 0.023; 0.023 | unchanged (782149 absent) |
| Vip image response up for novel (5/5) | 0.006 | 0.018 | unchanged |
| Vip skip excess smaller for novel (4/4); returns (5/5) | 0.028; 0.029 | **0.050; 0.051** | unchanged |
| Vip–Sst below Pvalb–Sst (dF/F, 6/6) | 0.007 | 0.037 | p 0.001 |
| Partial Vip–Sst −0.25 (dF/F, 0/6) | 0.010 | 0.037 | p 0.018 |
| Vip–Sst lower while running (dF/F −0.15) | 0.044 | **0.073** | **p 0.10** |
| Before hits: Sst −0.15 SD; Vip +0.10 SD; Vip−Sst | 0.004; 0.034; 0.001 | 0.009; **0.057**; 0.004 | not recomputed (per-mouse table not split) |
| Running drives Vip, not Sst, on grey screen | 0.011 | 0.019 | — |
| Sst follows running once images are on (task − grey) | 0.020 | 0.028 | — |
| Allen Visual Behavior: novel raises Vip (events, 10/10); cuts Sst (dF/F, 0/10 up) | 0.0009; 0.0035 | 0.009; 0.019 | other mice |
| Excitatory active fraction ×1.53 for novel (24/29) | < 0.0001 | 0.0001 | other mice |
| No replay at skipped images (0/6) | 0.004 | 0.010 | — |
| New-image patterns settle more than control (5/5) | 0.008 | 0.016 | — |

**SST minimum.** B has no SST minimum, so all 12 of 782149's sessions enter B's Sst populations. In A's extraction that
mouse has a median of 4.5 SST cells per session, and B's stricter labelling likely gives fewer. B's per-session counts
are not saved, so the exact number of B sessions with < 5 Sst cells cannot be determined from the outputs.

Effect of 782149 on B's results:
* It is B's only mouse with a negative events residual Vip–Sst (−0.08).
* It is the most negative on dF/F (−0.21).
* It drives B's dF/F "1 of 6 mice above zero": without it, the mean is −0.003.
* It drives the running result (above).
* B's Sst response tests are all non-significant, so none of B's positive Sst claims rests on it.

## 4. Diagnosis of the disagreements

### 4.1 SST "dip" at omissions: a deconvolution artifact in the reference window (affects A)

`step3a_omission_dip.py`. Same sessions as A (OPHYS, ≥ 5 SST, ≥ 5 omissions; 36 sessions), same cached traces, same
masks. SST in [0, 0.25) s after the omitted onset is compared with five references:

| Reference | SST omission vs reference (mean of mice) | Mice lower | p (t) | Per mouse (%; 782149, 788406, 790322, 800792, 800995, 804363) |
|---|---|---|---|---|
| R1 late grey before regular images, −0.25–0 s (A's original) | −26.6 % | 6/6 | 0.0001 | −50, −29, −23, −19, −18, −21 |
| R2 0.35–0.50 s after the previous image ended (= −0.15–0 s before regular onset) | −28.2 % | 6/6 | < 0.0001 | −50, −32, −25, −19, −19, −26 |
| R3 mid grey before regular images, −0.30 to −0.15 s | −25.0 % | 6/6 | 0.0007 | −50, −25, −24, −19, −16, −15 |
| **R4 the omission trials' own pre-window, −0.25–0 s** | **+6.7 %** | **1/6** | 0.089 | +4, +5, +19, −0, +1, +11 |
| R5 pre-task grey screen (≥ 60 s; 33 sessions) | −31.1 % | 6/6 | 0.007 | −64, −29, −30, −2, −28, −34 |

* **R2 is not clean.** The window you suggested ends at the next onset, which is where the backward leak is largest.
  No grey window before a *regular* image is leak-free: SST before an omission is lower than before a regular image in
  6/6 mice at every time from −0.70 s onward (`out/step3a_leak_diagnostic_by_mouse.csv`). That gap reaches back into
  the previous image's response (−0.008 at −0.55 s).
* **B's data confirm this is an artifact.** In B's events traces, Sst skipped-minus-shown is also negative before the
  skip (−0.001 to −0.006 in familiar sessions, 3–5 of 5 mice per bin). In B's dF/F traces, which are not deconvolved, it is *positive* before the skip
  (+0.02 to +0.04, 0/5 mice negative; `vip_sst/results/responses_traces.csv`). Lower SST events before an omission
  therefore reflect that the deconvolution "knows" no image follows, not lower activity.
* **What survives:**
  * SST has no detectable response at an omitted image and no rebound (both analyses).
  * SST in the omission window is below the pre-task grey screen (R5, 6/6). That is a different behavioural state, and
    the same comparison would be needed for regular grey periods before calling it omission-specific. 800792 shows
    only −2 %.
  * **A dip timed to the moment the image should have appeared is not supported** (R4).
  * Events cannot settle whether a small true suppression is hidden: a real dip would also be smeared backward into
    R4.
* **VIP is robust.** +48 % (R4) to +100 % (R5), 6/6 under every reference.

### 4.2 Single SST cells: the count depends on the quantity, not the null (affects A's wording)

`step3b_cell_coupling.py`, A's preprocessing reused unchanged (199 cells, 76 sessions). Calibration as in B: every
neuron-session is also paired with the VIP (or Lamp5) series of 3 other sessions of the same mouse. The cell's
Stouffer z is divided by the SD of those mismatched z's (factor 1.22 for VIP partial, 1.13 for Lamp5 partial; 1.24 /
1.39 without controls). Calls use BH q < 0.05 (A's rule); |z| > 1.96 gives the same counts ±1.

| Quantity / null | Anti to VIP | Pos to VIP | Anti to Lamp5 | Anti to both | **Anti to VIP, not Lamp5** | Anti to Lamp5, not VIP |
|---|---|---|---|---|---|---|
| Partial, uncalibrated (A original) | 150 | 35 | 123 | 99 | 51 | 24 |
| **Partial, calibrated** | **149** | 34 | **123** | 98 | **51** | 25 |
| Residual (no Pvalb/Lamp5 removal), uncalibrated | 52 | 116 | 26 | 22 | 30 | 4 |
| **Residual, calibrated** | **49** | 114 | **23** | 21 | **28** | 2 |

Points to note:
* Calibration hardly matters, because A's frame-level z values are large.
* Removing Pvalb/Lamp5 activity flips the picture, from about a quarter of cells anti-coupled (B: 60/163 = 37 % on
  dF/F slots) to three quarters.
* Mouse level:
  * Mean partial coupling to VIP is negative in 6/6 (−0.042, p = 0.012); to Lamp5 it is about 0 (−0.007, p = 0.73).
  * Their difference is not significant (4/6, p = 0.25).
  * On residuals, SST cells couple less to VIP than to Lamp5 in **6/6** mice (−0.032, p = 0.022). This matches B's
    population ranking.
* The mismatched z's are not centred on 0 (mean −0.17 partial, +0.37 residual), a sign of drift shared across sessions
  aligned from the start. B's calibration also only rescales, so neither analysis corrects this offset.

### 4.3 SST and familiarity: endpoint and baseline (no error on either side)

`step3c_sst_baseline.py`, within-cell, regular images only:

| Measure | T3 → T4+T5 | T3 → O1 |
|---|---|---|
| Raw 0–0.5 s (A's) | +7.7 % (4/6, p = 0.16) | **+13.6 % (6/6, p = 0.001)** |
| Pre-image level −0.25–0 s | +5.3 % (4/6) | +11.0 % (5/6, p = 0.23) |
| Raw − pre (closer to B's) | +8.4 % (4/6, p = 0.31) | +11.7 % (4/6, p = 0.20) |

A's significant rise needs the O1 endpoint and the raw level, and part of it is a higher pre-image level. B compares
T3 with T4+T5 on a baseline-subtracted measure and sees 4/6, p = 0.21. Both readings are correct for their measure.
"SST rises with familiarity" is the weakest of A's response claims. The pre-image window is also affected by the
backward leak of 4.1.

### 4.4 Pitfall checklist

| Pitfall | A | B | Drives a disagreement? |
|---|---|---|---|
| Sampling rate (9.48 vs 10.74 Hz) mixed sample-by-sample | Windows in seconds; traces interpolated to a common grid before averaging | 0.125 s bins in seconds | No |
| HCR join on hcr_id alone | (mouse, hcr_id) | Per-mouse label files; stricter (drops multiply-claimed ids) | No. Explains 199 vs 163 SST cells and some session differences (804363 O1, 782149 O4 novel) |
| End-of-recording omissions counted as non-responses | NaN, dropped | Needs full window, dropped | No |
| O6 / second O4 treated as novel | No | No (pooled as "repeat") | No; recovery is already present at the second O4 (3.2) |
| Raw vs partial correlation | Headlines partial | Headlines residual | **Yes**: the anticorrelation headline (3.1), running vs still (row 2), and single-cell counts (4.2) |
| 782149's few SST cells | ≥ 5 rule; results repeated without it | No minimum | **Partly**: B's dF/F "1/6 above zero" and running result rest on it |
| Cells as independent samples | Mouse-level tests; cell counts descriptive | Same (cell shares tested across mice; the Vip–Chat check uses cells, as B notes) | No |
| (additional) Event deconvolution leaks backward | Not handled for the omission grey reference | Handled (skip-excess window) | **Yes**: SST omission dip (4.1) |

### 4.5 Issues in A that B's work exposes

1. SST omission dip and the rule parameter δ_om (4.1). The most consequential.
2. "Most single SST cells are anti-coupled to VIP" depends on the partial quantity (4.2).
3. The partial Vip–Sst value is not significantly more negative than Lamp5–Sst at the population level either
   (3.1). A's control-pair comparison was made for the lag analysis, not for the partial value itself.
4. SST familiarity rise depends on endpoint and raw level (4.3); a_sst rests on one comparison.
5. A's stimulus template does not remove image-identity, lick or reward-locked activity (B's does). The residual
   correlations nevertheless agree closely (+0.064 vs +0.09), so this looks minor. Not tested further here.
6. The VIP omission gain g_om depends on the reference window (+48 % to +100 %).

Issues on B's side noted in passing (not adjudicated): no multiple-comparison correction (3.3); no SST minimum (3.3);
B's typed-cell set lacks two mouse-stages that A can type (804363 O1, 782149 O4 novel), a mapping difference already
flagged in `combined_findings_draft.md`.

## 5. What B found that A did not address

Each item, and how it bears on A's candidate rule (`task4_oe/inhibition_rule.md`):

* **Novelty, not image identity (Allen Visual Behavior, 49 other mice).** Novel images raise Vip's image response in
  both training orders (events 10/10, q 0.009) and cut Sst's (dF/F 0/10 up, q 0.019).
  * **Supports** d_nov for Vip, and the sign of a_sst (SST lower for novel).
  * Addresses A's caveat that familiar vs novel is confounded with session order.
* **Excitatory cells: 1.53× more respond to new images** (×1.74 B new, ×1.34 A new; 24/29 mice, q 0.0001).
  * **Supports** prediction 1 and A's untested assumption 2, that the active excitatory set scales like
    fast-interneuron activity. A's d_nov (1.6–1.8×) is close to this.
  * B stresses that a 0.5 s window spans many model steps, so this is not a test of a per-step cap.
* **Vip ramp is learned and resets for novel images** (6/6 then 5/5, 5/5; q ≈ 0.02).
  * **Supports** a familiarity-dependent VIP term.
  * **Complicates** the rule's timing: the rule needs e(t), the expected input, and B shows NEMO's learning rule does
    not produce anticipation by itself (below).
* **Pvalb and Lamp5 also ramp and also rise at skipped images** (5/5 each).
  * **Complicates** the rule's split of roles. Omission and anticipation signals are not VIP-only, consistent with
    A's own r_om (Pvalb, Lamp5 higher at omissions).
* **Running.** On grey screen running drives Vip (r 0.33, 6/6) but not Sst (0.05). With images on, Sst follows
  running as strongly as Vip (0.36, 6/6, q 0.028).
  * **Complicates** the rule's vip_state: if running raised VIP and thereby lowered the SST threshold, SST should fall
    with running. During images it rises.
* **Before detected changes, Sst is lower** (−0.15 SD, 0/6, q 0.009) and Vip slightly higher (q 0.057).
  * **Supports** a behaviourally relevant state gate (prediction 4's ingredient), though small.
* **No replay of the skipped image** in inhibitory-population decoding (0/6, q 0.010).
  * **Consistent** with the rule, which predicts widening from a fixed subset R, not replay of the expected
    assembly.
* **New-image patterns settle within the first session** (+0.20 vs control, 5/5, q 0.016).
  * **Supports** prediction 2 (more stable assemblies with repetition) in inhibitory cells.
  * The timescale (hundreds of presentations) matches A's τ_f (650–950 presentations).

### NEMO: B's simulations vs A's rule

**What B simulated** (`vip_sst/code/nemo.py`, `README.md` §5):
* **Simulator:** NEMO's public simulator (github.com/mdabagia/nemo), unchanged. Standard **fixed k-cap**:
  n = 1000, k = 30, p = 0.4, β = 0.1; 37 steps per 0.75 s slot (≈ 20 ms per step); weights renormalized once per slot.
* **Task:** 8 A + 8 B images and grey as disjoint inputs. 1000 training slots, 1500 familiar, 1500 novel; about 5.7 %
  changes and 1.9 % skips. A readout area reads V1.
* **Inhibition:** NEMO's all-or-none area inhibition, under five schedules (none; reset at every input change, the
  main one; reset at expected onsets; open only during images; open only at expected times).
* **Clocks:** 9 clock inputs plus an empty control (external time cells; NEMO's sequence memory replaying them;
  finite-state-machine counters), with and without 20 % input noise. Weak-clock, no-grey, no-onset-reset and
  sequence-memory controls. **321 runs.**
* **Outcome measure:** the "Vip-like" signal is the share of the next image's assembly already active in the gap. Ramp
  = last 0.12 s minus mid-gap.
* **Results:**
  * No run ramps (−0.02 to +0.01). The largest rise is 0.05 in V1 (0.08 downstream), in the no-grey control.
  * A clock as strong as the image input makes the images' assemblies merge.
  * Weaker clocks leave separate assemblies but no anticipation.
* **B's reading:** NEMO has no general rule for when an area is disinhibited, so a Vip-like ramp would have to be
  designed. B's mapping (Vip = disinhibitory, Sst = inhibitory population) is stated as an assumption, and an on/off
  switch is ruled out by the data.

**Overlapping assumptions**
* Both map VIP → disinhibition of SST and treat that mapping as an assumption.
* Both conclude that inhibition is **graded**, not on/off: A's o·vip term; B's "graded disinhibition".
* Both place SST's per-image response with local inhibition. B notes NEMO folds that into the k-cap; A replaces the
  k-cap with a PV/Lamp5 cap plus an SST threshold.
* Both put the data's learning timescale far slower than NEMO's assembly formation: about 10 steps in PNAS 2020, versus
  hundreds of presentations (B) and A's τ_f.

**Conflicting or differently set parameters**
* **Step size and the VIP lead (withdrawn).** A originally set "VIP acts one step ahead" from a 0.07 s lag. At B's
  ≈ 20 ms step that is 3–4 steps, and the lag is below one imaging frame (A's own caveat). The lead did not hold on dF/F
  (addendum), and A's rule now leaves the VIP lead free.
* **δ_om (SST release 0.24; withdrawn).** Not supported as a timed release (4.1). B finds no Sst excess at skips. A's rule
  now leaves δ_om free.
* **o_fam / o_nov ≈ 2** from partial correlations. B's work and 3.1 show the partial is not specific to VIP vs Lamp5,
  so the ratio may reflect shared-activity removal as much as VIP→SST.
* **a_sst.** B finds no Sst change with training or novel B in this dataset (p = 0.21, 0.71), but a novelty cut in
  Allen Visual Behavior (dF/F). A's value rests on one comparison (4.3).
* **Network size and β.** B uses the demo's n = 1000, k = 30, β = 0.1. A leaves k free and keeps β; no conflict, but
  B shows clock strength relative to stimulus input decides whether assemblies merge, a parameter A's rule does not
  have.

**Do B's simulations already test A's four predictions?** No. B ran NEMO's unmodified k-cap, not A's rule.
* **Prediction 1** (larger assemblies for novel inputs): not simulated. B's excitatory data (×1.53) are empirical
  support, with B's window caveat.
* **Prediction 2** (sparser, more stable assemblies with repetition): not simulated. B's pattern settling is
  empirical support in inhibitory cells.
* **Prediction 3** (a missing input widens the active set, mainly for familiar sequences): not tested. B "draws no
  conclusion about skipped images from the simulations". B's simulations do show that A's e(t) is the hard part:
  NEMO's learning rule did not produce anticipation, and only designed clocks (two rhythmic ones) keep time through a
  skipped image. The VIP half of prediction 3 is data-supported (4a, 5). The SST-release half is weakened (4.1).
* **Prediction 4** (VIP gating stronger for familiar inputs): not tested. B's running result complicates the
  mechanism.

## 6. Sentences in A's documents that the re-computations affect

None of these files was edited at the time of this comparison; they were updated afterwards (see the addendum and the
current `task4_oe/` documents), so the issues below are resolved there. Quoted text is verbatim from the versions at that
time, and the line numbers are historical. The suggestion follows each.

**From re-computation 1 (SST omission dip)**

`task4_oe/README.md`
* l. 75: "4. **Omitted images: VIP rises, SST dips.**" → e.g. "VIP rises; SST shows no response".
* l. 77: "* SST dips 24 % *below* its grey level, but only while the missing image should be on screen (6/6, q = 0.0001)."
  → move out of "Solid". It holds against grey before regular images (−27 %, 6/6) and pre-task grey (−31 %), but not
  against the omission trials' own pre-window (+7 %, 1/6 lower). The grey reference before regular images is inflated
  by backward leak of event deconvolution.
* l. 139–140: "4. A **transient release** when an expected input is missing: SST drops 24 % on a fixed subset of
  cells and the active set widens. This release is only 25–42 % as large for novel sequences." → drop "SST drops 24 %".
  The VIP part and the 25–42 % (VIP-based) remain.
* Limitations ("Calcium kinetics and sub-frame lags"): add that deconvolved events leak backward, which affects any
  reference window that precedes an image.

`task4_oe/vip_sst_summary.md`
* l. 42: "2. **Omitted images: VIP rises, SST falls.**"
* l. 43–44: "SST is −0.0074 below (6/6, q = 0.004)". This is omitted minus regular over 0–0.75 s, mostly the missing
  image response; suggest saying so.
* l. 45–46: "* SST dips *below its grey-screen level* only while the missing image should be on screen (0–0.25 s):
  −0.0016 events, about 24 % below grey (6/6, q = 0.0001). This holds in every OPHYS condition (q ≤ 0.02)."
* l. 47: "* SST then returns to the grey level, whereas VIP stays above it." → "SST stays at the level it had before the
  omission; VIP rises".
* l. 104–105 (Interpretation): "it fires to each image and briefly falls below baseline exactly when an expected image
  is missing."

`task4_oe/inhibition_rule.md`
* l. 36–37: "rises and **SST inhibition is briefly released below its resting level** on a fixed subset of cells. This
  transiently widens the active set."
* l. 83: "θ_i = θ_i · (1 − δ_om · G)   for i in R   # SST dips below its resting level"
* l. 116 (table row `δ_om`): "**≈ 0.24** (SST −24 % below grey) | SST during the missing image (0–0.25 s) is 0.0016
  events below its grey level (0.0066); back at grey level by 0.25–0.75 s | **significant** (6/6, q = 0.0001; every
  OPHYS condition q ≤ 0.02)" → δ_om not set by the data (≈ 0 against the own pre-window; −0.27 to −0.31 against
  leak-affected or out-of-task references).
* l. 169–170 (prediction 3): the widening can still come from VIP and r_om, but not from a measured SST release.
* Optional, l. 115 (`g_om`): "+60 % to +88 %" → +48 % to +100 % depending on the reference (6/6 in all).

**From re-computation 2 (single-cell coupling)**

The count itself is confirmed (149/199 with a calibrated null). Only the wording needs a qualifier.

* `task4_oe/README.md` l. 85: "7. **Most single SST cells are anti-coupled to VIP.** 150/199 SST cells are
  significantly anti-coupled (mean anti-coupled in 6/6 mice, q = 0.048)." → add "after removing Pvalb/Lamp5 activity;
  49/199 without that step; 51/199 anti-coupled to VIP but not Lamp5".
* `task4_oe/vip_sst_summary.md` l. 73–74: "8. **Most single SST cells are anti-coupled to VIP, along a continuum.**" and
  "Of 199 SST cells, 150 are significantly anti-coupled to the VIP population and 34 positively coupled." → same
  qualifier. l. 96 ("VIP-specific coupling at the single-cell level is not established...") is supported and can cite
  51/199.
* `inhibition_rule.md` does not use the single-cell count, so nothing changes there.

**From the extra baseline check (4.3)**, not one of the two requested re-computations; listed for completeness
* `task4_oe/README.md` l. 89: "* SST image responses *rise* with training (+13 %, 6/6, q = 0.027)." → add "raw level,
  T3 → O1; +12 % in 4/6 after subtracting the pre-image level".
* `inhibition_rule.md` l. 109 (`a_sst`): the "significant" label applies to the raw T3 → O1 comparison only.

## Files in this folder

| File | What it is |
|---|---|
| `step1_inventory.md` | Step 1 inventory (methods table, comparability) |
| `out/step2_*.csv` (local script `step2_compare.py`) | A re-pooled to B's stages; B with BH and without 782149 |
| `out/step3a_*.csv` (local script `step3a_omission_dip.py`) | SST/VIP omission window vs five references; leak diagnostic |
| `out/step3b_*.csv(.gz)` (local script `step3b_cell_coupling.py`) | Single-cell coupling to VIP and Lamp5, partial and residual, calibrated null (≈ 4 min) |
| `out/step3c_baseline_check.csv` (local script `step3c_sst_baseline.py`) | Raw vs baseline-subtracted responses by stage |

The `step*.py` scripts and their logs (`out_step*.log`) are local only and not included in the repository. They read
only `task4_oe/data` and `vip_sst/results`. The tracked tables in `out/` carry every number in this note.

---

## Addendum (2026-12-08): VIP–SST directionality on dF/F

The lag/asymmetry analysis (A's Step 2b B) was rerun on dF/F (local script `step5_lag_dff.py`, not shared). The dF/F traces were streamed from the
public bucket for the 69 sessions with ≥ 5 SST cells and cached in `~/crosscheck_vip_sst_data/dff_pop/`. Everything else
was kept the same: time grid, cells (counts match the event populations in 69/69 sessions), controls, null and
mouse-level BH family. Run on the cached events, the same script reproduces A's original values (max difference ≈ 1e-16).

| Mouse-level test (dF/F, 6 mice) | Mean | Mice negative | p (t) | q (BH) |
|---|---|---|---|---|
| Vip–Sst asymmetry | −0.015 | 3 | 0.24 | 0.36 |
| Vip–Sst minus Lamp5–Sst asymmetry | −0.035 | 5 | 0.15 | 0.33 |
| Vip–Sst minus Pvalb–Sst asymmetry | −0.014 | 3 | 0.38 | 0.49 |
| Lag of the Vip–Sst minimum (s) | +0.106 | 1 | 0.052 | 0.33 |

* **Decision rule** (judge by the controls, not the absolute lag): VIP–SST is more asymmetric than **both** controls in
  **2 of 6 mice**, so "VIP leads SST" is **not supported**. On events the same comparison gave 6/6.
* **Without 782149:** no test reaches q < 0.37.
* **Sessions significant vs the shift null:** 25 negative and 6 positive (of 69) for Vip–Sst; 4 negative and 37 positive
  for Lamp5–Sst.
* **Time-reversal check:** reversing the residual traces flips every asymmetry exactly (max |forward + reversed| ≈ 1e-15;
  "more asymmetric than both controls" becomes 0/6). For a circular cross-correlation this is guaranteed, so it confirms
  the sign convention rather than testing biology.
* The documents in `task4_oe/` were updated accordingly. Per-session and per-mouse tables:
  `out/step5_ccf_dff*.csv`, `out/step5_family_dff*.csv` (the script and its logs are local only).
