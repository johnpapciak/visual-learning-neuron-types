# Cross-check of the two VIP–SST analyses: Step 1 inventory

Read-only comparison of `task4_oe/` (Omar) and `vip_sst/` (Charan). Every number below is quoted from a saved output:
`vip_sst/results/*.csv` and `vip_sst/README.md`, or `task4_oe/data/*.csv` and the executed notebooks / summaries in
`task4_oe/`. Nothing has been re-run yet.

## 1. What is in `vip_sst/`

* **No notebooks.** Analysis is in 11 Python scripts (`code/`, 4,320 lines). Each script writes CSV tables to
  `results/` (22 files) and `figures.py` draws 7 figures (`figures/fig1–fig7`, PNG + PDF) from those tables. The saved
  CSVs are the outputs; they can be read directly.
* **Data are not on this machine.** The scripts read `allen_visual_learning_data/derived/` (built by
  `code/build_data.py`, ≈10 GB, downloads from S3). That folder does not exist here, so their code cannot be re-run
  without the download. `visual_behavior.py` also downloads part of Allen Visual Behavior; `nemo.py` needs NEMO's code
  and takes about 2 h.
* **Questions addressed** (README sections):
  1. How Vip and Sst respond around shown, skipped and changed images, and how that changes with learning
     (`responses.py`, Fig 2–3).
  2. Whether the novel-image effects come from novelty or from image identity, tested in the separate Allen Visual
     Behavior dataset with A-first and B-first mice (`visual_behavior.py`, Fig 4).
  3. Whether Vip and Sst are anticorrelated: population residual correlations, plus single Sst cells' coupling to Vip
     with a calibrated null (`coupling.py`, Fig 5a–c).
  4. Pre-change activity on hits vs misses (`behavior.py`, Fig 5d).
  5. Running on grey screen vs during images (`running.py`, Fig 6).
  6. Replay at skipped images and settling of new-image patterns (`patterns.py`, Fig 7b–c).
  7. NEMO: reading of the literature plus 321 simulations with NEMO's public simulator (`nemo.py`, Fig 7d).
  8. Group checks: Vip–Chat link, three omission measures on common footing, recount of task 1 sign tests
     (`group_checks.py`).
* A combined group draft that quotes these results is at the repo root (`combined_findings_draft.md`).

## 2. Methods side by side

| | **Ours (`task4_oe/`)** | **Theirs (`vip_sst/`)** |
|---|---|---|
| Signal | Deconvolved events | Events for responses; **both dF/F and events** for correlations (dF/F is the headline for coupling, single cells and running) |
| Time base | Native frame grid per session (dt = 0.093 or 0.105 s); aligned traces interpolated to a common grid in seconds | Every trace averaged into **0.125 s bins** in seconds (six bins per 0.75 s slot), so both frame rates map to the same bins |
| Image response | Mean 0–0.5 s, **no baseline subtraction**, per tracked neuron | Population mean over [0.125, 0.375) **minus a pre-image trough** [−0.375, −0.25) |
| Omission measure | (a) [0, 0.75) after omission minus after a regular image; (b) omission [0, 0.25) and [0.25, 0.75) minus the **late-grey level [−0.25, 0) before regular images** | "Skip excess": raw level over [0.375, 0.75) of skipped minus shown slots, no baseline. They chose the window to avoid deconvolution leaking backward |
| Correlation timescale | Frame by frame within the task epoch | One value per **0.75 s slot** (mean of six bin residuals) |
| Removed before correlating | Stimulus template by (presentation type × time since onset), then running speed | Context template by (slot kind × **image identity × lick × reward**) per bin, then running speed and its change |
| Partial correlation | Controls for Pvalb + Lamp5 residual populations (also a full 4×4 partial matrix) | Same controls (each pair controls for the other two types) |
| Mice | 6 | 6 (Visual Learning); 49 more mice in Allen Visual Behavior for novelty |
| Sessions | 78 image sessions, 76 extracted; **69 used for SST populations** (≥5 SST cells) | **65** typed image-stage sessions; **no minimum SST count** |
| Stages | T3, T4, T5, O1 (familiar A), O4 first (novel B), O4 second, O6 kept **separate** | imagesA_early (T3), imagesA_late (**T4+T5 pooled**), familiar_A (O1), novel_B_first, **novel_B_repeat = second O4 + O6 pooled** |
| Coverage gaps | 782149: 7 of 14 sessions fail ≥5 SST (incl. its novel-B session) | familiar_A lacks **804363** (no typed cells); novel_B_first lacks **782149** |
| Neuron identity | (mouse, hcr_id), via the shared `results/neuron_features.csv`; duplicate ROIs of one HCR cell averaged | Labels are joined per mouse (file per mouse), then a cell is keyed by mouse + ROICaT track id; HCR ids claimed by >1 track or >1 ROI are **dropped**; a cell must be confidently labelled in **every** session; planes joined only if ROI counts match |
| SST cells | 199 (single-cell analysis) | 163 (single-cell analysis) |
| Population vs single cell | Population for coupling/omission/stages; tracked single cells for plasticity, omission "same cells", SST coupling | Population for almost everything; single cells for Sst/Pvalb coupling to Vip and pattern analyses |
| Nulls / controls | Circular time-shift null (500 shifts ≥ 60 s); partial r; no-stimulus-change control for homeostasis; Lamp5–SST and Pvalb–SST as control pairs | Vip–Sst ranked against Pvalb–Sst and Lamp5–Sst (z differences); circular shift null **calibrated** by pairing cells with Vip from other sessions (factor 1.26); Allen Visual Behavior A-first/B-first to separate novelty from image set |
| Statistics | Mouse = unit; t-test primary, exact sign-flip, n mice agreeing; **BH within each table** | Mouse = unit; one-sample t-test, n mice agreeing; **uncorrected** |
| End-of-recording omissions | Aligned windows outside the recording are NaN and dropped (`t4lib` `valid`) | Slot must have intact neighbours and a full window (`event_masks`); NaN windows dropped |

## 3. Which findings can be compared

**Directly comparable** (same question, close enough method to compare numbers)
1. Raw / residual VIP–SST correlation and the partial correlation controlling for Pvalb + Lamp5.
2. Image-response changes by subclass with training (A early → late) and with novel B, and the drop on re-exposure.
3. VIP omission response: present with familiar images, smaller for novel B, back with re-exposure.

**Roughly comparable** (same question, different measure or grouping)
4. SST at omissions: our dip below grey in [0, 0.25) vs their skip excess in [0.375, 0.75) and their trace description.
5. SST response vs familiarity: our within-cell raw 0–0.5 s vs their baseline-subtracted population.
6. When opposition is strongest: our image/grey/running/stationary partials vs their still/running residual r and
   grey-screen correlation in `running.py`.
7. Single SST cells anti-coupled to VIP: our partial, events, frame level, Stouffer z vs their residual r, dF/F, slot
   level, calibrated z.
8. VIP pre-image ramp: our ramp-coupling test vs their learned-ramp measure.

**Only in ours:** VIP leads SST (lag analysis); opposition strength by learning stage; engagement epochs;
same-cells VIP omission tracking; per-cell plasticity models and the homeostasis test; gene predictors of SST coupling;
the inhibition rule.

**Only in theirs:** novelty vs image identity in Allen Visual Behavior; hits vs misses before changes; running on the
grey screen; Pvalb/Lamp5 also ramp and rise at skips; change-vs-repeat responses; no replay at skips; settling of
new-image patterns; Vip–Chat; NEMO simulations.

## 4. Early flags for Step 3 (not yet tested)

* **Our SST "24 % below grey" may partly come from the reference window.** Our grey level is [−0.25, 0) before regular
  images. Their README says event deconvolution leaks the next image's response backward into that window, which would
  raise the grey reference. A re-computation against an earlier grey window would test this, using our cached aligned
  traces.
* **Our 150/199 anti-coupled SST cells** use an uncalibrated shift null with Stouffer z over sessions. Their calibration
  found a shift null too narrow by a factor of 1.26 on their data, and 123 of our 199 cells are also "anti-coupled" to
  Lamp5.
* **Their pooling hides two of our distinctions:** novel_B_repeat mixes the second O4 with O6, and imagesA_late mixes
  T4 with T5.
* **Their populations include sessions with < 5 SST cells,** mostly from 782149. That mouse is their only one with a
  negative events residual r (−0.08).
