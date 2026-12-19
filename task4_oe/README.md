# Task 4 — Plasticity of inhibitory neurons and a candidate inhibition rule

**Question.** How do molecularly identified inhibitory neurons in mouse primary visual cortex change their activity as images
become familiar? How do VIP and SST interneurons interact? Can these findings be turned into an inhibition rule for the NEMO
assembly model?

**Data.** Allen Institute Visual Learning dataset: two-photon calcium imaging during an image-change detection task.
* 6 mice, 78 image sessions (2 of them unusable, see Step 1).
* Neurons were identified after the fact by HCR gene labelling (Pvalb, Sst, Vip, Lamp5; Sncg dropped as too rare) and tracked
  across sessions.
* Learning stages:
  * T3, T4, T5 = image training with set A
  * O1 = OPHYS 1, familiar set A
  * O4 = OPHYS 4, novel set B (first session = "novel", second = "B 2nd")
  * O6 = OPHYS 6, set B repeated, mostly unrewarded

Everything for this task is in `task4_oe/`. Large intermediate data are in `~/task4_data`, reached through the symlink
`task4_oe/data` (git-ignored; moved out of iCloud).

---

## Methods in brief

**Activity measure.** Deconvolved event traces, not ΔF/F.
* A neuron's **response** to an image is its mean event rate 0–0.5 s after onset, with no baseline subtraction.
* **Pre-stimulus activity** (−0.25 to 0 s) is kept as a separate measure.
* All windows and lags are defined in seconds. This matters because mice 782149 and 804363 were imaged at 9.48 Hz and the
  others at 10.74 Hz; traces averaged across sessions are first interpolated onto a common time axis.

**Neuron identity.** (mouse, HCR cell id). Duplicate ROIs of the same HCR cell are averaged, as in the shared Task 1 table
`results/neuron_features.csv`.

**Population traces.** Per session and subclass, the population-average event trace. SST population averages are used only
in sessions with ≥ 5 SST cells (69 of 76 sessions).

**Statistics.**
* The **mouse is the unit**: values are averaged over a mouse's cells and sessions, then tested across mice.
* The primary test is a one-sample t-test; an exact sign-flip test is also run, and the number of mice agreeing in sign is
  reported.
* Benjamini–Hochberg (BH) correction is applied within each table.
* With 5 mice a sign-flip test cannot go below p = 0.0625, so the t-test is primary.
* Every population result is repeated without mouse 782149, which has only 1–6 SST cells per session.

**Key term.** **Opposition strength** = −(partial VIP–SST correlation): how negative the VIP–SST correlation is after
removing the image-locked response, running speed, and activity shared with Pvalb and Lamp5.

| Step | What was done | Notebook |
|---|---|---|
| 1 | Streamed event traces, stimulus and trial tables and running speed for every image session from the public S3 bucket. Built per-subclass population traces, traces aligned to images, changes and omissions, and per-neuron responses to every presentation. Verified that the shared table's neurons map onto the right traces. | `01_step1_building_block.ipynb` |
| 2 | VIP vs SST at the population level: correlation within each session (vs a time-shift null), activity around expected and omitted images, and change across stages. | `02_step2_vip_sst.ipynb` |
| 2b | When VIP and SST interact (image, grey, omission, running, engagement); which one leads (lagged correlation with control pairs); which single SST cells are anti-coupled to VIP (genes, clusters, depth; tracked cells). | `03_step2b_vip_sst_deeper.ipynb` |
| 3 | Plasticity of tracked neurons: responses across stages; homeostatic test (baseline and change on separate trials, shuffle null, no-stimulus-change controls); stimulus-specific test (novel set B as the control); model comparison per subclass; VIP omission responses in the same cells; per-cell VIP–SST opposition. | `04_step3_plasticity.ipynb` |
| 4 | Candidate inhibition rule for NEMO, with parameters set by the measurements. | `inhibition_rule.md` |

---

## Results

### Solid (significant after BH correction, consistent across mice)

1. **The data mapping is sound.**
   * In all 78 sessions, the shared table's ROIs equal the NWB soma ROIs exactly, and every trace column points to the
     right cell.
   * Cell counts match the table in all 76 extracted sessions.
   * Per-neuron responses agree with Task 1 (median Spearman r 0.59–0.73 for change responses).
   * Two sessions have no co-registration rows, so they cannot be typed.
2. **VIP–SST becomes negative only after removing shared Pvalb/Lamp5 activity (6/6 mice in both analyses), and
   specificity to VIP is not established (VIP–SST vs Lamp5–SST: p = 0.15 here, 0.076 in `vip_sst/`).**
   * Raw population traces are slightly *positively* correlated (+0.06), because all interneurons co-vary with running and
     brain state.
   * The partial correlation is −0.12, negative in 6/6 mice (q = 0.0007), and below the time-shift null in 66/69 sessions.
     `vip_sst/` finds the same: −0.18 on events, −0.25 on dF/F, 0/6 mice above zero.
   * The same control step also pushes Lamp5–SST slightly negative (−0.04, n.s.). VIP–SST is not significantly more
     negative than Lamp5–SST (−0.078, 4/6 mice, p = 0.15).
3. **When the opposition is strongest.**
   * It is strongest while an image is on screen (−0.16 vs −0.11 in grey; 5/6, q = 0.019).
   * (The earlier "VIP leads SST" result did not survive a dF/F check; see Not supported.)
4. **Omitted images: VIP rises; SST shows no response.**
   * When an expected image is missing, VIP rises under every reference window tested: +48 % to +100 % (6/6 mice). The
     references are grey before regular images, the omission trials' own pre-window and the pre-task grey screen.
   * SST has no response and no rebound. An earlier version reported an SST dip 24 % below grey. That was an artifact of
     the reference window: deconvolution smears the next image's response backward into the grey period before a regular
     image. The dip is absent against the omission trials' own pre-window (+7 %, 1/6 mice lower) and in dF/F
     (`crosscheck_vip_sst/comparison.md` §4.1).
5. **The VIP omission response needs a familiar sequence and lives in a stable set of cells.**
   * It drops with novel images: to 25–50 % of its familiar size depending on the measure (25 % population omitted −
     expected; 42 % per cell vs grey; ≈ 50 % `vip_sst/` skip excess) (6/6, q = 0.004–0.013).
   * It recovers to 78–83 % after one more session (6/6, q = 0.016–0.026).
   * Recovery is mostly the *same* cells strengthening: ≈ 83 % from cells that were already responsive (q = 0.018).
   * The responding cells are largely the same with familiar A and re-familiarised B (ρ = 0.81, q < 0.0001).
6. **Novelty weakens VIP–SST opposition in quiet periods.** When stationary, the partial correlation rises by +0.15 with novel
   images (5/5, q = 0.011) and falls again on the second B session (5/5, q = 0.027).
7. **After removing Pvalb/Lamp5 activity, most single SST cells are anti-coupled to VIP.**
   * 149/199 SST cells are significantly anti-coupled under a calibrated null. The mean cell is anti-coupled in 6/6 mice
     (q = 0.048). The anti-coupling forms a continuum, not a separate subset.
   * 123 of the 199 are also anti-coupled to Lamp5. Only 51 are anti-coupled to VIP but not to Lamp5.
   * Without removing Pvalb/Lamp5 activity, the count drops to 49/199 (`vip_sst/`: 60/163 on dF/F).
8. **Familiarity changes responses in opposite directions for different subclasses.**
   * Vip and Lamp5 image responses jump with novel images (+78 %, +83 %; 6/6, q = 0.020–0.027).
   * Vip omission responses drop with novel images (6/6, q = 0.041; confirmed by `vip_sst/`). Pvalb's do too on this
     measure (6/6), but not on `vip_sst/`'s skipped-minus-shown events measure (1/4 mice up).
   * (The SST rise with training is now under Moderate.)
9. **Which pattern fits each subclass.** For Vip and Lamp5, a cell's change is predicted mainly by stimulus history
   (familiarity) (held-out-mouse skill 0.26–0.30, 6/6, q ≤ 0.011).

### Moderate (same sign in ≥ 5/6 mice, but not significant after correction, or dependent on one mouse or test family)

* **Familiarity lowers responses of Pvalb, Vip and Lamp5:**
  * −19 % to −28 % from T3 to O1 (q = 0.05–0.07);
  * −18 % to −27 % after one session of set B (q = 0.05–0.12).
* **Pvalb image responses rise with novel images** (+62 %, 6/6, q = 0.066). The Task 1 consistency check (Pvalb change
  responses larger for novel B than familiar A) holds in 6/6 mice (sign-flip p = 0.031; t-test p = 0.13).
* **Novel B responses return to or above early-training levels** (+24 % to +36 %, 5/6 per subclass): the decreases are specific
  to the trained images.
* **VIP–SST opposition strengthens with training (T3 → O1).**
  * The residual correlation change is significant (6/6, q = 0.026).
  * The partial correlation reaches q = 0.07 (q = 0.019 without mouse 782149).
  * In the *same* SST cells: q = 0.026 in Step 3's table and q = 0.059 in Step 2b's table.
* **Novelty lowers opposition overall**, pooled over epochs (partial r +0.08, 5/5, q = 0.14).
* **SST image responses rise with training, but this depends on the measure.**
  * Significant for the raw response at OPHYS_1 (T3 → O1 +13 %, 6/6, q = 0.027).
  * After subtracting pre-image activity: +12 %, 4/6 mice, n.s. From T3 to T4+T5: +8 %, 4/6, n.s. This matches
    `vip_sst/` (4/6, p = 0.21).
* **SST responses track familiarity of set B:** they rise on the second B session (+24 %) and dip for novel B (−13 %) (5/6 each, n.s.).
* **Molecular trends in SST coupling:**
  * Calb2-type SST cells are more anti-coupled to VIP (6/6, q = 0.16).
  * More anti-coupled cells express more *Sst*, *Calb2* and *Npy* (5/5 mice, q ≈ 0.07–0.08).

### Not supported

* **Homeostatic set-point plasticity.** Cells above their population's level decrease and cells below increase (slopes ≈ −0.3,
  q ≤ 0.004). But the same reversion appears **between two sessions with no stimulus change** (−0.28 to −0.32), so it is
  general day-to-day reversion. It cannot be separated from measurement variation and is not tied to learning. It is left
  out of the rule.
* **A raw VIP–SST anticorrelation.** The raw correlation is slightly positive.
* **An SST dip below grey while an expected image is missing.** It came from the reference window (Solid 4).
* **A trial-by-trial "VIP ramps, then SST dips" before expected images** (ramp coupling +0.06, n.s.).
* **VIP-specific anti-coupling of single SST cells.** Coupling to Lamp5 is similar (q = 0.33). Only 51/199 cells are
  anti-coupled to VIP but not Lamp5.
* **Gene, cluster or depth predictors of SST coupling.** None survive correction, and leave-one-mouse-out prediction is
  unreliable.
* **VIP leads SST.**
  * On events, the VIP–SST correlation is most negative about 0.07 s after VIP activity, and the asymmetry is larger than
    for the Lamp5–SST and Pvalb–SST controls (6/6 mice, q = 0.031–0.034).
  * On dF/F (same 69 sessions, cells, controls and tests), VIP–SST is more asymmetric than both controls in only 2/6 mice.
    VIP minus Lamp5: 5/6 more negative, q = 0.33. VIP minus Pvalb: 3/6, q = 0.49. The VIP–SST asymmetry itself: 3/6,
    q = 0.36.
  * The events result may come from cell-type differences in deconvolution and is below one frame, so directionality is
    not established (`crosscheck_vip_sst/step5_lag_dff.py`).
* **Changes in the VIP–SST lead–lag pattern with learning** (q ≥ 0.17).

**Future work (not done):** ensemble analysis, starting with co-activity between pairs of tracked neurons. No result in
this project measures ensembles or assemblies directly; the rule's assembly predictions (§6 of `inhibition_rule.md`) are
untested.

### Cross-check with `vip_sst/`

This analysis was cross-checked against an independent analysis of the same data (`vip_sst/`). The full comparison is in
`crosscheck_vip_sst/comparison.md`.

**Confirmed**
* Raw and residual VIP–SST correlations are about 0 to +0.09, and the partial correlation is negative in 6/6 mice in both
  analyses.
* Vip, Pvalb and Lamp5 image responses fall with training, jump for novel B and fall again on re-exposure; SST does not
  jump.
* The VIP omission response drops for novel images and recovers on re-exposure. Recovery is already present on the second
  B session, before OPHYS 6.
* The VIP omission rise holds under every reference window (+48 % to +100 %, 6/6 mice).
* The single-cell count is robust to a calibrated null (149/199, was 150).

**Corrected**
* The SST dip below grey at omissions was an artifact of the reference window and is withdrawn (Solid 4).

**Weakened**
* Specificity of VIP–SST opposition to VIP over Lamp5 is not established (Solid 2).
* "Most single SST cells are anti-coupled to VIP" holds only after removing Pvalb/Lamp5 activity (Solid 7).
* The SST rise with familiarity depends on the measure (now Moderate).

**Withdrawn after a dF/F check**
* VIP leads SST. On dF/F, VIP–SST is more asymmetric than both control pairs in only 2/6 mice, and no test survives BH
  correction (Not supported). A time-reversal check flips every asymmetry, confirming the sign convention.

---

## The candidate rule, in one paragraph

Replace NEMO's fixed top-k cap with four parts (`inhibition_rule.md`):

1. An **effective cap that is about 1.6–1.8 × larger for novel inputs** and shrinks, input by input, over roughly one
   session's exposure (fast PV/Lamp5-like inhibition).
2. A **slower SST-like threshold that grows with familiarity** (weak evidence: it depends on the response measure).
3. **VIP opposition to SST that about doubles from novel to familiar inputs**, is ~1.5 × stronger while an input is present,
   with no assumed lead of VIP over SST (directionality was not supported on dF/F). (Specificity to VIP over Lamp5 is not
   established.)
4. A **transient release** when an expected input is missing, driven by the VIP rise: the active set widens on a fixed
   subset of cells. This release is only 25–50 % as large for novel sequences, depending on the measure (25 % population
   omitted − expected; 42 % per cell vs grey; ≈ 50 % `vip_sst/` skip excess). The size of the SST drop is a free
   parameter; the earlier 24 % value was a reference-window artifact.

The rule makes four predictions that differ from fixed top-k:
* larger assemblies for novel inputs;
* sparser, more stable assemblies with repetition;
* a missing input widens the active set mainly for familiar sequences;
* state (VIP) gating is stronger for familiar inputs.

---

## Limitations

* **Correlational, population-level evidence.** There was no manipulation. "Opposition" and "coupling" are statistical
  relationships between population activities, not synaptic connections. Most SST results rest on population averages.
* **Activity is not delivered inhibition.** We measured interneuron activity. The rule assumes inhibitory output scales with
  activity, and that fast-interneuron activity tracks the size of the active excitatory set.
* **Calcium kinetics and sub-frame lags.** Events are deconvolved from a calcium indicator. The 0.07 s VIP lead seen on
  events is shorter than one imaging frame (0.093–0.105 s), and differences in indicator or deconvolution kinetics between
  cell types could create apparent lags. It did not hold on dF/F, so no lead is claimed.
* **Deconvolution leaks backward in time.** Events in a window are partly estimated from later fluorescence. A grey
  window just before an image therefore carries part of that image's response. Any reference window that precedes an
  image is affected; this produced the retracted SST omission dip.
* **Mostly inhibitory neurons.** Only typed inhibitory neurons were analysed. Excitatory activity, and therefore assembly
  size, is inferred, not measured.
* **Small SST numbers.** 13–35 SST cells per session (199 SST cells in total); 95–132 tracked SST cells per transition.
* **Mouse 782149.** It has 1–6 SST cells per session, so 7 of its 14 sessions are excluded from SST population analyses. It
  also has a low HCR match rate. Results are reported with and without it; a few depend on it (noted above).
* **Few animals.** 5–6 mice per test limits power. Several effects are consistent in every mouse yet not significant after
  correction.
* **Confounds.** Familiar vs novel comparisons are confounded with session order and exposure history. OPHYS 6 is largely
  unrewarded and disengaged.
* **Data quirks.**
  * Imaging rate differs by mouse; handled by defining everything in seconds.
  * Gene panels differ across mice: 20 shared genes were used.
  * Transcriptomic clusters are numbered per mouse, so cells were compared by marker name.
  * The per-cell omission test is very sensitive (~190 omissions per session), so the continuous measures carry the VIP
    "same cells" conclusion more than the responsive / non-responsive categories.

---

## Reproducing

Environment: conda env `coms` (`environment.yml`), plus `nbconvert` (already in the env). Data stream from the public
`aind-open-data` bucket. Run from the repository root:

```bash
python task4_oe/step1_roi_precheck.py      # ~1.5 min: ROI mapping check, all 78 sessions
python task4_oe/step1_extract.py           # ~6 min, 4 workers: Step 1 products → data/sessions/
python task4_oe/step2b_extract_sst.py      # several minutes, 4 workers: per-neuron SST traces → data/neuron_traces/
python task4_oe/step2b_compute.py          # ~1.5 min: Step 2b measures → data/step2b_*.csv
cd task4_oe && python build_notebooks.py 01 02 03 04
for nb in 01_step1_building_block 02_step2_vip_sst 03_step2b_vip_sst_deeper 04_step3_plasticity; do
  jupyter nbconvert --to notebook --execute --inplace $nb.ipynb; done
```

Use the `coms` environment's `jupyter`. Notebook 02 computes and caches `data/step2_session_measures.csv` on its first run.
Notebook 04 recomputes the Step 3 neuron table in memory if `data/step3_neuron_sessions.csv.gz` is missing (it does not save
it). The notebooks are generated from `build_notebooks.py`,
`build_nb02.py`, `build_nb03.py` and `build_nb04.py`, so edit those rather than the `.ipynb` files.

---

## File index

| File | Contents |
|---|---|
| `README.md` | This summary |
| `inhibition_rule.md` | Step 4: candidate inhibition rule, parameters, assumptions, predictions |
| `vip_sst_summary.md` | Steps 2 + 2b summary for sharing (VIP vs SST) |
| `01_step1_building_block.ipynb` | Step 1: extraction checks, Task 1 consistency check, aligned population traces |
| `02_step2_vip_sst.ipynb` | Step 2: VIP vs SST at the population level |
| `03_step2b_vip_sst_deeper.ipynb` | Step 2b: epochs, directionality, single SST cells |
| `04_step3_plasticity.ipynb` | Step 3: plasticity of tracked neurons |
| `t4lib.py` | Shared paths, session table, S3 access, ROI check, extraction, common time axis |
| `t4step2.py`, `t4step2b.py`, `t4step3.py` | Analysis functions for Steps 2, 2b, 3 |
| `t4plot.py` | Figure style (validated colour-blind-safe palette, direct labels) |
| `step1_roi_precheck.py`, `step1_extract.py`, `step2b_extract_sst.py`, `step2b_compute.py` | Extraction and computation scripts |
| `build_notebooks.py`, `build_nb02.py`, `build_nb03.py`, `build_nb04.py` | Notebook sources |
| `figures/step1_aligned_population.png` | Population traces around images, changes, omissions (familiar vs novel) |
| `figures/step2_fig1_vip_sst_correlation.png` | VIP–SST correlation: example, partial correlation by pair, vs null |
| `figures/step2_fig2_expected_omitted.png` | VIP and SST around expected and omitted images; split by VIP ramp |
| `figures/step2_fig3_across_conditions.png` | VIP–SST measures across learning stages |
| `figures/step2b_figA_epochs.png` | Opposition by epoch and stage |
| `figures/step2b_figB_directionality.png` | Lagged correlations and lead–lag asymmetry |
| `figures/step2b_figC_sst_cells.png` | Single SST cells: coupling distribution, predictors, tracked cells |
| `figures/step3_fig1_responses.png` | Responses by subclass across stages |
| `figures/step3_fig2_homeostasis.png` | Homeostatic test with no-stimulus-change controls |
| `figures/step3_fig3_stimulus_vs_homeostatic.png` | Stimulus-specific changes and model comparison |
| `figures/step3_fig4_vip_omission_sst_opposition.png` | VIP omission responses in tracked cells; per-cell SST opposition |
| `data/` → `~/task4_data` (git-ignored) | `sessions/` per-session products; `neuron_traces/` SST traces; `sessions.csv`, `extract_summary.csv`, `roi_precheck.csv`, `step2*_*.csv`, `step3_neuron_sessions.csv.gz` |
