# Task 2: Full-Run Results (6 mice, v3 notebook)

This file covers the full run of `task2_genes_beyond_label_v3.ipynb`. It used all 6 mice and 23 sessions, with 1000 permutations per test.

**Where the numbers come from:**
- **Main results:** `task-2/outputs/` (step 1–8 tables plus the per-cell and per-ROI tables), written by the v3 full run on Dec 4. Bare file names below like `step4_main_results.csv` are in this folder.
- **The v3 notebook** (`task-2/task2_genes_beyond_label_v3.ipynb`) now holds the full-run outputs: `QUICK_TEST=False`, "64 significant". The first upload of this notebook held the one-mouse quick-test outputs (323 cells, "Vip omission 46.6%"); those are still in the git history. The notebook writes its tables to `allen_visual_learning_data/task2_outputs/` on the machine that runs it; they were copied to `task-2/outputs/`.
- **Checks added after the cross-task audit** (marked **[re-run]**): `task-2/post_reconciliation/task2_reconciliation_reruns.ipynb`, with outputs saved inside it and tables in `task-2/post_reconciliation/outputs/` (`fix8_*`, `fix9_*`, `depth_check.csv`). The depth check is also a standalone script, `post_reconciliation/task2_depth_check.py`.

> **Units.** "ΔR² = 10%" means: among neurons of the *same subclass in the same mouse*, the genes predict 10% of the differences in that response. The prediction is always tested on cells the model never saw.
>
> **Measures.** All responses are dF/F with a pre-stimulus baseline.
> - Image and change responses: 0–0.5 s minus −0.25–0 s.
> - **Omitted-image response:** 0–0.75 s after the omitted onset, minus −0.25–0 s.
>
> Tasks 3 and 4 use deconvolved events instead (see `reconciliation/overview.md`, glossary).
>
> **Sessions.** O1 = familiar A. First OPHYS_4 = **B day 1 (novel)**. Second OPHYS_4 = **B day 2 (second exposure)**; it is not novel. In code these are `familiar`, `novel_early` and `novel_late`. The code's `delta_novel` is the **change from the first to the second B session**.

### Changes after the cross-task audit (Dec 2026, `reconciliation/task2_fixes.md`)

1. **Vip–Chat is no longer called "replicated".** Four mice (788406, 790322, 800995, 804363) were in the discovery screen, not just 800995.
   - In the two independent mice (782149, 800792): β = 0.0036 ± 0.0039, one-sided p = 0.18, positive in 1/2. **[re-run]**
   - It stays a lead for future work (§7).
2. **Sst omitted-image effect checked for image-response size [re-run].**
   - It drops from 24.5% to **20.8%** when each cell's repeated-image response is controlled, and stays significant and transferable.
   - Because Sst has no omission response on events, a caveat remains: the leftover effect may reflect dF/F decay kinetics rather than omission coding (§3.1).
   - **Lamp5's omitted-image effect does not survive** also controlling for the change response (7.9% → 2.8%).
3. **Wording.**
   - "Novel day 2" → "B day 2 (second exposure)".
   - Hit − miss: now cites Task 1 as well.
   - NEMO sentence: "one population per subclass" (Task 4's rule), not "one rule per subclass".
4. **Statistics.** The Vip–Chat p-value treats cells as independent; the mouse-level count is now given next to it. The depth check is now traceable.

---

## 0. The answer in one paragraph

**Yes, genes add something beyond the subclass label, but only a modest amount, and only for some kinds of responses.**

- Within Vip, Sst and Lamp5 cells, gene expression predicts **5–25%** of the cell-to-cell differences in responses to **omitted images and image changes**.
- These effects transfer to mice the model never saw. They survive the robustness checks, including stricter controls for cortical depth.
- **Omitted-image effects, after controlling each cell's image-response size [re-run]:**
  - Sst: 24.5% → 20.8%.
  - Vip: 18.1% → 12.7%.
  - Lamp5 omission largely disappears once the change response is also controlled.
  - Caveat: on dF/F, the Sst omitted-image value mostly reflects the missing image response (§3.1).
- **Hit − miss coding:** neither the subclass label (Task 1) nor the gene panel predicts it (genes < 5%, an effect size the design could detect).
- Pvalb effects are small, and about half of each one is explained by cortical depth.
- **Vip–Chat is a lead, not a replicated finding.**
  - The pooled data are consistent with it.
  - Only two mice were not part of the discovery screen, and in them it is positive in 1 of 2 (p = 0.18) **[re-run]**.
- Even the best case explains only about 30% of the reliable variation. **Most of what makes neurons within a subclass differ is not captured by these ~15 genes.**

This is **verdict 2** from the reporting guide: *"Sub-type matters for specific functions."*

---

## 1. Data that went in

| | Pvalb | Sst | Vip | Lamp5 | Sncg |
|---|---|---|---|---|---|
| Cells (familiar) | 601 | 142 | 601 | 441 | 31 |
| Cells (change from first to second B session) | 486 | 95 | 515 | 361 | 27 |
| Mice | 6 | 6 | 6 | 6 | 5–6 |
| Genes used as predictors | 15 | 16 | 14 | 15 | 14 |

- **23 sessions** were used: 6 mice × (2 familiar A + B day 1 + B day 2). Mouse 790322 has only 1 familiar session.
- **OPHYS_6 (B repeated, likely extinction) was excluded.**
- Each subclass uses **14–16 genes**, not 25. The rest were dropped by the "≥ 10 dots in ≥ 20% of cells" rule and by removing other subclasses' marker genes. Use these numbers when you report, not "25".
- **Sncg (~30 cells) is too small to test anything** (power ≤ 20% even for a 20% effect). Report it as "inconclusive, too few cells" and leave it out of the conclusions.
- **Cell counts.** 1,785 is Task 2's count of cells with familiar data. The canonical project-wide count is in `reconciliation/overview.md`: 2,212 typed inhibitory neurons in image sessions.

---

## 2. Finding 1: there is plenty of reliable variation to explain (Steps 1–2)

- **Within-session reliability** is 0.85–0.99 for most measures (`step1_reliability.csv`).
- The stricter **agreement between the two familiar sessions** (`step2_pooling.csv`, `cross_session_r`) is 0.55–0.90. Converted to the trait ceiling used for familiar targets, that gives 0.71–0.95.
- **The weakest measure is hit_minus_miss:** day-to-day r is 0.46–0.62, and the trait ceiling is 0.63–0.77.

**What it means.** Neurons within a subclass really do differ, consistently from one day to the next. A null result for genes therefore can't be blamed on noisy data.

**Caveat to state.** The within-session ceilings (~0.95) are inflated by slow changes within a session; we found this earlier with the first-half/second-half test. That's why the "% of explainable variance" numbers use the trait ceiling wherever it exists.

---

## 3. Finding 2: the main test (Step 4)

The test asks how much the genes improve prediction **beyond the subclass label, mouse, depth, noise, GFP and background staining**.

- **64 of 140 tests are significant** after FDR correction.
- **51 of them** also have a confidence interval above 0 and a positive leave-one-mouse-out (LOMO) score. These are "real and transferable".
- Every one of those comes from Pvalb, Sst, Vip or Lamp5. Sncg had none.

### 3.1 The primary targets (familiar condition plus the change from the first to the second B session)

| Subclass | Response | Genes ΔR² (95% CI) | New-mouse ΔR² (LOMO) | % of explainable | Flexible depth control | Image-size control **[re-run]** | Verdict |
|---|---|---|---|---|---|---|---|
| **Sst** | omitted image | **24.5%** (14.7–33.5) | 17.0% | **30%** | 24.4% | 20.8% (+ repeat), 20.4% (+ repeat + change) | **Largest effect; survives image-size control.** See caveat below |
| **Vip** | omitted image | **18.1%** (12.7–23.4) | 15.8% | 21% | 13.5% | 12.7%, 12.5% | **Robust**; about a third is depth or image size |
| **Lamp5** | change − repeat | **16.3%** (9.9–22.2) | 13.2% | 19% | 14.0% | n/a | **Robust** |
| **Lamp5** | change | **15.1%** (8.8–20.6) | 11.6% | 17% | 13.0% | n/a | **Robust** |
| Pvalb | omitted image | 11.6% (4.3–18.2) | 9.7% | 12% | 5.4% | 12.3%, 11.3% | Real but half is depth |
| Lamp5 | omitted image | 7.9% (3.9–11.7) | 6.0% | 9% | 6.8% | 7.3%, **2.8%** | **Mostly shared with its change response.** Don't claim it separately |
| Vip | running | 7.6% (3.4–11.9) | 4.7% | 9% | 7.2% | n/a | Robust, modest |
| Pvalb | change − repeat | 7.6% (4.0–11.1) | 6.6% | 9% | 3.6% | n/a | Small; half is depth |
| Pvalb | running | 7.5% (3.8–10.6) | 5.9% | 8% | **1.4%** | n/a | **Mostly depth.** Don't claim it |
| Vip | omitted image, change from first to second B session | 7.0% (3.4–10.6) | 5.6% | 8% | 6.7% | 4.8%, 4.7% | Robust, small (the Vip–Chat target) |
| Vip | change | 6.3% (2.6–10.6) | 6.9% | 9% | 5.9% | n/a | Robust, modest |
| Pvalb | change | 5.0% (1.8–7.8) | 5.1% | 6% | 2.8% | n/a | Small |
| Vip | change − repeat | 4.4% (1.4–8.1) | 5.9% | 6% | n/a | n/a | Small |
| Lamp5 | running | 3.4% (0.1–6.5) | 2.5% | 4% | n/a | n/a | Borderline (CI touches 0) |
| Lamp5 | omitted image, change from first to second B session | 4.4% (0.5–7.7) | **0.9%** | 5% | n/a | 5.4%, 6.3% | **Doesn't transfer to new mice** → unconfirmed |
| Sst | omitted image, change from first to second B session | 5.2% (−0.4–11.1) | **0.5%** | 6% | n/a | 1.6%, 1.8% | **Doesn't transfer**, and vanishes with image-size control |
| all 4 | **hit − miss** | ≈ 0 | ≈ 0 | n/a | n/a | n/a | **Informative null** (see §4) |

How to read the columns:
- **"% of explainable"** = ΔR² ÷ ceiling. It answers: of the differences that are stable enough to be explained at all, what share do the genes explain?
- **"Flexible depth control"** replaces linear depth with a curved depth term plus depth bins within each mouse (`depth_check.csv`). See §5 for why this matters.
- **"Image-size control"** adds each cell's own repeated-image response ("+ repeat"), or its repeated-image and change responses ("+ repeat + change"), in the same condition, to the technical baseline. Each is compared with the official model on the same cells (`fix8_omission_vs_image_size.csv`).

**Caveat for every omitted-image row (audit fix 5).**
- The omitted-image measure is dF/F 0–0.75 s minus −0.25–0 s. On deconvolved events, **Sst has no response to an omitted image** (Tasks 3 and 4). So on dF/F, the Sst value mostly reflects the decay of the previous image response and the missing next one.
- Cells with bigger image responses score more negative: within subclass and mouse, Sst omitted-image vs repeated-image r = −0.58 (familiar).
- The genes could therefore be predicting image-response size rather than omission coding.

**What the image-size re-run shows [re-run]:**

| Omitted image | Official | + repeat | + repeat + change | LOMO (+ repeat) |
|---|---|---|---|---|
| Sst, familiar A | 24.5% | **20.8%** (12.6–29.4) | 20.4% | 17.4% |
| Sst, B day 1 (novel) | 18.1% | 23.6% | 20.2% | 27.6% |
| Sst, B day 2 (second exposure) | 35.1% | 34.8% | 34.1% | 34.3% |
| Vip, familiar A | 18.1% | **12.7%** (8.8–16.9) | 12.5% | 9.9% |
| Pvalb, familiar A | 11.6% | 12.3% | 11.3% | 10.0% |
| Lamp5, familiar A | 7.9% | 7.3% | **2.8%** (−0.1–5.1) | 5.6% (1.2% with + change) |

All "+ repeat" rows: permutation p ≤ 0.001, FDR q ≈ 0.001 (1000 permutations, BH over the 32 re-run tests).

- **Sst:** the effect mostly survives (24.5% → 20.8%), and it still transfers to new mice. By the audit's decision rule, the claim stands.
  - **What is not settled:** what the remaining effect *is*. The top Sst genes are Calb1 and Calb2, which code calcium-binding proteins. A gene that changes how calcium is buffered can change the dF/F decay time, and the dF/F decay is most of what this measure sees in Sst.
  - **Wording:** "Genes predict the shape of Sst cells' dF/F after an omitted image (20.8% after controlling image-response size). Since Sst shows no omission response on events, this may reflect calcium-signal kinetics rather than omission coding." The deciding test is the same analysis on events (Task 3's skip excess); see §11.
- **Vip:** a quarter to a third of the effect was image-response size (18.1% → 12.7%). The rest is robust. Vip does have a real omission response on events, so this is the cleanest omitted-image gene effect.
- **Lamp5:** the omitted-image effect is mostly the same gene signal as the change response (7.9% → 2.8%). Report Lamp5's gene effect as a change-response effect.

### 3.2 The pattern across conditions

Count of real-and-transferable hits per cell (out of 7 measures):

| | familiar A | B day 1 (novel) | B day 2 (second exposure) | change from first to second B session |
|---|---|---|---|---|
| Vip | 6 | 6 | 6 | **4** |
| Lamp5 | 6 | 6 | 6 | 2 (weak) |
| Pvalb | 5 | 4 | 6 | **0** |
| Sst | 1 | 1 | 2 | 1 (weak) |

- **Gene effects are consistent across conditions.** If an effect shows up for familiar images, it usually shows up in both B sessions too. This is good evidence they're real.
- **Only Vip has genes that predict how a cell *changes* from the first to the second B session** (omitted image, repeat, pre-image ramp). Pvalb has none. This fits the idea that Vip cells are the ones that adapt to novelty, and it's the context for Vip–Chat.
- **Sst is "one thing only":** genes predict its omitted-image dF/F strongly and essentially nothing else. That one measure carries the caveat in §3.1.
- **Oddity worth one sentence:** for Pvalb, genes predict the change response on familiar A and B day 2, but not on B day 1 (ΔR² ≈ 0). A possible reading: on the very first day with new images, every Pvalb cell responds to novelty in the same way, which hides the individual differences.

### 3.3 Is a finer label enough, or do continuous gene levels matter? (M2 vs M4)

| | Finer cluster label adds | Genes add *beyond* the cluster |
|---|---|---|
| Sst omitted image | 12.8% | 9.7% |
| Vip omitted image | 12.7% | 6.5% |
| Lamp5 change − repeat | 3.6% | **14.2%** |
| Lamp5 change | 3.0% | **12.6%** |
| Pvalb omitted image | −0.8% | **8.2%** |
| Vip running | **10.7%** | 3.0% |

- **Sst and Vip omitted image:** the cluster label captures a big part, and continuous genes add more on top.
- **Lamp5 change and Pvalb omitted image:** the clusters capture almost nothing. **Continuous gene levels carry the information.**
- **Vip running:** the cluster label does better than the genes model.

**What it means.** "Use finer subtypes" is not a complete fix. For some responses, what matters is *how much* of a gene a cell has, not which named group it falls into.

---

## 4. Finding 3: what genes do *not* predict (the informative nulls)

The power analysis (Step 3, `step3_power.csv`) tells us how big an effect we could have caught:

| Subclass | Smallest effect detected ≥ 80% of the time (MDE) |
|---|---|
| Pvalb, Vip, Lamp5 | **≈ 5%** (power 0.83–1.00 at 5%) |
| Sst | 10–20% (n ≈ 140) |
| Sncg | > 20% (untestable) |

- **Hit − miss is null in every subclass** (ΔR² between −0.1% and 0%). Hit − miss is the difference in post-change response between trials the mouse got right and trials it missed.
- With an MDE of about 5%, this is a solid null: **genes add < 5% for how Pvalb, Vip and Lamp5 neurons code the mouse's behavioural outcome.** For Sst, the bound is looser (< 10–20%).
- **This agrees with Task 1:** subclass barely separates hit − miss either (ε² 0.014, the smallest of all measures). **Neither the subclass label (Task 1) nor the gene panel predicts hit − miss coding.**
- The **repeat** response (to a familiar image shown again) is also near zero for Pvalb, Sst and Lamp5 in the familiar condition.
- Most **changes from the first to the second B session** are null outside Vip.

**Wording:** "Gene expression predicted how neurons respond to *the stimulus and its predictability*, but not how they respond to *the animal's choice*. Subclass doesn't predict the latter either (Task 1)."

---

## 5. Finding 4: the depth confound

The notebook controls for depth as a straight line. However, **the genes themselves predict a neuron's depth well**. A cross-validated model predicting depth from the genes gives (`depth_check.csv`):

| Pvalb | Sst | Vip | Lamp5 |
|---|---|---|---|
| R² = 0.37 | 0.15 | 0.36 | 0.47 |

Many of these genes vary by cortical layer, and responses also vary by layer. So genes could get credit for "this cell sits at a particular depth" whenever the depth effect isn't a straight line.

I re-ran the headline tests with a flexible depth control: a curved depth term plus depth-quintile bins within each mouse. In one version I also added total HCR counts. These come from `post_reconciliation/task2_depth_check.py`, also Section D of the re-run notebook. That uses its own simpler CV, so its linear-depth column approximates the official ΔR². Result:

- **Sst omitted image, Lamp5 change, Lamp5 omitted image, Vip change, Vip running, Vip omitted-image change (first to second B session): essentially unchanged.** These are not depth effects.
- **Vip omitted image: 18% → 13.5%.** Mostly survives.
- **Pvalb: about half of each effect disappears.** Running drops 5.8% → 1.4%, omitted image 10.7% → 5.4%, and change − repeat 6.2% → 3.6%.

**What to do:** report the Pvalb running effect as "explained by depth". Say the other Pvalb effects are small (3–5%) once depth is properly controlled.

---

## 6. Finding 5: which genes do the work

These come from elastic-net selection frequencies (`step5_gene_selection.csv`) plus the signs from a ridge refit. Genes that move together share credit, so treat this as a description of the pattern, not a claim about what causes what.

| Response | Higher in cells with more… | Lower in cells with more… |
|---|---|---|
| **Vip omitted image** | **Chat**, Reln, Gad2 | **Crh**, Npy, Calb2 |
| Vip change | **Chat** (the largest by far) | Calb2, Tac2, Penk |
| Vip omitted image, change from first to second B session | **Chat**, Cck | Penk, Tac1 |
| **Sst omitted image** (dF/F; see §3.1) | Hpse, Tac1, Pdyn | **Calb1, Calb2**, Npy |
| **Lamp5 change** | Cck, Lamp5, Tac1 | Pdyn, Pthlh, Tac2 |
| Pvalb omitted image | Pthlh, Mme | Pvalb (its own marker level) |

- **Chat is the top gene in every Vip response tied to expectation.** This is consistent with the Vip–Chat lead (§7). It is not independent evidence for it, because it comes from the same pooled cells.
- **Sst:** cells high in **Calb1/Calb2** have more negative omitted-image dF/F values. Calb1 and Calb2 are calcium buffers, so this may be a calcium-signal-kinetics effect rather than an omission-coding effect (§3.1).

---

## 7. Finding 6: Vip–Chat (Step 7, corrected held-out set) **[re-run]**

**Hypothesis (direction fixed in advance).** Within Vip, cells with more Chat transcript increase their omitted-image response more from the first to the second B session. That session is B day 2, the second exposure, not a novel session.

**Which mice can test it.**
- The original Step 7 held out only mouse 800995.
- Task 3's group check (`vip_sst/results/group_chat.csv`) shows the preliminary link came from a screen in **four** mice: 788406, 790322, 800995 and 804363 (pooled ρ = +0.22, 312 cells).
- **Only 782149 and 800792 are independent.** Five of the six mice also went into the original "five held-out mice" fit, so that fit is not a replication.

| Sample | n cells / mice | β (Chat), ΔF/F per SD | One-sided p | Mice positive |
|---|---|---|---|---|
| **Independent mice only (782149 + 800792)** | 131 / 2 | **0.0036** ± 0.0039 | **0.18** | **1/2** |
| … with flexible depth + background + total counts | 131 / 2 | 0.0046 ± 0.0042 | 0.14 | 1/2 |
| All mice except 800995 (the original Step 7 set; **not independent**) | 438 / 5 | 0.0097 ± 0.0018 | 4 × 10⁻⁸ † | 4/5 |
| All 6 mice (**not independent**) | 515 / 6 | 0.0090 ± 0.0015 | < 10⁻⁸ † | 5/6 |

† **These p-values are cell-level.** They treat the cells as independent, with mouse as a fixed effect. At the mouse level, the slope is positive in 4/5 (or 5/6) mice. With 5–6 mice, an exact sign test cannot go below p = 0.031–0.0625.

All models: `Δomission ~ Chat + depth + noise_sd + Vip + GFP + mouse`, HC3 standard errors (`fix9_vip_chat_independent.csv`).

Per-mouse Spearman ρ between Chat and the change in omitted-image response (`fix9_vip_chat_per_mouse.csv`):

| 782149 (independent) | 800792 (independent) | 788406 (discovery) | 790322 (discovery) | 800995 (discovery) | 804363 (discovery) |
|---|---|---|---|---|---|
| −0.04 (n = 55) | +0.12 (n = 76) | +0.15 | +0.37 | +0.29 | +0.37 |

**Reading.**
- The independent check is small: two mice, 131 cells.
- The pooled slope (0.009) sits inside its 95% CI (−0.004 to +0.011), so the data don't contradict the link. They also don't confirm it.
- 800792 is positive (β = 0.0074, one-sided p = 0.08 alone) and 782149 is flat.
- Note also that a quarter of the omitted-image change effect is image-response size (7.0% → 4.8%, §3.1).

**The ramp follow-up was also null:** p = 0.46, positive in 1/5 mice. Chat does *not* predict the slow rise in activity before an image appears.

**Wording:**
> "The Vip–Chat relationship seen in the discovery screen (four mice) is present in the pooled data (β = 0.0097 ΔF/F per SD Chat, 4/5 non-discovery-mouse fits positive; cell-level p). In the two mice not used for discovery it is +0.12 (800792) and −0.04 (782149), with a combined β = 0.0036 ± 0.0039 (one-sided p = 0.18). That is consistent with the link but not an independent replication. Chat did not predict pre-stimulus ramping (p = 0.46). We treat Vip–Chat as a lead for future work."

---

## 8. Finding 7: robustness (Steps 5–6)

- **Elastic net ≈ ridge** for every headline result (`step5_robustness.csv`). For example: Vip omitted image 0.179 vs 0.181, Lamp5 change 0.153 vs 0.151, Sst omitted image 0.217 vs 0.245.
- **Gradient boosting** (non-linear) agrees on Pvalb, Sst and Lamp5. It finds less for Vip omitted image (9.2%), so the Vip effect looks mostly linear.
  - Gradient boosting alone finds an Sst running effect (17%) that the linear models don't. Report it as exploratory only; it didn't pass the main test.
- **PLS** gives lower numbers for Vip (6%). Expected: PLS keeps only a few combined gene patterns, which underfits when one gene (Chat) does most of the work.
- **CCA and RSA (`step6_cca_rsa.csv`)** ask whether genes and responses are linked *overall*, across all 7 measures at once. They are significant for all four main subclasses:
  - CCA held-out r = 0.36–0.51 (p = 0.002, the floor for 500 shuffles);
  - RSA ρ = 0.04–0.21.
  - Neurons with similar gene profiles tend to have similar response profiles, though the effect is weak.
  - Sncg: no link (too few cells).
- **Quick test vs full run:** in the one-mouse quick test, Vip omitted image gave 47%; with 6 mice it's 18%. One mouse gives noisy, inflated estimates, and the full run is the number to trust. LOMO (15.8%) confirms it holds in new mice.

---

## 9. Statistical notes you must get right when writing it up

1. **Don't quote the tiny q-values** in `step8_conclusions.txt`, such as "q = 7.8e-164" or "q = 0".
   - With 1000 shuffles, the most you can honestly claim is **p < 0.001**. When no shuffle beat the real value, the notebook extrapolates from a normal curve, and that is where the absurd numbers come from.
   - Re-doing the FDR correction with those p-values set to 0.001, **all 64 results are still significant** (largest q = 0.003).
   - Write it as: "p < 0.001 (1000 within-mouse permutations), FDR q < 0.005."
2. **Two baselines.** ΔR² is measured against the label + technical-factor model (M1). For the omitted-image measure, M1 is slightly *below* zero, because the technical factors overfit a little. The stricter "genes vs label only" number is R²(M3):
   - Sst omitted image 20.3% (vs 24.5%);
   - Vip omitted image 21.5% (vs 18.1%; here M1 was positive);
   - Pvalb omitted image 10.1% (vs 11.6%).
   - Report ΔR² as the headline and give the M3 number in the table.
3. **The number of tests is 140** (5 subclasses × 28 targets). State that FDR was applied across all of them. The 32 image-size re-run tests were corrected as their own family.
4. **Units of analysis.**
   - The gene tests use **cells** as the unit within each mouse: permutations within mouse, plus a leave-one-mouse-out check.
   - **Across-mouse claims use the mouse as the unit**, as in Tasks 1, 3 and 4.
   - The Vip–Chat regression p-values are cell-level (§7). Always give the mouse count next to them.
5. **Use "these 14–16 genes"**, not "genes" in general and not "25 genes".
6. **Within-subclass and within-mouse only.** No comparison across subclasses here; that's Task 1.
7. **Name the measure.** "Omitted-image response (dF/F, 0–0.75 s minus −0.25–0 s)". Don't compare its size directly with Task 3 or 4's event-based numbers.

**Reproducing the checks:** run `post_reconciliation/task2_reconciliation_reruns.ipynb` from inside `task-2/post_reconciliation/` (about 1 minute). It reads only the v3 full-run tables in `task-2/outputs/` and writes to `task-2/post_reconciliation/outputs/`.
- Section A first asserts that it reproduces the official omitted-image ΔR² and LOMO exactly.
- Sections B, C and D are the image-size check, the Vip–Chat check and the depth check.

`post_reconciliation/task2_depth_check.py` is the depth check alone, and gives identical output.

---

## 10. Suggested story for the report

1. **Link 1 (there is something to explain):** reliable variation within each subclass (trait ceiling 0.71–0.95). Figure A = Step 1 heatmap.
2. **Link 2 (the test):** genes add 5–25% of the variation in responses to omitted images and image changes, in Vip, Sst and Lamp5. Pvalb effects are small and partly due to depth. Figure B = Step 4 heatmap.
3. **Link 3 (power):** MDE ≈ 5%, so the hit − miss null is real. Figure C = `step8_summary.png`.
4. **Link 4 (robustness):** elastic net, gradient boosting, LOMO, CCA/RSA, the flexible depth control and the image-size control all agree on the core effects. The exception is Lamp5's omitted-image effect, which merges into its change effect.
5. **Follow-up:** Vip–Chat is consistent in pooled data but not independently replicated: 1 of 2 independent mice positive, p = 0.18. Chat does not predict the ramp.
6. **Implication for models:**
   - A model with one population per subclass, such as Task 4's candidate inhibition rule, would miss the gene-graded differences between cells within Vip (and possibly Sst) in omitted-image responses. NEMO itself has no per-subclass rule; its local inhibition is the k-cap.
   - Neither the subclass label (Task 1) nor the gene panel predicts hit − miss coding.
7. **Abstract sentence:**
   > "Beyond the subclass label, a 14–16-gene panel explained 5–25% of reliable between-neuron variance in dF/F responses to image changes and omitted images. The largest effects were for Sst and Vip omitted-image responses (21% and 13% after controlling for image-response size). The panel explained < 5% of hit-versus-miss coding. A Vip–Chat link from a discovery screen was consistent in pooled data but not independently replicated."

---

## 11. Before you finalise

1. **Traceability (done).** Every number in this file comes from a table in `task-2/outputs/` or `task-2/post_reconciliation/outputs/`, or from the saved outputs of the two notebooks.
2. **Optional, decides the Sst caveat:** recompute the omitted-image measure on the NWB `event_timeseries` with Task 3's skip-excess window (omitted minus shown, 0.375–0.75 s, no baseline), then re-run the gene test.
   - If genes still predict Sst there, it's omission coding.
   - If not, it's dF/F kinetics.
   - Needs the 23 NWB files (about 10 GB), which are not in the repo.
3. **Optional: make depth control official** in a v4 notebook, so §5's numbers come straight from the main pipeline.
4. **Re-run once with a different `SEED`** and confirm the headline table doesn't move.
5. **Agree response windows with Task 1** so both sections use the same numbers.
6. **Already done:**
   - `DISCOVERY_MOUSE` confirmed via Task 3's group check (four discovery mice, §7).
   - The full run's plots are saved inside the v3 notebook; the summary figure is `outputs/step8_summary.png`.
   - The slides with the audit wording are `post_reconciliation/Task2_slides_7-9_v2.pptx`.
