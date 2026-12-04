# Task 2: Full-Run Results (6 mice, v3 notebook)

This file covers the full run of `task2_genes_beyond_label_v3.ipynb`. It used all 6 mice and 23 sessions, with 1000 permutations per test. All numbers come from `allen_visual_learning_data/task2_outputs/`, which was written on Dec 4 between 04:02 and 04:05. I also ran some extra checks of my own, separate from the notebook. They are marked **[extra check]**, and section 9 explains how to reproduce them.

> **Units.** "ΔR² = 10%" means: among neurons of the *same subclass in the same mouse*, the genes predict 10% of the differences in that response. The prediction is always tested on cells the model never saw.

---

## 0. The answer in one paragraph

**Yes, genes add something beyond the subclass label, but only a modest amount, and only for some kinds of responses.**

- Within Vip, Sst and Lamp5 cells, gene expression predicts **5–25%** of the cell-to-cell differences in how neurons respond to **expected or unexpected images** (skipped images, image changes).
- These effects transfer to mice the model never saw.
- They survive every robustness check, including stricter controls for cortical depth.
- Genes predict **nothing** about whether the mouse got the trial right or wrong (hit vs miss). This null is solid, because we had the power to detect a 5% effect.
- Pvalb effects are small, and about half of each one turns out to be explained by cortical depth.
- **The pre-specified Vip–Chat hypothesis replicated in held-out mice:**
  - one-sided p = 4×10⁻⁸;
  - same direction in 4 of 5 mice;
  - robust to depth and total-count controls.
- Even the best case explains only about 30% of the reliable variation. **Most of what makes neurons within a subclass differ is not captured by these ~15 genes.**

This is **verdict 2** from the reporting guide: *"Sub-type matters for specific functions."*

---

## 1. Data that went in

| | Pvalb | Sst | Vip | Lamp5 | Sncg |
|---|---|---|---|---|---|
| Cells (familiar) | 601 | 142 | 601 | 441 | 31 |
| Cells (novel→novel change) | 486 | 95 | 515 | 361 | 27 |
| Mice | 6 | 6 | 6 | 6 | 5–6 |
| Genes used as predictors | 15 | 16 | 14 | 15 | 14 |

- **23 sessions** were used: 6 mice × (2 familiar + 2 novel). Mouse 790322 has only 1 familiar session.
- **OPHYS_6 (extinction) was excluded.**
- Each subclass uses **14–16 genes**, not 25. The rest were dropped by the "≥ 10 dots in ≥ 20% of cells" rule and by removing other subclasses' marker genes. Use these numbers when you report, not "25".
- **Sncg (~30 cells) is too small to test anything** (power ≤ 20% even for a 20% effect). Report it as "inconclusive, too few cells" and leave it out of the conclusions.

---

## 2. Finding 1: there is plenty of reliable variation to explain (Steps 1–2)

- **Within-session reliability** is 0.85–0.99 for most measures (`step1_reliability.csv`).
- The stricter **day-1-vs-day-2 agreement** (`step2_pooling.csv`, `cross_session_r`) is 0.55–0.90. Converted to the trait ceiling used for familiar targets, that gives 0.71–0.95.
- **The weakest measure is hit_minus_miss:** day-to-day r is 0.46–0.62, and the trait ceiling is 0.63–0.77.

**What it means.** Neurons within a subclass really do differ, consistently from one day to the next. A null result for genes therefore can't be blamed on noisy data.

**Caveat to state.** The within-session ceilings (~0.95) are inflated by slow changes within a session; we found this earlier with the first-half/second-half test. That's why the "% of explainable variance" numbers use the trait ceiling wherever it exists.

---

## 3. Finding 2: the main test (Step 4)

The test asks how much the genes improve prediction **beyond the subclass label, mouse, depth, noise, GFP and background staining**.

- **64 of 140 tests are significant** after FDR correction.
- **51 of them** also have a confidence interval above 0 and a positive leave-one-mouse-out (LOMO) score. These are "real and transferable".
- Every one of those comes from Pvalb, Sst, Vip or Lamp5. Sncg had none.

### 3.1 The primary targets (familiar condition plus the novelty change)

| Subclass | Response | Genes ΔR² (95% CI) | New-mouse ΔR² (LOMO) | % of explainable | With flexible depth control **[extra check]** | Verdict |
|---|---|---|---|---|---|---|
| **Sst** | omission (skipped image) | **24.5%** (14.7–33.5) | 17.0% | **30%** | 24.4% | **Strongest effect; robust** |
| **Vip** | omission | **18.1%** (12.7–23.4) | 15.8% | 21% | 13.5% | **Robust** (a quarter is depth) |
| **Lamp5** | change − repeat | **16.3%** (9.9–22.2) | 13.2% | 19% | 14.0% | **Robust** |
| **Lamp5** | change | **15.1%** (8.8–20.6) | 11.6% | 17% | 13.0% | **Robust** |
| Pvalb | omission | 11.6% (4.3–18.2) | 9.7% | 12% | 5.4% | Real but half is depth |
| Lamp5 | omission | 7.9% (3.9–11.7) | 6.0% | 9% | 6.8% | Robust, modest |
| Vip | running | 7.6% (3.4–11.9) | 4.7% | 9% | 7.2% | Robust, modest |
| Pvalb | change − repeat | 7.6% (4.0–11.1) | 6.6% | 9% | 3.6% | Small; half is depth |
| Pvalb | running | 7.5% (3.8–10.6) | 5.9% | 8% | **1.4%** | **Mostly depth.** Don't claim it |
| Vip | omission change, novel day 1→2 | 7.0% (3.4–10.6) | 5.6% | 8% | 6.7% | Robust (the Vip–Chat target) |
| Vip | change | 6.3% (2.6–10.6) | 6.9% | 9% | 5.9% | Robust, modest |
| Pvalb | change | 5.0% (1.8–7.8) | 5.1% | 6% | 2.8% | Small |
| Vip | change − repeat | 4.4% (1.4–8.1) | 5.9% | 6% | n/a | Small |
| Lamp5 | running | 3.4% (0.1–6.5) | 2.5% | 4% | n/a | Borderline (CI touches 0) |
| Lamp5 | omission change, novel | 4.4% (0.5–7.7) | **0.9%** | 5% | n/a | **Doesn't transfer to new mice** → unconfirmed |
| Sst | omission change, novel | 5.2% (−0.4–11.1) | **0.5%** | 6% | n/a | **Doesn't transfer** → unconfirmed |
| all 4 | **hit − miss** | ≈ 0 | ≈ 0 | n/a | n/a | **Informative null** (see §4) |

How to read the columns:
- **"% of explainable"** = ΔR² ÷ ceiling. It answers: of the differences that are stable enough to be explained at all, what share do the genes explain?
- **"Flexible depth control"** comes from my extra check. My simpler re-implementation reproduces the notebook's numbers under its own linear depth control. Then I replaced linear depth with a curved depth term plus depth bins within each mouse. See §5 for why this matters.

### 3.2 The pattern across conditions

Count of real-and-transferable hits per cell (out of 7 measures):

| | familiar | novel day 1 | novel day 2 | novel day 1→2 change |
|---|---|---|---|---|
| Vip | 6 | 6 | 6 | **4** |
| Lamp5 | 6 | 6 | 6 | 2 (weak) |
| Pvalb | 5 | 4 | 6 | **0** |
| Sst | 1 | 1 | 2 | 1 (weak) |

- **Gene effects are consistent across conditions.** If an effect shows up for familiar images, it usually shows up for novel images too. This is good evidence they're real.
- **Only Vip has genes that predict how a cell *changes* as images become familiar** (omission, repeat, pre-image ramp). Pvalb has none. This fits the idea that Vip cells are the ones that adapt to novelty, and it's the context for Vip–Chat.
- **Sst is "one thing only":** genes predict its omission response strongly, and essentially nothing else.
- **Oddity worth one sentence:** for Pvalb, genes predict the change response on familiar images and novel day 2, but not on novel day 1 (ΔR² ≈ 0). A possible reading: on the very first day with new images, every Pvalb cell responds to novelty in the same way, which hides the individual differences.

### 3.3 Is a finer label enough, or do continuous gene levels matter? (M2 vs M4)

| | Finer cluster label adds | Genes add *beyond* the cluster |
|---|---|---|
| Sst omission | 12.8% | 9.7% |
| Vip omission | 12.7% | 6.5% |
| Lamp5 change − repeat | 3.6% | **14.2%** |
| Lamp5 change | 3.0% | **12.6%** |
| Pvalb omission | −0.8% | **8.2%** |
| Vip running | **10.7%** | 3.0% |

- **Sst and Vip omission:** the cluster label captures a big part, and continuous genes add more on top.
- **Lamp5 change and Pvalb omission:** the clusters capture almost nothing. **Continuous gene levels carry the information.**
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

- **Hit − miss is null in every subclass** (ΔR² between −0.1% and 0%). Hit − miss is the difference in response between trials the mouse got right and trials it missed.
- With an MDE of about 5%, this is a solid null: **genes add < 5% for how Pvalb, Vip and Lamp5 neurons code the mouse's behavioural outcome.** For Sst, the bound is looser (< 10–20%).
- The **repeat** response (to a familiar image shown again) is also near zero for Pvalb, Sst and Lamp5 in the familiar condition.
- Most **novelty-change** measures are null outside Vip.

**Wording:** "Gene expression predicted how neurons respond to *the stimulus and its predictability*, but not how they respond to *the animal's choice*."

---

## 5. Finding 4: the depth confound **[extra check]**

The notebook controls for depth as a straight line. However, **the genes themselves predict a neuron's depth well** [extra check]. A cross-validated model predicting depth from the genes gives:

| Pvalb | Sst | Vip | Lamp5 |
|---|---|---|---|
| R² = 0.37 | 0.15 | 0.36 | 0.47 |

Many of these genes vary by cortical layer, and responses also vary by layer. So genes could get credit for "this cell sits at a particular depth" whenever the depth effect isn't a straight line.

I re-ran the headline tests with a flexible depth control: a curved depth term plus depth-quintile bins within each mouse. In one version I also added total HCR counts. Result:

- **Sst omission, Lamp5 change, Lamp5 omission, Vip change, Vip running, Vip novelty-omission: essentially unchanged.** These are not depth effects.
- **Vip omission: 18% → 13.5%.** Mostly survives.
- **Pvalb: about half of each effect disappears.** Running drops 5.8% → 1.4%, omission 10.7% → 5.4%, and change − repeat 6.2% → 3.6%.

**What to do:** report the Pvalb running effect as "explained by depth". Say the other Pvalb effects are small (3–5%) once depth is properly controlled. For the final report, consider adding flexible depth to the notebook's `NUISANCE` list so the official numbers include it (see §10).

---

## 6. Finding 5: which genes do the work

These come from elastic-net selection frequencies (`step5_gene_selection.csv`) plus the signs from a ridge refit **[extra check]**. Genes that move together share credit, so treat this as a description of the pattern, not a claim about what causes what.

| Response | Higher in cells with more… | Lower in cells with more… |
|---|---|---|
| **Vip omission** | **Chat**, Reln, Gad2 | **Crh**, Npy, Calb2 |
| Vip change | **Chat** (the largest by far) | Calb2, Tac2, Penk |
| Vip novelty-omission (day 1→2) | **Chat**, Cck | Penk, Tac1 |
| **Sst omission** | Hpse, Tac1, Pdyn | **Calb1, Calb2**, Npy |
| **Lamp5 change** | Cck, Lamp5, Tac1 | Pdyn, Pthlh, Tac2 |
| Pvalb omission | Pthlh, Mme | Pvalb (its own marker level) |

- **Chat shows up in every Vip response tied to expectation.** That makes the Vip–Chat result (§7) part of a consistent picture rather than a lone finding.
- **Sst:** cells high in **Calb1/Calb2** respond less when an image is skipped.

---

## 7. Finding 6: the Vip–Chat confirmatory test (Step 7)

**Pre-specified hypothesis (one direction):** within Vip, cells with more Chat transcript increase their omission response more from novel day 1 to novel day 2. The test was done on the five mice that were *not* the discovery mouse (800995).

| | Result |
|---|---|
| β (Chat) | **0.0097 ΔF/F per 1 SD of Chat**, SE 0.0018 |
| One-sided p | **4.0 × 10⁻⁸** |
| Mixed-model β | 0.0097 (same) |
| n | 438 cells, 5 held-out mice |
| Mice with positive slope | **4/5** |
| With flexible depth + GFP + background + total counts **[extra check]** | β = 0.0098, p = 1.5 × 10⁻⁷ |

Per-mouse correlation between Chat and the change in omission response **[extra check]**:

| 782149 | 788406 | 790322 | 800792 | 804363 | 800995 (discovery) |
|---|---|---|---|---|---|
| −0.02 | +0.12 | +0.29 | +0.12 | +0.39 | +0.23 |

**Size in plain terms:**
- The change in omission response varies by about 0.04 ΔF/F across cells, so β is roughly **0.2–0.25 SD per SD of Chat**, a correlation of about 0.2.
- That's a real but moderate effect: Chat is one factor among several, not a switch.

**The ramp follow-up did not replicate:** p = 0.46, positive in 1/5 mice. Chat does *not* predict the slow rise in activity before an image appears. So there's no support for that mechanism, and the bridge to Task 3 has to be left open.

**Wording:**
> "The preliminary Vip–Chat relationship replicated in five held-out mice (β = 0.0097 ΔF/F per SD Chat, one-sided p = 4×10⁻⁸, positive in 4/5 mice). It was robust to controls for depth, indicator expression and total transcript counts. Chat-high Vip cells increased their omission response more as novel images became familiar. Chat did not predict pre-stimulus ramping (p = 0.46)."

---

## 8. Finding 7: robustness (Steps 5–6)

- **Elastic net ≈ ridge** for every headline result (`step5_robustness.csv`). For example: Vip omission 0.179 vs 0.181, Lamp5 change 0.153 vs 0.151, Sst omission 0.217 vs 0.245.
- **Gradient boosting** (non-linear) agrees on Pvalb, Sst and Lamp5. It finds less for Vip omission (9.2%), so the Vip effect looks mostly linear.
  - Gradient boosting alone finds an Sst running effect (17%) that the linear models don't. Report it as exploratory only; it didn't pass the main test.
- **PLS** gives lower numbers for Vip (6%). Expected: PLS keeps only a few combined gene patterns, which underfits when one gene (Chat) does most of the work.
- **CCA and RSA (`step6_cca_rsa.csv`)** ask whether genes and responses are linked *overall*, across all 7 measures at once. They are significant for all four main subclasses:
  - CCA held-out r = 0.36–0.51 (p = 0.002, the floor for 500 shuffles);
  - RSA ρ = 0.04–0.21.
  - Neurons with similar gene profiles tend to have similar response profiles, though the effect is weak.
  - Sncg: no link (too few cells).
- **Quick test vs full run:** in the one-mouse quick test, Vip omission gave 47%; with 6 mice it's 18%. One mouse gives noisy, inflated estimates, and the full run is the number to trust. LOMO (15.8%) confirms it holds in new mice.

---

## 9. Statistical notes you must get right when writing it up

1. **Don't quote the tiny q-values** in `step8_conclusions.txt`, such as "q = 7.8e-164" or "q = 0".
   - With 1000 shuffles, the most you can honestly claim is **p < 0.001**. When no shuffle beat the real value, the notebook extrapolates from a normal curve, and that is where the absurd numbers come from.
   - I re-did the FDR correction treating those p-values as 0.001 **[extra check]**. **All 64 results are still significant** (largest q = 0.003).
   - Write it as: "p < 0.001 (1000 within-mouse permutations), FDR q < 0.005."
2. **Two baselines.** ΔR² is measured against the label + technical-factor model (M1). For omission, M1 is slightly *below* zero, because the technical factors overfit a little. The stricter "genes vs label only" number is R²(M3):
   - Sst omission 20.3% (vs 24.5%);
   - Vip omission 21.5% (vs 18.1%; here M1 was positive);
   - Pvalb omission 10.1% (vs 11.6%).
   - Report ΔR² as the headline and give the M3 number in the table.
3. **The number of tests is 140** (5 subclasses × 28 targets). State that FDR was applied across all of them.
4. **Use "these 14–16 genes"**, not "genes" in general and not "25 genes".
5. **Within-subclass and within-mouse only.** No comparison across subclasses here; that's Task 1.

**Reproducing the extra checks:** the scratch script is `/private/tmp/claude-501/-Users-thilinabalasooriya-Documents-CB-project/1d5676a6-dc8b-40a6-b034-725f4b948638/scratchpad/depthcheck.py`. It's in a temporary folder, so ask me to move it into the project if you want to keep it. It reads only `per_cell_model_table.csv` and `step5_gene_selection.csv`, uses 5-fold CV and ridge, and repeats the CV 5 times.

---

## 10. Suggested story for the report (maps onto `TASK2_REPORTING_GUIDE.md`)

1. **Link 1 (there is something to explain):** reliable variation within each subclass (trait ceiling 0.71–0.95). Figure A = Step 1 heatmap.
2. **Link 2 (the test):** genes add 5–25% of the variation in responses to predictable and unpredictable images, in Vip, Sst and Lamp5. Pvalb effects are small and partly due to depth. Figure B = Step 4 heatmap.
3. **Link 3 (power):** MDE ≈ 5%, so the hit − miss null is real. Figure C = `step8_summary.png`.
4. **Link 4 (robustness):** elastic net, gradient boosting, LOMO, CCA/RSA and the flexible depth control all agree on the core effects.
5. **Follow-up:** Vip–Chat replicates in held-out mice. Ramp does not.
6. **NEMO implication:** one inhibition rule per subclass is **not enough for Vip and Sst responses to unexpected events.** A Chat-high Vip subgroup and a Calb-low Sst subgroup respond differently to skipped images. For encoding behavioural outcome, subclass is enough.
7. **Abstract sentence:**
   > "Beyond the subclass label, a 14–16-gene panel explained 5–25% of reliable between-neuron variance in responses to stimulus changes and omissions (strongest for Sst and Vip omission responses, ~20–30% of explainable variance), but < 5% for behavioural-outcome coding. A pre-specified Vip–Chat relationship replicated in held-out mice."

---

## 11. Before you finalise

1. **Make depth control official.** Add the flexible depth term to the notebook's nuisance set. I can make a v4 that does this, without touching v3. The official numbers would then match §5, and the Pvalb claims would come straight from the notebook.
2. **Confirm `DISCOVERY_MOUSE = 800995`** with the teammate who found Vip–Chat. If they used more mice, the replication set shrinks.
3. **Re-run once with a different `SEED`** and confirm the headline table doesn't move.
4. **Agree response windows with Task 1** so both sections use the same numbers.
5. **Save the run:**
   - The CSVs and PNG are already saved in `task2_outputs/`.
   - If you want the plots kept *inside* a notebook, use *File → Save As* (e.g. `task2_genes_beyond_label_v3_fullrun.ipynb`) so nothing gets overwritten.
   - The full run wrote into the same `task2_outputs/` folder as the v2 quick test, so those quick-test CSVs were replaced. The quick-test numbers are still visible inside `task2_genes_beyond_label_v2.ipynb` and in `TASK2_QUICKTEST_RESULTS.md`.
