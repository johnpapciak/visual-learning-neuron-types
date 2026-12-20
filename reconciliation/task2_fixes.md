# Task 2 fixes (for Thilina): `task-2/TASK2_FULL_RESULTS.md`, `task2_genes_beyond_label_v3.ipynb`

**Context.** A read-only consistency audit across all four tasks (`reconciliation/overview.md`), reading your branch
`origin/thilinabalasooriya-task-2` with `git show` (not checked out).

Your pipeline avoids the two known pitfalls:
* cells are keyed on (mouse, hcr_id), not hcr_id alone;
* clusters are defined within each mouse (`mouse|cluster`), and genes are restricted to the panel shared by all mice.

You also did the reliability check (split-half by 2-minute blocks, plus day-to-day agreement). The earlier ridge null
(R² ≈ 0) came from `visual_learning_eda_oe.ipynb` cell 59: one mouse (800995), one OPHYS_1 session, change response
only, Pvalb/Vip, events 0–0.75 s, no reliability check. It used a single-mouse join, so the cell-51 join bug does not
affect it. Your results supersede it and do not contradict it: your change effects are small too (Pvalb 5.0 %,
Vip 6.3 %). Line numbers below refer to `TASK2_FULL_RESULTS.md` on the branch.

Total: about 1 h of wording and caveats, plus two small re-runs (~1–2 h together, if `task2_outputs/` is cached).

---

## Wording

**1. Vip–Chat: "replicated in held-out mice" is not supported** (wording, 15 min)
* **Where:** l. 18 "**The pre-specified Vip–Chat hypothesis replicated in held-out mice:**". l. 184 "The test was
  done on the five mice that were *not* the discovery mouse (800995)." l. 208 "The preliminary Vip–Chat relationship
  replicated in five held-out mice …". l. 252, l. 255 (abstract).
* **What's inconsistent:** Task 3's group check (`vip_sst/results/group_chat.csv`, `combined_findings_draft.md`
  l. 60–66) says the preliminary link came from a screen in **four** mice: 788406, 790322, 800995, 804363 (pooled
  ρ = +0.22, 312 cells). Your own §11.2 asks to confirm `DISCOVERY_MOUSE`. Only 782149 and 800792 are independent.
  Your per-mouse values for them are −0.02 and +0.12 (l. 199).
* **Change (l. 208 and abstract):** "The Vip–Chat relationship seen in the discovery screen (four mice) is present in
  the pooled data (β = 0.0097 ΔF/F per SD Chat, 4/5 non-discovery mice positive). In the two mice not used for
  discovery it is +0.12 (800792) and −0.02 (782149): consistent with the link but not an independent replication."
  At l. 18, replace "replicated in held-out mice" with "present in pooled data; independent replication limited to
  two mice (1 of 2 positive)".
* **Why:** "replicated" is the one claim in Task 2 that another task's saved output contradicts.

**2. Hit − miss: "subclass is enough" conflicts with Task 1** (wording, 5 min)
* **Where:** l. 253 "For encoding behavioural outcome, subclass is enough."
* **What's inconsistent:** Task 1 finds subclass barely separates hit − miss (ε² 0.014, the smallest of all
  measures).
* **Change:** "Neither the subclass label (Task 1) nor the gene panel predicts hit − miss coding."

**3. NEMO sentence** (wording, 5 min)
* **Where:** l. 253 "one inhibition rule per subclass is **not enough for Vip and Sst responses to unexpected
  events.**"
* **What's inconsistent:** NEMO has no per-subclass rule; local inhibition is its k-cap (Task 3 §5). Task 4's
  candidate rule does use one population per subclass and does not model within-subclass differences.
* **Change:** "A model with one population per subclass, such as Task 4's candidate inhibition rule, would miss the
  gene-graded differences between cells within Vip (and possibly Sst) in omitted-image responses."

**4. "Novel day 2" is not novel** (wording, 10 min)
* **Where:** l. 33 "Cells (novel→novel change)". l. 77 "omission change, novel day 1→2". Table §3.2 headers "novel day
  1 / novel day 2". Notebook `novel_late`.
* **What's inconsistent:** project definition: first OPHYS_4 = novel B; second OPHYS_4 = "B, second exposure". Your
  notebook's own caveat says `delta_novel` measures early familiarization.
* **Change:** use "B day 1 (novel)" / "B day 2 (second exposure)" in the write-up, and call `delta_novel` "change from
  first to second B session". Code names can stay.

## Caveats

**5. Sst omission (24.5 %) is measured on dF/F where Sst has no omission response** (caveat, 10 min; settle with re-run 8)
* **Where:** l. 68 "**Sst** | omission (skipped image) | **24.5%** … **Strongest effect; robust**". l. 103 "Sst is
  'one thing only'". l. 178 and l. 253 ("Calb-low Sst subgroup").
* **What's inconsistent:** your omission measure is dF/F 0–0.75 s minus −0.25–0 s. On deconvolved events, Tasks 3 and 4
  find SST has no response at an omitted image (Task 3 skip excess ≈ 0, p ≥ 0.67). On dF/F, Sst's omission value is
  about −0.11 whatever baseline is subtracted. It mostly reflects the decay of the previous image response and the
  missing next response (Task 3 group check, `combined_findings_draft.md` l. 84–87). Cells with larger image responses
  would score more negative, so genes may be predicting image-response size, not omission coding.
* **Add after the table:** "For Sst, the omission measure on dF/F mostly reflects the missing image response (Sst has
  no omission response on events; Tasks 3 and 4), so this effect may track image-response size. Re-run pending."

**6. Saved outputs do not back the full-run numbers** (caveat + commit, 15 min)
* **Where:** l. 3 "All numbers come from `allen_visual_learning_data/task2_outputs/`". The notebook's saved outputs
  print `QUICK_TEST=True` and one mouse (323 cells, "Vip omission 46.6 %"). l. 242: the extra-check script is in a
  temporary folder.
* **Change:** commit `task2_outputs/*.csv` (step1–8 tables, ~small) and `depthcheck.py` to the branch, or re-execute
  the notebook with `QUICK_TEST=False` and save it under a new name. Add one line under l. 3: "The notebook's saved
  outputs are from the one-mouse quick test; full-run tables are in `task2_outputs/`."
* **Why:** right now no teammate can trace any Task 2 number, and the team rule is to quote only traceable numbers.

**7. Vip–Chat p-value is cell-level** (caveat, 5 min)
* **Where:** l. 190 "One-sided p | **4.0 × 10⁻⁸**".
* **Add:** "p treats the 438 cells as independent (mouse fixed effects). At the mouse level the slope is positive in
  4/5 mice." Tasks 1, 3 and 4 use the mouse as the unit for across-mouse claims.

## Small re-runs

**8. Control Sst/Vip omission targets for image-response size** (small re-run, ~1 h)
* Add `repeat@<condition>` as a nuisance covariate for `omission@*` targets, as Step 7 already does for the ramp. Or
  recompute omission on the NWB `event_timeseries` with Task 3's skip-excess window (skipped minus shown,
  0.375–0.75 s). If Sst omission ΔR² stays near 24 %, the claim stands; if it collapses, report it as an image-response
  effect.
* **Why:** this is the one Task 2 headline that wording alone cannot settle.

**9. Vip–Chat with the correct held-out set** (small re-run, ~15 min from `per_cell_model_table.csv`)
* Set `DISCOVERY_MOUSE` to the four discovery mice and rerun Step 7 on 782149 + 800792. Report it as a two-mouse
  check whatever it gives.

---

## Task 2 update (2026-12-19)

Checked commit `0cfdeec` on `origin/thilinabalasooriya-task-2` (read-only, via `git show`). I verified every number
below against the committed tables. I did not re-execute the notebooks: the re-run notebook's saved output includes
its own passing check that it reproduces the official Step 4 omission results exactly.

| Fix | Status | Evidence |
|---|---|---|
| 1. Vip–Chat not "replicated" | **Applied** | §0, §7, §10, abstract; slide 2 title "not yet replicated" |
| 2. Hit − miss vs Task 1 | **Applied** | §0, §4, §10.6 |
| 3. NEMO sentence | **Applied** | §10.6 ("one population per subclass … NEMO has no per-subclass rule") |
| 4. "Novel day 2" | **Applied** | "B day 2 (second exposure)" throughout; code names kept |
| 5. Sst omission caveat | **Applied** | §0, §3.1, §3.2, §6 |
| 6. Traceability | **Applied** | `task-2/outputs/` (step 1–8 plus per-cell and per-ROI tables); v3 notebook re-saved with full-run outputs (`QUICK_TEST=False`, 64/140 significant, 2,002 cells, 20 shared genes); `post_reconciliation/task2_depth_check.py` and `depth_check.csv` |
| 7. Cell-level p | **Applied** | §7 footnote, §9.4 |
| 8. Image-size re-run | **Applied** | `fix8_omission_vs_image_size.csv` |
| 9. Vip–Chat, correct held-out set | **Applied** | `fix9_vip_chat_independent.csv`, `fix9_vip_chat_per_mouse.csv` |

**Re-run results**
* **Sst, omitted image (familiar):** 24.5 % → **20.8 %** with each cell's repeat response controlled (CI 12.6–29.4 %,
  held-out mouse 17.4 %), and 20.4 % with repeat and change controlled. By the decision rule in fix 8, the effect stands.
  * It no longer conflicts with Tasks 3 and 4, because it is now described as the shape of Sst's dF/F after an omitted
    image, possibly calcium kinetics (top genes Calb1/Calb2), not an Sst omission response.
  * Whether it is omission coding is still open. Only an events-based re-run decides that, and it needs the 23 NWB
    files (§11.2, optional).
* **Vip, omitted image:** 18.1 % → 12.7 %. **Lamp5, omitted image:** 7.9 % → 2.8 % with the change response
  controlled, so it is now reported as part of Lamp5's change effect.
* **Vip–Chat, independent mice (782149 + 800792, 131 cells):** β = 0.0036 ± 0.0039, one-sided p = 0.18, positive in 1/2
  (ρ −0.04 and +0.12). It is now described as a lead, "consistent with the link but not an independent replication".
  Note: 782149's ρ is −0.04 in the committed table (−0.02 in the earlier write-up).

**Still open (wording, ~10 min)**
1. **Abstract, `TASK2_FULL_RESULTS.md` l. 333:** "The largest effects were for Sst and Vip omitted-image responses (21%
   and 13% after controlling for image-response size)." Calling it an Sst "omitted-image response" contradicts
   Tasks 3/4 and your own §3.1. Suggested: "… for Vip omitted-image responses (13 %) and for Sst cells' dF/F after an
   omitted image (21 %; possibly calcium kinetics, since Sst shows no omission response on events), after controlling
   for image-response size."
2. **Slide 2 (`Task2_slides_7-9_v2.pptx`):** "Task 1. Omitted images separated subclasses best, and they are also where
   genes explain most within a subclass." In Task 1, *repeated* images separate subclasses best (median ε² 0.454),
   then omitted images (0.311). Suggested: "Task 1. Omitted images are among the responses that separate subclasses
   most (second to repeated images), and they are also where genes explain most within a subclass."

**Optional, not required for consistency:** the events-based Sst re-run (§11.2); a run with a different `SEED` (§11.4).

**Effect on the audit:** `overview.md` claim rows 7, 8, 9, 11 and 12 and `narrative.md` point 2 were updated. Row 9
is now "moderate" for the dF/F statement and "not supported" as omission coding. Row 12 stays "weak" and is no longer
contradicted.

---

## Note for Thilina: two wording fixes left (2026-12-19)

Everything else in this file is resolved (see the update above). These two sentences still contradict Tasks 1, 3 and
4. Please change them on your branch; nothing else needs to change.

**1. Abstract, `task-2/TASK2_FULL_RESULTS.md` l. 333 (§10.7).**
* **Current:** "The largest effects were for Sst and Vip omitted-image responses (21% and 13% after controlling for
  image-response size)."
* **Replace with:** "The largest effects were for Vip omitted-image responses (13%) and for Sst cells' dF/F after an
  omitted image (21%; possibly calcium kinetics, since Sst shows no omission response on events), after controlling for
  image-response size."
* **Why:** Tasks 3 and 4, and your own §3.1, say Sst has no omission response; the abstract should not call it one.

**2. Slide 2, `task-2/post_reconciliation/Task2_slides_7-9_v2.pptx`, panel "What this means for Tasks 1, 3 and models".**
* **Current:** "Task 1. Omitted images separated subclasses best, and they are also where genes explain most within a
  subclass."
* **Replace with:** "Task 1. Omitted images are among the responses that separate subclasses most (second to repeated
  images), and they are also where genes explain most within a subclass."
* **Why:** in Task 1, repeated images separate subclasses best (median ε² 0.454), then omitted images (0.311).

**Added after an independent re-audit (2026-12-19).** Two more definitional points, checked against your committed
`task-2/outputs/step4_main_results.csv`:

**3. "Real and transferable" uses two definitions.**
* **The mismatch:** §3 says "51 of them also have a confidence interval above 0 and a positive leave-one-mouse-out
  (LOMO) score". The counts table in §3.2 (Vip 6/6/6/4, Lamp5 6/6/6/2, Pvalb 5/4/6/0, Sst 1/1/2/1 = 62) counts
  q < 0.05 and LOMO > 0 *without* the CI criterion. With the CI criterion the same table is Vip 6/5/5/4, Lamp5 5/4/5/1,
  Pvalb 4/3/5/0, Sst 1/1/2/0 (= 51).
* **Example:** Lamp5's "6 of 7" familiar measures include the repeat response (ΔR² 1.4 %, q = 0.015, LOMO 0.3 %, CI
  −0.6 % to …). That contradicts §4's "repeat … near zero for Pvalb, Sst and Lamp5".
* **Fix (either):** change the §3.2 caption to "q < 0.05 and positive LOMO (CI not required)", or replace the table with
  the CI-filtered counts above.

**4. "Hit − miss is null in every subclass" holds for familiar images only.**
* **Where:** §4.
* **The exception:** Lamp5 hit − miss is significant on B day 1 (ΔR² 2.7 %, q = 0.005, LOMO 1.8 %; CI touches 0) and for
  the B day 1→2 change (1.3 %, q = 0.038). Both are still under the 5 % bound.
* **Suggested:** "Hit − miss is null in every subclass for familiar images (ΔR² between −0.1 % and 0 %). In novel
  sessions Lamp5 shows a small effect (2.7 % on B day 1, q = 0.005), still under the 5 % bound."

**Final cleanup (2026-12-20).** Four more items, checked against your committed tables. Item 5 corrects an error the
audit made.

**5. Correction: the audit's suggested Vip–Chat wording was wrong.**
* **The error:** `TASK2_FULL_RESULTS.md` l. 275 (§7 "Wording") says "4/5 non-discovery-mouse fits positive". That
  phrase came from this audit's fix 1. It is wrong: the five mice are all mice except 800995, and three of them
  (788406, 790322, 804363) were in the discovery screen. Your own table (l. 253) correctly calls that fit "not
  independent".
* **Replace** "(β = 0.0097 ΔF/F per SD Chat, 4/5 non-discovery-mouse fits positive; cell-level p)" **with:**
  "(β = 0.0097 ΔF/F per SD Chat over the five mice other than 800995, three of which were in the discovery screen, so
  this fit is not independent; positive in 4/5; cell-level p)".
* Apologies for the confusion.

**6. Power bounds (§4 table, l. 188–189; `step3_power.csv`).**
* **Sst:** the minimum detectable effect is ≈ 20 %, not 10–20 %. At 10 % no Sst target reaches 80 % power (0.43–0.73);
  at 20 % all do (0.83–1.00). Replace "10–20% (n ≈ 140)" with "≈ 20% (n ≈ 140)", and "< 10–20%" in the text with
  "< 20%".
* **Lamp5:** the omitted-image change from B day 1 to B day 2 has power 0.70 at 5 %, below the 0.83–1.00 quoted for
  Pvalb, Vip and Lamp5. Add: "(except Lamp5's omitted-image change, B day 1 → 2: 0.70 at 5%)".

**7. "Null in every subclass" (l. 48 and l. 192).**
* **The range is wrong:** familiar Sst hit − miss is −1.6 %, outside "between −0.1% and 0%".
* **The novel-session exception:** Lamp5 shows 2.7 % on B day 1 (q = 0.005); see item 4 above.
* **Suggested l. 192:** "Hit − miss is null in every subclass for familiar images (ΔR² between −1.6% and 0%); in novel
  sessions Lamp5 shows a small effect (2.7% on B day 1, q = 0.005), still under the 5% bound."
* **l. 48:** add "on familiar images" after "predicts it".

**8. "Only Vip has genes that predict how a cell changes" (l. 159).**
* **The issue:** this holds only if "predict" means effects that transfer to held-out mice. Under the q < 0.05 plus
  positive-LOMO rule, Lamp5 (omitted image 4.4 %, LOMO 0.9 %; hit − miss 1.3 %, LOMO 0.4 %) and Sst (omitted image 5.2 %,
  LOMO 0.5 %) also pass for the B day 1 → 2 change, though their held-out values are near zero.
* **Suggested:** "Only Vip has gene effects on how a cell changes from the first to the second B session that clearly
  transfer to held-out mice (omitted image, repeat, change, pre-image ramp; held-out 2.5–9.4 %). Lamp5 and Sst pass the
  significance test for one or two such measures, but their held-out values are below 1 %."
