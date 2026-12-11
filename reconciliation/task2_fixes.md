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
