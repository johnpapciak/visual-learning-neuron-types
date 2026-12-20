# Task 3 fixes (for Charan): `vip_sst/README.md` and `combined_findings_draft.md`

**Context.** A read-only consistency audit across all four tasks (`reconciliation/overview.md`). It builds on the
Task 3 ↔ Task 4 cross-check (`crosscheck_vip_sst/comparison.md`). The numbers in your report hold up. Most of your
response results are independently confirmed by Task 4, and your skip-excess window turned out to be the right way to
avoid the deconvolution leak. The fixes bring the headline sentences in line with the agreed wording:
* raw VIP–SST ≈ 0, partial negative in 6/6 mice, not VIP-specific;
* three claims do not survive BH;
* "novel" means the first B session only.

No analysis needs re-running. The BH values below come from `crosscheck_vip_sst/out/step2_theirs_*_bh.csv` (BH within
each of your result files, per signal).

Total: about 1–1.5 h of wording and caveats.

---

## `vip_sst/README.md`: wording

**1. Brief, anticorrelation: add the partial result** (wording, 5 min)
* **Where:** l. 26–27: "**They are not anticorrelated as populations.** Once task events and running are removed, the
  Vip–Sst correlation is about zero. That is Sst's weakest pairing, but it is not negative."
* **What's inconsistent:** Task 4 headlines the partial correlation; you headline the residual. Both analyses agree on
  both numbers (CC §3.1). The agreed sentence covers both.
* **Replace with:** "**They are not anticorrelated as populations.** Once task events and running are removed, the
  Vip–Sst correlation is about zero, Sst's weakest pairing. It becomes negative in all six mice only after also
  removing activity shared with Pvalb and Lamp5 (partial r −0.18 on events, −0.25 on dF/F). That step also pushes
  Lamp5–Sst negative, so the effect is not shown to be specific to Vip."

**2. Brief, single cells: name the quantity** (wording, 5 min)
* **Where:** l. 27–28: "About a third of individual Sst cells are much less coupled to Vip than the rest." And
  l. 173: "**A third of single Sst cells are anticorrelated with Vip:** 60 of 163".
* **What's inconsistent:** Task 4 reports "most SST cells anti-coupled" (149/199) on the partial quantity. On the
  residual quantity Task 4 finds 49/199, close to your 60/163. Only the quantity differs.
* **Change:** l. 28: "About a third of individual Sst cells are anticorrelated with Vip in their residual activity
  (dF/F); after also removing Pvalb/Lamp5 activity, most are (Task 4: 149/199), but as many are also anti-coupled to
  Lamp5." At l. 173 add "(residual dF/F)" after "anticorrelated with Vip".

**3. Brief, disinhibition** (wording, 5 min)
* **Where:** l. 29: "**Disinhibition holds only in a graded form.**"
* **What's inconsistent:** neither task tests disinhibition directly. Task 4 says "consistent with VIP-mediated
  disinhibition, but … not shown to be specific to VIP".
* **Replace with:** "**The data are at most consistent with a graded form of disinhibition.**"

**4. The "later B" check that is not in the package** (wording, 5 min)
* **Where:** l. 404–405: "An earlier check that separated them changed no conclusion; that check is not part of this
  package."
* **Replace with:** "Pooling the second OPHYS_4 with OPHYS_6 does not hide a difference for the Vip skipped-image
  response or Vip–Sst opposition: recovery is already present on the second OPHYS_4 session (Task 4;
  `crosscheck_vip_sst/comparison.md` §3.2)."
* **Why:** it replaces an untraceable statement with a traceable one.

## `vip_sst/README.md`: caveats

**5. Report BH for the claims that do not survive it** (caveat, 20 min)
* **Where and change:**
  * l. 66–67 "(one-sample t-test, two-sided, not corrected for multiple tests)" → add: "Benjamini–Hochberg q values
    within each result table are given for claims near p = 0.05."
  * l. 169–170 "**Vip–Sst is lower while the mouse runs** … p = 0.044" → add "(q = 0.073 after BH; p = 0.10 without
    mouse 782149; Task 4's partial measure is slightly more negative when stationary, n.s.). Not significant after
    correction."
  * l. 178–180 "Vip +0.10 SD (5/6, p = 0.034)" → "Vip +0.10 SD (5/6, p = 0.034, q = 0.057, not significant after
    correction)". Sst (q = 0.009) and Vip − Sst (q = 0.004) survive.
  * l. 110–111 "Vip's excess is smaller for new images (4/4 mice, p = 0.028) and returns with re-exposure (5/5,
    p = 0.029)" → add "(q = 0.050 and 0.051; Task 4 confirms both independently, 6/6 mice, q ≤ 0.026)".
* **Why:** the combined story may only use claims that survive correction or are independently confirmed.

**6. Brief, hits** (caveat, 2 min)
* **Where:** l. 31–32: "before image changes the mouse detects, Sst is slightly lower and Vip slightly higher."
* **Change:** "… Sst is slightly lower (and Vip slightly higher, though not significantly after correction)."

**7. Counts** (caveat, 5 min)
* **Where:** l. 62 "Six mice, 65 sessions across learning." l. 64 "(median 18 …)". l. 173 "60 of 163".
* **Add:** "Typing here is stricter than in the shared table: HCR ids claimed by more than one track or ROI are dropped,
  and a label must be confident in every session. This gives 65 typed image sessions and 163 Sst cells, against 76
  and 199 in Tasks 1/4 (project count: 2,212 typed neurons)."

## `combined_findings_draft.md`

**8. Story paragraph and point 3: same three corrections** (wording, 10 min)
* l. 14–15 "before changes the mouse detects, Sst is slightly lower and Vip slightly higher (task 3)" → "Sst is
  slightly lower (q = 0.009); Vip's rise is not significant after correction".
* Table row l. 24: "Sst lower, Vip higher before hits" → "Sst lower before hits (Vip n.s. after BH)".
* l. 41–43 "Their correlation is about zero (−0.04 on dF/F, +0.09 on events), not negative" → use the replacement
  sentence from fix 1.
* l. 46–47: same change as fix 6.

**9. Add Task 4, or point to `reconciliation/narrative.md`** (wording, 10 min)
* **Where:** l. 3–4 "one story from the three analyses … Task 1 … task 2 … task 3".
* **What's inconsistent:** Task 4 (plasticity, inhibition rule) is missing. Several draft statements are confirmed by
  Task 4 and could cite it: the VIP omission drop and recovery, image responses with novelty, and the opposition
  sentence.
* **Change:** "one story from the four analyses …" and add a point 8: "**Plasticity (task 4).** Changes with
  familiarity are stimulus-specific, not homeostatic: the apparent reversion to the mean appears equally between
  sessions without any stimulus change. The VIP omission response drops for novel images and recovers on the second
  B session, in largely the same cells. Task 4 turns these into a candidate familiarity-dependent inhibition rule for
  NEMO (untested)." Or replace the draft with `reconciliation/narrative.md`.

Optional, no time cost if left: Tasks 1, 2 and 4 say "omitted image"; your report says "skipped image". Defining it
once ("skipped image, called omitted image or omission in tasks 1, 2 and 4") is enough.

---

## Applied by the audit (2026-12-19, branch `reconciliation-fixes`)

Charan, all fixes above (1–9 and the optional "skipped = omitted" definition) were applied by the cross-task audit on
branch `reconciliation-fixes`, not on `main`, using the replacement wording in this file. Your structure and wording
are otherwise unchanged. Review them there before merging.

* **`vip_sst/README.md`:**
  * brief: fixes 1, 2, 3 and 6;
  * Figure 1 caption: skipped = omitted;
  * Data: fix 7;
  * statistics bullet, skipped-image, running and hits bullets: fix 5;
  * single cells: fix 2;
  * Caveats, later-B bullet: fix 4.
* **`combined_findings_draft.md`:**
  * fix 8: story, table, point 3;
  * fix 9: four analyses and a new point 8 on Task 4;
  * "Jack" → "John" in l. 4;
  * Task 2 numbers updated to Thilina's revision: Sst 20.8 % with the calcium-kinetics caveat, Vip 12.7 %, repeat
    effects, Chat p = 0.18 in the two independent mice, 782149 −0.04;
  * "To settle": items marked resolved with pointers to `reconciliation/overview.md`; the session-mapping item is
    still open;
  * "Where things are": Task 4 and audit added.
* **Two follow-ups, also applied (2026-12-19):**
  * `vip_sst/README.md`, the bold heading of the hits bullet (was l. 189) now matches its text: "Before image changes
    the mouse detects, Sst is lower (Vip's rise is not significant after correction)". The numbers are unchanged
    (Vip q = 0.057).
  * `combined_findings_draft.md`, point 5: "the second day of new images" → "the second session with set B (B, second
    exposure)", following the glossary.
* **After an independent re-audit, also applied (2026-12-19):**
  * `vip_sst/README.md`:
    * brief: "98 of those 149 are also anti-coupled to Lamp5 (123/199 overall)". The re-audit proposed "123 of 149",
      but the cross-check table gives 98 cells anti-coupled to both, and 123 is the total anti-coupled to Lamp5;
    * statistics bullet: the missing typed sessions reflect this analysis's stricter mapping (Tasks 1, 2 and 4 type
      both);
    * ramp: "returns with re-exposure" pools the second OPHYS_4 with OPHYS_6 and was not tested for the second
      OPHYS_4 alone.
  * `combined_findings_draft.md`:
    * point 8 (Task 4) qualified to the revised Task 4 README: homeostasis can't be attributed to learning; novel-B
      return n.s.; opposition strengthening residual q = 0.026 / partial q = 0.07; the "doubling" is weak;
    * Lamp5 "six of seven" explanation corrected: the six include the repeat response, under task 2's q + LOMO rule;
    * the 804363 OPHYS_1 mapping gap added to "Session mapping";
    * task 1's pooled "Set B" described as both OPHYS_4 sessions.
* **Final cleanup, also applied (2026-12-20):**
  * README brief: the partial result is now "opposed to Vip after removing Pvalb/Lamp5 activity", following the
    glossary;
  * skipped-image bullet: "Task 4's per-cell tests 6/6; population tests 5/5";
  * single-cell bullet: as many cells (60 of 163) are positively coupled, and 43 are uncoupled;
  * combined draft point 5: Pvalb's novelty rise marked moderate (task 3 q ≤ 0.037, task 4 q = 0.066).
