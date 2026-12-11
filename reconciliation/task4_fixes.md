# Task 4 fixes (for Omar): `task4_oe/` and `visual_learning_eda_oe.ipynb`

**Context.** A read-only consistency audit across all four tasks (`reconciliation/overview.md`). Task 4's documents
already include every settled correction from the Task 3 cross-check:
* SST dip withdrawn;
* VIP lead withdrawn;
* SST rise marked weak;
* VIP–SST negative only after the Pvalb/Lamp5 control, not VIP-specific;
* homeostasis not supported;
* pairwise co-activity listed as not done.

The remaining fixes are small: two numbers that another task measures differently, one link to Task 2, and a banner
on the exploratory `_oe` notebook. Its outdated statements are the source of two cross-task contradictions.

Total: about 45 min, all wording and caveats. Edit `build_nb04.py` only if you want the notebook text to match; the
Markdown files are what others read.

---

## Wording

**1. Link the rule's "no subtypes" to Task 2's within-subclass result** (wording, 5 min)
* **Where:** `inhibition_rule.md` l. 165–166: "**SST molecular subtypes** are not included. No gene, cluster or depth
  predictor of coupling to VIP survived correction".
* **What's inconsistent:** Task 2 finds genes predict 5–25 % of within-subclass differences in omitted-image and
  change responses (Vip omission 18 %, Lamp5 change 15 %). Task 2 also states that a one-population-per-subclass
  model misses this. The two results concern different outcomes (coupling vs response size), so they do not conflict.
  But a reader sees "no subtypes" next to "subtypes matter".
* **Add:** "Within-subclass heterogeneity in response size is real (Task 2: genes explain 5–25 % of within-subclass
  differences in omitted-image and change responses, strongest in Vip). The rule models each subclass as one
  population and leaves this out; adding gene-graded gains within VIP is future work."

**2. Ensembles as future work** (wording, 2 min)
* **Where:** `README.md` l. 150: "**Not done:** the optional analysis of co-activity between pairs of tracked neurons
  (the first step toward assemblies)."
* **Change:** "**Future work (not done):** ensemble analysis, starting with co-activity between pairs of tracked
  neurons. No result in this project measures ensembles or assemblies directly; the rule's assembly predictions
  (§6 of `inhibition_rule.md`) are untested."

## Caveats

**3. Pvalb omission drop is not confirmed by Task 3's leak-free measure** (caveat, 5 min)
* **Where:** `README.md` l. 99, under Solid: "Vip and Pvalb omission responses drop with novel images (6/6, q = 0.041)."
* **What's inconsistent:** for Vip, Task 3's skip excess confirms the drop. For Pvalb on events it does not (1/4 mice
  up, p = 0.20; `vip_sst/results/group_omission_measures.csv`). On dF/F both baseline-subtracted measures fall (0/4
  up), so the result depends on the measure.
* **Change:** "Vip omission responses drop with novel images (6/6, q = 0.041; confirmed by `vip_sst/`). Pvalb's do
  too on this measure (6/6), but not on `vip_sst/`'s skipped-minus-shown events measure (1/4 mice up)." Or move the
  Pvalb half to Moderate.

**4. Size of the novel-B VIP omission response depends on the measure** (caveat, 10 min)
* **Where:** `README.md` l. 86 "to 25–42 % of its familiar size". `README.md` l. 192 and `inhibition_rule.md` l. 40–41,
  l. 122 (`G_nov` ≈ 0.25–0.42) and l. 187 ("only 25–42 % as large").
* **What's inconsistent:** Task 3's skip excess (no backward leak) puts novel B at about 50 % of familiar (CC row 5).
  The per-cell value 0.42 uses "omission − grey before regular images". That is the leak-affected reference behind the
  withdrawn SST dip. Novel images have larger image responses, so more leaks into that reference, which could lower
  the novel ratio.
* **Change:** "25–50 % depending on the measure (25 % population omitted − expected; 42 % per cell vs grey; ≈ 50 %
  `vip_sst/` skip excess)". In the `G_nov` row, set the value to "≈ 0.25–0.5".

**5. Banner on `visual_learning_eda_oe.ipynb`** (caveat, 15 min; untracked, so only if it will be shared)
* **What's inconsistent:**
  * Cell 51 joins labels with `_matched.merge(_labels_all[["hcr_id", "subclass"]], on="hcr_id")`, ignoring mouse. The
    Step 23 tables (246–587 neurons per mouse) are therefore wrong. Cell 60 also says "1,110 to 2,110 distinct typed
    inhibitory neurons per mouse", which contradicts those tables, and cells 48–49 estimate "~2,118" and "~2,500".
  * Cell 60, Step 26: "all subclasses trend negative (less activity on hits)". This is one mouse and one session
    (800995 OPHYS_1, events summed over 0–0.75 s, no baseline). Task 1's six-mouse table contradicts it: hit − miss is
    mostly positive and its sign varies (negative in 2–4 of 6 mice per subclass). Cell 60 also says "301 co-registered
    typed neurons", but cell 57 printed 287.
  * Cell 60, Step 27: the ridge null (R² ≈ 0) is one mouse, one session, change response only. Task 2 supersedes it.
* **Change:** add a first Markdown cell: "Exploratory, one mouse (800995). Superseded by Tasks 1–2. The Step 23 counts
  are wrong (labels joined on hcr_id without mouse); use 2,212 typed neurons in image sessions. The Step 26 hit/miss
  pattern does not hold across mice (Task 1). The Step 27 ridge null is superseded by Task 2."
* **Why:** these are the origin of the "all lower on hits" and ridge-null statements in the project brief.
