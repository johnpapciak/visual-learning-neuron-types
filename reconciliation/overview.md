# Consistency audit across Tasks 1–4: overview

Read-only audit, 2026-12-10. Sources: `subclass_analysis.ipynb` + `results/neuron_features.csv` (Task 1, John);
`origin/thilinabalasooriya-task-2` → `task-2/TASK2_FULL_RESULTS.md`, `task-2/task2_genes_beyond_label_v3.ipynb`
(Task 2, Thilina), plus `visual_learning_eda_oe.ipynb` cells 40–60; `vip_sst/` (Task 3, Charan) and
`combined_findings_draft.md`; `task4_oe/` (Task 4, Omar). The Task 3 ↔ Task 4 reconciliation in
`crosscheck_vip_sst/comparison.md` (with its 2026-12-08 addendum) is taken as settled. Nothing outside this folder was
modified or re-run. The only new numbers here are counts and sign tallies computed from `results/neuron_features.csv`
and `vip_sst/results/group_*.csv` (noted where used).

---

## Verdict

**Mostly cohesive.** The four tasks tell one story at the level of data. Subclass identity strongly separates responses
to repeated and omitted images, and weakly separates change, running and hit-vs-miss responses (Task 1). Within a
subclass, genes add a modest, reliable amount (Task 2). VIP carries a learned expectation signal and SST a stimulus
signal (Task 3). Familiarity changes inhibitory responses in a familiarity-dependent way; a homeostatic contribution cannot be separated
from day-to-day variation (Task 4). Where two tasks measure the same thing, they agree in direction, except where the
result depends on the measure: SST's rise with familiarity (#16) and VIP–SST while running (#35). The contradictions are in **wording, labels and
traceability**, not in the data:

1. **Vip–Chat "replicated in five held-out mice" (Task 2)** conflicts with Task 3's group check. The link was found in
   four mice (788406, 790322, 800995, 804363), so only 782149 and 800792 are independent: −0.04 and +0.10 to +0.24.
   *Not independently replicated.*
2. **"All subclasses lower on hits"** (`_oe` notebook, cell 60; one mouse, one session) conflicts with Task 1's
   six-mouse table: the sign of hit − miss varies by mouse and is mostly positive on dF/F.
3. **"Novel" covers more than the first B session.** Task 1's "Set B minus familiar A" pools both OPHYS_4 sessions,
   and Task 2 calls the second OPHYS_4 "novel day 2". By the project definitions that session is "B, second exposure",
   and VIP recovery is already visible in it.
4. **Task 3 and the combined draft headline effects that do not survive BH:** VIP higher before hits (q = 0.057) and
   Vip–Sst lower while running (q = 0.073). Their headline "not anticorrelated" also omits the agreed partial
   correlation result.
5. **Sst "omission/skipped-image" effects on dF/F.** Task 1's Sst − Vip reversal and Task 2's strongest gene effect
   (Sst omission, 24.5 %) both use dF/F with a pre-image baseline. Tasks 3 and 4 show on events that SST has no
   detectable omission response, so these dF/F values mainly measure the missing image response. Wording can label this. Whether
   Task 2's gene effect is really about image-response size needs a small re-run (see `task2_fixes.md`).
6. **Neuron counts** differ because the tasks count different things: 1,785 / 2,087 / 2,212 / 2,277 typed neurons, and
   163 vs 199 vs 210 Sst cells. All of these are explained below. "1,653 neurons in five of six mice" cannot be traced
   to any saved output; retire it. The `_oe` notebook's per-mouse counts (Step 23) come from the known
   hcr_id-only join bug.
7. **Traceability.** Task 2's saved notebook outputs are from the one-mouse quick test (the printout says
   `QUICK_TEST=True`). The full-run tables (`task2_outputs/`) and the depth-check script are not in the repo. Task 1's
   notebook needs `results/session_manifest.csv`, which is also not in the repo.
8. **Coverage.** `combined_findings_draft.md` covers Tasks 1–3 only; Task 4 is missing.

No document claims ensemble or assembly results from the data; Task 4 lists pairwise co-activity as "Not done".
Withdrawn claims (SST omission dip, VIP leads SST) are withdrawn consistently in Task 4's Markdown documents and, since
the final pass, in the notebooks' summary cells; homeostasis is reported as inconclusive. None of these appear in
Tasks 1–3.

**Not resolvable by wording alone:** (a) whether Task 2's Sst omission gene effect survives once image-response size
is controlled (small re-run), and (b) Vip–Chat independent replication. A re-run with the correct held-out set is
small, but only two independent mice exist, so it stays preliminary whatever the re-run gives.

**Update 2026-12-19 (Task 2 revision, commit `0cfdeec` on `origin/thilinabalasooriya-task-2`).** Items 1 and 7
are resolved. Vip–Chat is now described as a lead that is not replicated (independent mice: p = 0.18, 1/2 positive).
The full-run tables, the re-saved full-run notebook and the depth-check script are committed. Item 5 is resolved for
Task 2 by wording plus a re-run: the Sst effect survives image-size control (20.8 %) and is now described as dF/F
shape, possibly calcium kinetics. Whether it is omission coding stays open (an events re-run needs the NWB data).
Two new wording issues remain; see the update note in `task2_fixes.md`. Items 3, 4 and 8 were later fixed by the audit
on branch `reconciliation-fixes`, and Task 1's manifest (item 7) is added there as a labelled
reconstruction.
Items 2 and 6 are handled by the glossary and the `_oe` notebook's banner.

**Final check (2026-12-20, branch `reconciliation-fixes`, after two independent re-audits).**
* **Teammates:** Thilina (Task 2, commit `0cfdeec` on his branch) applied the nine original Task 2 fixes. John and
  Charan have pushed nothing.
* **Everything else** in the table below was applied by this audit on `reconciliation-fixes`. Owners should review it
  before merging. All edits are text only; no notebook was re-run and no output changed.

| Task | Fixed by | What is fixed | Still open |
|---|---|---|---|
| 1 | audit | `subclass_analysis.ipynb` Markdown cells 10 and 16 (fixes 1–6); `results/session_manifest.csv` reconstructed and labelled per row (7a); first-OPHYS_4 contrast `reconciliation/fix8_first_ophys4_contrast.py`, which changes no conclusion (0/32 sign flips, 0/92 pass BH) | **7b (John):** seconds or frames for the response windows. A one-session test matched traces and events exactly but neither window version (median error 0.005–0.009 dF/F) |
| 2 | owner; open items noted by the audit | The nine original fixes (owner) | For Thilina (`task2_fixes.md`, end): abstract and slide 2 wording; "real-and-transferable" definition (62 vs 51); hit − miss null for familiar images only; Sst detectable effect ≈ 20 %; Lamp5 omission-change power 0.70; "Only Vip" holds only under the transfer criterion; the audit's own Vip–Chat wording error (l. 275) |
| 3 | audit | `vip_sst/README.md`: fixes 1–7, skipped = omitted, hits heading, Lamp5 overlap (98 of 149), mapping-gap note, pooled ramp recovery, "opposed" for the partial result, Task 4's per-measure counts, positively coupled cells (60/163). `combined_findings_draft.md`: fixes 8–9, Task 2 numbers, Task 4 point 8, Lamp5 repeat explanation, 804363 gap, pooled "Set B", Pvalb novelty rise moderate, "John" | Session mapping: Task 3's build has no typed cells for 804363's OPHYS_1 or 782149's first OPHYS_4 |
| 4 | owner and audit | Owner: fixes 1–5. Audit: README and `vip_sst_summary.md` labels now match this table (Solid 9 and the single-cell result → Moderate; SST rise → Weak); cap basis (1.6× lower bound from Pvalb, moderate; ≈ 1.8× from Vip and Lamp5); "no detectable" SST omission response; per-measure counts; homeostasis inconclusive; opposition ratio weak; notebook summary cells (nb02, nb03, nb04) updated, Markdown only; `comparison.md` §5 and §6 corrected | None. By design Task 4 cannot be re-run from the repository: the notebooks, figures and Markdown files are the record |

**Status changes in the final pass:**
* Under the evidence-only key, #27, #29, #36, #38, #42 and #43 move from moderate to **solid**, tagged "(Task 3 only)"
  or "(Task 4 only)".
* #30 and #47 stay moderate.
* #40 and #41 stay moderate: they come from a separate dataset, and #40 also depends on the signal.
* #18 now says "no detectable response", and #49 gives the cap basis.

No README, results summary or the combined draft contradicts this table or `narrative.md`.

---

## Claims table

**Status key.** *solid* = BH q < 0.05 at the mouse level, same sign in ≥ 5/6 mice (or 5/5), robust to the measure
checks done, and not contradicted by another task. *moderate* = same sign in ≥ 5/6 mice but q ≥ 0.05; or significant
but dependent on the measure, one mouse, or a non-specific quantity, or not better than the alternative it is compared
with. Statuses rate the evidence only: a claim tested by one task is tagged "(Task 3 only)" or "(Task 4 only)" rather
than downgraded. *weak* = one measure or
comparison only, ≤ 4/6 mice, or not independently replicated. *not supported* = tested and null or contradicted.
*withdrawn* = claimed earlier and retracted after checks.

T1–T4 = tasks; "+" supports, "−" contradicts, "·" not tested. CC = `crosscheck_vip_sst/comparison.md`.

### Subclass and genes (Tasks 1–2)

| # | Claim | Status | T1 | T2 | T3 | T4 | Source |
|---|---|---|---|---|---|---|---|
| 1 | Subclass strongly separates repeated-image (median within-mouse ε² 0.454) and omitted-image (0.311) responses; weakly separates change (0.049), running (0.075) and hit − miss (0.014). Familiar images; same order in O4 and O6 | **solid** (within-mouse KW, BH; every eligible omission and repeat test passes) | + | · | + (qualitative) | · | `subclass_analysis.ipynb` cells 7, 15, 16 |
| 2 | Sst > Vip for repeated images (6/6); Vip > Sst for omitted images (6/6) | **solid** for the sign. Label: Sst's negative "omission response" on dF/F (baseline −1.0 to −0.1 s) is the missing image response, not suppression | + | · | + (Sst has no detectable omission response on events) | + | T1 cell 15–16; `vip_sst/README.md` l. 120–124; `task4_oe/README.md` l. 79–86 |
| 3 | Per-subclass changes across conditions, tested across mice | **not significant** (0/92 signed-rank tests pass BH; with 6 mice none can) | + | · | · | · | T1 cell 15 |
| 4 | Pvalb change responses larger for novel B than familiar A | **moderate** (T1 mixed model +0.027 dF/F, first sessions, 5 mice, an estimate only: the model reports no standard errors or p-values; T4: 6/6, sign-flip p = 0.031, events t-test p = 0.13) | + | · | + (5/5 image response up) | + | T1 cell 13/16; `task4_oe/01…ipynb` §5; README l. 115–116 |
| 5 | Hit − miss response differs little between subclasses and its sign varies by mouse | **moderate** (T1 ε² 0.014). "All subclasses lower on hits" (`_oe` cell 60, one mouse, events) is **not supported** across mice | + | + (genes add ≈ 0) | · | · | T1 cell 16; audit tally of `neuron_features.csv` (OPHYS_1: hit − miss < 0 in 2–4/6 mice per subclass) |
| 6 | "Lamp5 has the largest change response" | **not supported** as a general claim: true in mouse 800995 only; Sst largest in 4/6 mice | − | · | · | · | `visual_learning_eda.ipynb` / `_oe` cell 40; audit tally of `neuron_features.csv` |
| 7 | Within-subclass responses are reliable (split-half 0.85–0.99; day-to-day 0.55–0.90; hit − miss weakest, 0.46–0.62) | **moderate** (one analysis; now traceable to `task-2/outputs/step1_reliability.csv`, `step2_pooling.csv`) | · | + | · | · | `TASK2_FULL_RESULTS.md` §2 |
| 8 | Genes add 5–25 % beyond the subclass label within Vip, Sst and Lamp5; positive in held-out mice. After controlling each cell's image-response size: Vip omitted image 18.1 → 12.7 %; Lamp5's omitted-image effect merges into its change effect (7.9 → 2.8 %); Lamp5 change 15.1 % | **moderate** (cell-level stats; traceable to `task-2/outputs/step4_main_results.csv` and `post_reconciliation/outputs/fix8_*.csv`) | · | + | · | · | `TASK2_FULL_RESULTS.md` §0, §3.1 |
| 9 | Genes predict Sst cells' dF/F after an omitted image beyond image-response size (24.5 % → 20.8 % with each cell's repeat response controlled; held-out mouse 17.4 %) | **moderate** for this statement. **Not supported** as Sst *omission coding*: Sst has no detectable omission response on events, and the top genes (Calb1, Calb2) are calcium buffers, so the effect may be dF/F kinetics. Only an events-based re-run (needs the NWB data) can decide | · | + (now worded as dF/F, interpretation open) | · (no conflict with the current wording) | · | `TASK2_FULL_RESULTS.md` §3.1; `post_reconciliation/outputs/fix8_omission_vs_image_size.csv` |
| 10 | Genes add < 5 % for hit − miss (Pvalb, Vip, Lamp5; < 10–20 % for Sst) | **moderate** (power-bounded null; familiar images. In novel sessions Lamp5 shows a small effect, 2.7 % on B day 1, q = 0.005, still under 5 %) | + (label also ≈ 0) | + | · | · | `TASK2_FULL_RESULTS.md` §4 |
| 11 | About half of each Pvalb gene effect is depth | **moderate** (now traceable: `post_reconciliation/task2_depth_check.py`, `depth_check.csv`) | · | + | · | · | `TASK2_FULL_RESULTS.md` §5 |
| 12 | Vip cells with more Chat raise their omission response more from first to second B session | **weak** (lead for future work): found in 4 mice (pooled ρ 0.22, 4/4). Independent mice only (782149 + 800792, 131 cells): β = 0.0036 ± 0.0039, one-sided p = 0.18, positive in 1/2 (ρ −0.04 and +0.12) | · | + (now: not replicated) | + (agrees) | · | `TASK2_FULL_RESULTS.md` §7; `post_reconciliation/outputs/fix9_*.csv`; `vip_sst/results/group_chat.csv` |
| 13 | Chat predicts the VIP pre-image ramp | **not supported** (p = 0.46) | · | + | · | · | `TASK2_FULL_RESULTS.md` §7 |
| 14 | Earlier ridge null (R² ≈ 0) | **superseded**: one mouse (800995), one OPHYS_1 session, change response only, Pvalb/Vip, events 0–0.75 s, no reliability check. Single-mouse join, so not affected by the cell-51 bug. Consistent with Task 2's small change effects (Pvalb 5.0 %, Vip 6.3 %) | · | + | · | · | `_oe` cells 58–60 |

### VIP vs SST (Tasks 3–4)

| # | Claim | Status | T1 | T2 | T3 | T4 | Source |
|---|---|---|---|---|---|---|---|
| 15 | SST responds to every image | **solid** | + (repeat 6/6) | · | + | + | `vip_sst/README.md` l. 112; T4 README |
| 16 | SST image response rises with familiarity | **weak** (raw T3→O1 6/6 q = 0.027; baseline-subtracted 4/6 n.s.; T3 4/6 p = 0.21) | · | · | − | + (weak) | CC §4.3 |
| 17 | VIP learns a pre-image ramp: grows with training, drops for novel B, returns | **solid** (Task 3 only; 6/6 q = 0.020; 5/5 q = 0.023; 5/5 q = 0.023) | · | · | + | · | CC §3.3 |
| 18 | VIP rises during omitted images; SST shows no detectable response (events +7 %, p = 0.089; a small suppression can't be ruled out) and no rebound | **solid** (VIP +48 % to +100 % under every reference, 6/6; T3 skip excess 5/5 q = 0.003) | (+) | · | + | + | CC §4.1; T4 README l. 79–86 |
| 19 | VIP omission response drops for novel B and recovers on the second B session (before O6) | **solid** (T4: 5/5 population, 6/6 per cell, q ≤ 0.026; T3 q = 0.050 / 0.051, borderline alone) | (+, T1: Vip A→B omission −0.023, 6/6, n.s.) | · | + | + | CC row 5, §3.2 |
| 20 | Size of the novel-B VIP omission response relative to familiar | **moderate**: 25–42 % (T4) vs ≈ 50 % (T3) depending on measure | · | · | + | + | T4 README l. 88–90; CC row 5 |
| 21 | Novel B raises Vip and Lamp5 image responses; SST does not jump | **solid** | · | · | + | + | CC row 7a |
| 22 | Novel B raises Pvalb image responses | **moderate** (T4 6/6 q = 0.066; T3 5/5 q ≤ 0.037) | + | · | + | + | CC row 7a |
| 23 | Pvalb/Vip/Lamp5 responses fall with training and with re-exposure | **moderate** (T4 q = 0.05–0.07; T3 q = 0.04–0.07) | · | · | + | + | CC row 7a |
| 24 | Pvalb omission response drops for novel B | **moderate**: T4 raw omission level 6/6 q = 0.041; T3 skip excess on events 1/4 up, p = 0.20; dF/F measures 0/4 up | · | · | ± | + | T4 README l. 98–99; `vip_sst/results/group_omission_measures.csv` |
| 25 | Raw / residual VIP–SST ≈ 0 to +0.09; negative in 6/6 mice only after removing Pvalb/Lamp5 activity (partial −0.12 / −0.18 / −0.25); specificity to VIP over Lamp5 not established | **solid** (settled) | · | · | + | + | CC §3.1 |
| 26 | Vip–Sst is Sst's weakest pairing (below Pvalb–Sst, 6/6) | **solid** | · | · | + | + | CC row 1b |
| 27 | Opposition is strongest while an image is on screen | **solid** (Task 4 only; 5/6, q = 0.019; partial measure, not VIP-specific) | · | · | · | + | T4 README l. 77 |
| 28 | The VIP–SST correlation falls with training (T3 → O1): the residual correlation drops from slightly positive to about zero (6/6, q = 0.026), and the partial correlation becomes more negative, though not significantly (q = 0.071) | **moderate** (partial q = 0.019 without 782149) | · | · | · | + | T4 README l. 119–122 |
| 29 | Novelty weakens opposition in stationary periods and it recovers | **solid** (Task 4 only; 5/5, q = 0.011 / 0.027; partial measure) | · | · | · | + | T4 README l. 94–95 |
| 30 | Most single SST cells are anti-coupled to VIP | **moderate, only with the quantity named**: 149/199 partial; 49/199 residual (T4); 60/163 residual dF/F (T3); only 51/199 VIP- but not Lamp5-anti-coupled | · | · | + (a third) | + | CC §4.2 |
| 31 | VIP-specific single-cell anti-coupling | **not supported** | · | · | · | + | T4 README l. 146 |
| 32 | Gene / cluster / depth predicts SST coupling to VIP | **not supported** (trends q ≥ 0.07) | · | (different outcome) | · | + | T4 README l. 148 |
| 33 | SST dips below grey during omitted images | **withdrawn** (reference-window artifact) | · | · | − | withdrawn | CC §4.1 |
| 34 | VIP leads SST | **withdrawn** (2/6 mice on dF/F) | · | · | · | withdrawn | CC addendum |
| 35 | Vip–Sst lower while running | **weak** (T3 p = 0.044, q = 0.073, p = 0.10 without 782149; T4 partial: stationary more negative, n.s.) | · | · | + | − (n.s.) | CC row 2, §3.3 |
| 36 | Before detected changes, Sst is lower | **solid** (Task 3 only; 0/6 above zero, q = 0.009; small, −0.15 SD) | · | · | + | · | CC §3.3 |
| 37 | Before detected changes, Vip is higher | **weak** (q = 0.057) | · | · | + | · | CC §3.3 |
| 38 | Running drives Vip but not Sst on grey screen; with images on, Sst follows running | **solid** (Task 3 only; 6/6, q = 0.019 / 0.028) | · | · | + | · | CC §3.3 |
| 39 | Strict on/off disinhibition ruled out; data at most consistent with graded disinhibition | **moderate** (interpretation; no manipulation) | · | · | + | + | T3 README l. 33; T4 summary l. 122 |
| 40 | Allen Visual Behavior: novelty (not image identity) raises Vip, cuts Sst | **moderate** (separate dataset, q = 0.009 / 0.019) | · | · | + | · | CC §5 |
| 41 | More excitatory cells respond to new images (×1.53, Allen VB) | **moderate** (separate dataset; not a per-step cap test) | · | · | + | cited | CC §5 |
| 42 | No replay of the skipped image in inhibitory decoding | **solid** (Task 3 only; 0/6, q = 0.010) | · | · | + | · | CC §3.3 |
| 43 | New-image response patterns settle within the first session | **solid** (Task 3 only; 5/5, q = 0.016; inhibitory cells, not an ensemble analysis) | · | · | + | cited | CC §3.3 |
| 44 | NEMO's learning rule produces no VIP-like ramp (321 runs, one small setup) | **moderate** (simulation; does not show NEMO cannot) | · | · | + | · | `vip_sst/README.md` §5 |
| 51 | The partial VIP–SST r is more negative when the mouse is disengaged (rolling hit rate < 0.1) than engaged (≥ 0.3), compared within sessions (−0.13 vs −0.11). This runs opposite to a simple "VIP gates SST during engagement" account | **solid** (Task 4 only; 6/6, q = 0.020; partial measure, not VIP-specific; disengaged periods are concentrated in OPHYS_6) | · | · | · | + | `task4_oe/03_step2b_vip_sst_deeper.ipynb` cell 7 |

### Plasticity and rule (Task 4)

| # | Claim | Status | T1 | T2 | T3 | T4 | Source |
|---|---|---|---|---|---|---|---|
| 45 | Homeostatic set-point plasticity tied to learning | **inconclusive**: reversion also appears with no stimulus change (no-change controls combined −0.28 to −0.32, q ≤ 0.046), though only weakly and not significantly between the two familiar OPHYS_1 sessions (−0.07 to −0.20). It can't be attributed to learning or separated from day-to-day variation | · | · | · | + | T4 README l. 138–142 |
| 46 | Familiarity-dependent effects: novel B returns to or above early-training levels | **moderate** (5/6 per subclass, n.s.) | (+) | · | + | + | T4 README l. 117–118 |
| 47 | Stimulus history predicts how Vip and Lamp5 cells change (held-out-mouse skill 0.26–0.30) | **moderate**: significant (Task 4 only; 6/6, q ≤ 0.011), but not significantly better than a cell's starting level (Vip q = 0.23, Lamp5 q = 0.072), so "mainly" is untested | · | · | · | + | T4 README l. 103–105 |
| 48 | The VIP omission response lives in a stable set of cells (ρ = 0.81; recovery ≈ 83 % from already-responsive cells) | **solid** (Task 4 only) | · | · | · | + | T4 README l. 92–93 |
| 49 | Candidate NEMO rule: novel cap ≈ 1.6–1.8 × familiar (1.6× lower bound from Pvalb's +62 %, moderate; ≈ 1.8× from Vip and Lamp5, +78–83 %, solid); SST threshold grows with familiarity (weak); VIP opposition ≈ 2× familiar/novel (weak: means over different mouse sets; paired familiar → novel +0.079, 5/5, q = 0.14; not VIP-specific); omission release driven by VIP (solid input; δ_om free) | **proposal, not tested** | · | (within-subclass heterogeneity not modelled) | (NEMO has no per-subclass rule) | + | `task4_oe/inhibition_rule.md` |
| 50 | Ensembles / assemblies measured in the data | **not done**: future work | · | · | · | listed as not done | T4 README l. 160–162 |

---

## Glossary (use these everywhere)

### Stages

| Label | Session type | Meaning | Use | Do not call it |
|---|---|---|---|---|
| T3 | TRAINING_3 | First image-training stage, set A | "early training" | — |
| T4, T5 | TRAINING_4, TRAINING_5 | Later training on A | "late training". Task 3 pools them as `imagesA_late` | — |
| O1 | OPHYS_1 (×2) | Imaging with familiar set A | "familiar A" | — |
| O4 first | first OPHYS_4 | First exposure to set B | "**novel B**" (the only novel session) | — |
| O4 second | second OPHYS_4 | Next day, set B again | "**B, second exposure**" | "novel", "novel day 2" |
| O6 | OPHYS_6 (×2–3) | Set B repeated; reward largely absent, mice mostly stop licking | "**B repeated (likely extinction)**" | "novel" |

Pooled labels, state them when used: Task 3 `novel_B_repeat` ("later B") = O4 second + O6. Task 1 "OPHYS_4_images_B"
= both O4 sessions (median across them). Task 2 `novel_late` = O4 second only.

**Familiar vs novel** refers to image-set exposure only. Familiar/novel comparisons are confounded with session order
in this dataset; Allen Visual Behavior (Task 3 §2) is the only test that separates novelty from image identity.

### Response measures (always name which one)

| Task | Signal | Image/change response | Omission measure |
|---|---|---|---|
| 1 | dF/F | mean 0–0.4 s minus −1.0 to −0.1 s (baseline spans the previous flash) | same windows, after omitted onset |
| 2 | dF/F | 0–0.5 s minus −0.25–0 s | 0–0.75 s minus −0.25–0 s |
| 3 | events (dF/F for correlations, running, hits) | population 0.125–0.375 s minus −0.375 to −0.25 s | "skip excess": skipped minus shown, 0.375–0.75 s, no baseline |
| 4 | events | per cell, mean 0–0.5 s, no baseline | raw 0–0.5 s level; "omission vs grey" (late grey before regular images, leak-affected); own pre-window |
| `_oe` | events | summed 0–0.75 s minus 0.5 s pre-baseline | same |

Agreement check: Task 4 vs Task 1 per-neuron Spearman r, median per condition, 0.59–0.73 for change responses and
0.70–0.77 for omission responses (`task4_oe/01_step1_building_block.ipynb` §4).

### Correlation terms

* **Raw r**: correlation of population traces.
* **Residual r**: after removing task-locked activity and running.
* **Partial r**: residual, also controlling for Pvalb and Lamp5 population activity.
* **Opposition strength** = −(partial VIP–SST r). Use it for population-level VIP–SST; it is not VIP-specific.
* **Anticorrelation**: reserve for raw or residual r < 0. VIP–SST is not anticorrelated in this sense.
* **Coupling / anti-coupling**: a single cell's correlation with a population. Always say "residual" or "partial".
* **Disinhibition**: a circuit mechanism. Nothing here tests it directly; say "consistent with graded disinhibition".

### Events

* **"Event responses" (Task 1)** means dF/F responses to stimulus events (image changes, repeats, omissions, hits,
  misses). It does not mean deconvolved events, which Tasks 3 and 4 call "events". Say "dF/F responses" for Task 1.
* **Omitted image** (= *omission* = *skipped image* in Task 3): an expected flash that is not shown. Use "omitted
  image" in the report; define "skipped" once if Task 3 figures keep it.
* **Hit / miss**: change trials with / without a lick in the response window, auto-rewarded excluded. Task 1 and Task 2
  measure the **post-change** response; Task 3 measures the **1.5 s before** the change. Name the window.

### Statistics

The mouse is the unit for every across-mouse claim (Tasks 1, 3, 4). Tasks 1 and 2 use cells as the unit within a
mouse (KW tests; ridge / permutation within mouse). Task 2's Vip–Chat p = 4 × 10⁻⁸ is cell-level (438 cells);
mouse-level it is 4/5 positive. BH correction: Tasks 1, 2 and 4 apply it; Task 3 does not (BH values in CC §3.3).
With 5 or 6 mice an exact sign test cannot go below p = 0.0625 or 0.031.

### Canonical counts

| Quantity | Value | Where it comes from |
|---|---|---|
| Mice | **6**, all with HCR gene tables | all tasks |
| Sessions in the shared table | 142 completed (all stages, including gratings and passive) | Task 1 |
| Image sessions (T3 onward) | **78**, of which **76** can be typed (790322's first O1 and one 782149 T5 have no co-registration rows) | Task 4 |
| Sessions with ≥ 5 SST cells | 69 of 76 (782149 contributes 7 of 14) | Task 4 |
| Typed sessions after Task 3's stricter mapping | 65 (no typed cells for 804363's OPHYS_1 or 782149's first OPHYS_4; Tasks 1, 2 and 4 type both) | Task 3 |
| **Typed inhibitory neurons in image sessions** | **2,212**: Pvalb 775, Vip 699, Lamp5 539, Sst 199 (key = mouse, hcr_id) | Task 4; reproduced from `neuron_features.csv` |
| ... in all sessions | 2,277 (Pvalb 798, Vip 718, Lamp5 551, Sst 210); 2,318 with Sncg 41 | Task 1 |
| ... in OPHYS sessions only | 2,087 | audit count |
| ... with familiar (O1) data | 1,785 (Pvalb 601, Vip 601, Lamp5 441, Sst 142) | Task 2's familiar table, reproduced |
| ... in Task 2's full model table | 2,002 (all five subclasses including Sncg; O1 and both O4 sessions) | Task 2 v3 notebook, saved full-run output |
| Sst cells in Task 3 | 163: HCR ids claimed by > 1 track or ROI are dropped; label must be confident in every session | Task 3 |
| SST cells per session | 13–35 (Task 4 range), median 18 (Task 3); 782149 1–6 (median ≈ 4.5) | Tasks 3, 4 |

**Quote:** "2,212 molecularly typed inhibitory neurons (775 Pvalb, 699 Vip, 539 Lamp5, 199 Sst) tracked across 76
image sessions in 6 mice." Give the other counts only with their scope.

**Retire:** "five of the six mice have typed neurons, 1,653 neurons". It is not in any file on `main` or the Task 2
branch, and no subset of the shared table reproduces it (the closest are 1,654 and 1,656 for unrelated subsets). All
six mice now have gene tables. The Task 2 notebook's demo generator notes an earlier state where one mouse had none,
which is the likely origin. Also retire the `_oe` notebook's Step 23 counts (per-mouse 246–587, "1,110 to 2,110 per
mouse", "~2,500", "~2,118"). Cell 51 joins labels on `hcr_id` alone, so HCR ids from different mice collide.

---

## Limitations and robustness checks

The limitations everyone should state are listed in `narrative.md`. Two robustness checks were added for Task 4
(`task4_oe/05_robustness_checks.ipynb`, cached data only, 2026-12-20). Neither changes a claim's status.

* **Homeostasis (#45 stays inconclusive).** Each mouse's reversion slope across learning was paired with its no-change
  controls.
  * No comparison passes BH (smallest q = 0.14).
  * Against the weak OPHYS_1 control, Pvalb and Lamp5 revert more across learning (5/5 and 4/5 mice, p = 0.017 and 0.044).
  * Against the T3 and OPHYS_6 controls, or their mean, learning and control reversion are about equal.
* **Running and arousal (#21, #22, #23 unchanged).**
  * The T3 → O1, novelty and second-B changes of Pvalb, Vip and Lamp5 keep their direction with per-presentation running
    regressed out and on stationary presentations only.
  * Running differs little between conditions (+0.4 to +4.4 cm/s, n.s.).
  * On stationary presentations the effects are smaller: novelty rise +41–46 % instead of +62–83 %, which puts the rule's
    cap at ≈ 1.4–1.5×; and Vip's second-B decrease is n.s. (q = 0.14). These are robustness bounds, not corrected
    estimates.
  * q values are computed in Step 3's 20-test family, the same family as the claims table. The Vip and Lamp5 novelty
    rises stay significant in every version (q ≤ 0.027), so #21 holds. The T3 → O1 decrease for Vip and Lamp5 stays
    borderline (q = 0.051 raw, 0.046 with running regressed out, 0.059 stationary only), so #23 stays moderate. Pvalb's
    novelty rise is q = 0.046–0.066, so #22 stays moderate.

## Files in this folder

| File | For |
|---|---|
| `overview.md` | This audit |
| `narrative.md` | One-page project story for the presentation and report |
| `task1_fixes.md` | John: 2 wording, 5 caveat, 1 optional small re-run (applied by the audit 2026-12-19 except 7b) |
| `task2_fixes.md` | Thilina: 4 wording, 3 caveat, 2 small re-runs (all applied as of 2026-12-19; 2 wording items remain, see its update note) |
| `task3_fixes.md` | Charan: 6 wording, 3 caveat (README and `combined_findings_draft.md`); applied by the audit 2026-12-19 |
| `task4_fixes.md` | Omar: 2 wording, 3 caveat (Task 4 docs and `visual_learning_eda_oe.ipynb`) |
| `fix8_first_ophys4_contrast.py`, `.csv` | Task 1 fix 8: A→B within-neuron contrast with the first OPHYS_4 only, vs pooled |
