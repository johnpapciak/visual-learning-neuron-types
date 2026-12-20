# Combined findings (draft)

*Draft for the group to edit: one story from the four analyses of the Allen Visual Learning data. Task 1 is the
subclass comparison (John), task 2 the genes within a subclass (Thilina), task 3 Vip, Sst and NEMO (Charan), task 4
plasticity and a candidate inhibition rule (Omar).
Short on time: read the first paragraph and the table. Sources are listed at the end.*

## The story in one paragraph

An inhibitory neuron's molecular type tells us how it responds to the **image schedule** (an image that arrives
on time, or one that fails to), and much less about the **mouse's choice**. Between subclasses, repeated and
skipped images separate the types far more than image changes or hits versus misses (task 1). Between Vip and
Sst, the difference is stimulus versus learned expectation: Sst responds to every image, while Vip learns when
the next image is due (task 3). Within a subclass, genes predict the differences between cells best for skipped
images, and not at all for hits versus misses (task 2). The one type-specific link to choice we found is small:
before changes the mouse detects, Sst is slightly lower (q = 0.009); Vip's rise is not significant after correction
(task 3).

## How the parts line up

| Response to | Between subclasses (task 1) | Within a subclass, from genes (task 2) | Vip versus Sst (task 3) |
|---|---|---|---|
| A repeated image | Largest, 0.454 | About 0 in Pvalb, Sst and Lamp5; Vip 6.1% | Sst responds to every image; Vip rises before it |
| A skipped image | Large, 0.311 | Largest: Sst 20.8% (dF/F; may be calcium kinetics), Vip 12.7%, with image-response size controlled | Vip keeps rising; Sst only lacks its image response |
| An image change | Small, 0.049 | Lamp5 15.1%, Vip 6.3%, Pvalb 5.0% | Every type responds more to a change than to a repeat |
| Hit minus miss | Smallest, 0.014 | About 0 (5% would have been detected; 10–20% in Sst) | Before the change: Sst lower before hits (Vip n.s. after BH) |
| Running | Small, 0.075 | Vip 7.6% | Gray screen: Vip follows running, Sst does not. With images on, Sst does too |

Task 1 column: how strongly subclass separates the response within a mouse (a rank effect size from 0 to 1;
median across mice, familiar images). Task 2 column: share of the differences between cells of one subclass that
14–16 genes predict beyond the label, on held-out cells. In task 3, "events" are dF/F deconvolved into estimated
firing, and counts such as 5/5 are mice (not every mouse has every stage).

## How each finding folds in

1. **Subclasses differ most on the image schedule (task 1).** The clearest contrast is a reversal seen in all six
   mice: Sst responds more than Vip to repeated images, Vip more than Sst to skipped ones.
2. **That reversal is stimulus versus learned expectation (task 3).** Sst responds to every image, with no
   detectable change with training (p = 0.21) or, in our mice, with new images (p = 0.71). Vip rises before each
   expected image and keeps rising when it is skipped. Its ramp is learned: it grows with training (6/6 mice,
   p = 0.007), drops on the first day of new images (5/5, p = 0.011) and returns with re-exposure (5/5,
   p = 0.010).
3. **Vip and Sst oppose each other in a graded way, not as a switch (task 3).** Their correlation is about zero
   (−0.04 on dF/F, +0.09 on events), Sst's weakest pairing (below Pvalb–Sst in every mouse, p = 0.007). It becomes
   negative in all six mice only after also removing activity shared with Pvalb and Lamp5 (partial r −0.18 on
   events, −0.25 on dF/F). That step also pushes Lamp5–Sst negative, so the effect is not shown to be specific to
   Vip. Two effects go the way disinhibition predicts. In Allen Visual Behavior (a separate
   dataset: 10 Vip mice, 10 Sst mice), new images raise Vip's image response (events 10/10 mice, p < 0.001;
   dF/F 7/10, p = 0.017) and cut Sst's (dF/F 10/10, p = 0.003; events 8/10, p = 0.040). And before changes the
   mouse detects, Sst is slightly lower (−0.15 of a session's standard deviation, q = 0.009) and Vip slightly
   higher (+0.10, not significant after correction).
4. **The subclass label is not the floor (task 2).** Within Vip, Sst and Lamp5, genes predict 5–25% of the
   differences between cells, also in mice left out of the fit. Pvalb's effects are smaller, and about half of
   each is depth. Read with task 1: for skipped images the label separates the types (0.311) and genes add
   13% within Vip and 21% within Sst once image-response size is controlled (the Sst value is dF/F and may reflect
   calcium kinetics, since Sst shows no detectable skipped-image response on events). For image changes the label separates little (0.049) and gene levels inside Lamp5
   add 15% (a finer cluster label adds only 3.0% there, gene levels 12.6% on top).
5. **New images raise the responses of Vip, Pvalb and Lamp5; Sst's does not rise (all three).** In task 3, the
   image response grows with new images in Vip, Pvalb and Lamp5 (5/5 mice each; Pvalb's rise is moderate: task 3
   q ≤ 0.037, task 4 q = 0.066) and not in Sst (3/5, p = 0.71);
   in Allen Visual Behavior, Sst's falls. In task 1 (set B = both OPHYS_4 sessions pooled), nine changes with new images
   have the same sign in all six mice, none of them in Sst (which has the fewest cells). Vip stands out because its ramp changes significantly
   at every step (training, new images, re-exposure). Lamp5 follows more weakly (training 5/6 mice, p = 0.07;
   re-exposure 5/5, p = 0.010). In task 2, gene effects on how a cell changes from the first to the second session
   with set B (B, second exposure) transfer to new mice only in Vip.
6. **One gene link, Vip and Chat (tasks 2 and 3).** Vip cells with more Chat increase their skipped-image
   response more as new images become familiar. This came from a screen in four mice (correlation +0.22
   overall, 0.00 to +0.44 in single mice; 312 cells), and task 2's separate pipeline finds it too. But three of
   task 2's five "held-out" mice were among those four. Of the two new mice, 800792 gives the same size on the
   original measure (+0.24, 62 cells, p = 0.06) and +0.10 to +0.12 on task 2's: consistent with the link, not a
   confirmation. 782149 gives −0.04 in task 2's analysis and cannot be tested in task 3's data. Task 2's re-run in
   these two mice gives β = 0.0036 ± 0.0039 (one-sided p = 0.18, positive in 1 of 2), so task 2 now calls it a lead,
   not a replication. Chat does not predict the ramp (task 2: p = 0.46).
7. **NEMO (task 3).** As far as we can tell, NEMO makes no prediction about Vip or Sst in this task: it does not
   model local interneurons explicitly, and it has no general rule for when a whole area is released from
   inhibition. Its authors point to Vip cells when arguing that its on/off area switch is biologically
   plausible, so task 3 compares the two under a mapping of our own (Vip as the disinhibitory population, Sst as
   the inhibitory one). That mapping is an assumption: NEMO's later papers describe the switch's populations as
   long-range interneurons outside the areas, while Vip and Sst are local. Under it, an on/off switch does not
   describe Vip and Sst (point 3). In our own simulations with NEMO's public simulator, no ramp toward the next
   image emerged from the learning rule in the model's visual area (321 runs of one small setup of ours), though
   one could be designed. Our reading of what a model of these cells would need: graded disinhibition, a source
   of timing and, from task 2, differences between cells of one subclass that are graded with gene levels.
8. **Plasticity (task 4).** Responses change with familiarity of the images, and a homeostatic explanation can't be
   confirmed: the apparent reversion to the mean also appears between sessions without any stimulus change (weakly and
   not significantly between the two familiar OPHYS_1 sessions), so it can't be attributed to learning. Novel images
   bring Pvalb, Vip and Lamp5 responses back to or above early-training levels (5/6 mice each, not significant). The VIP omission response drops for novel images and recovers
   on the second B session, in largely the same cells. After removing activity shared with Pvalb and Lamp5, VIP–SST
   opposition is strongest while an image is on screen and strengthens with training (residual correlation q = 0.026;
   partial q = 0.07). Task 4 turns these into a
   candidate familiarity-dependent inhibition rule for NEMO (untested): a cap about 1.6–1.8 × larger for novel
   inputs, VIP opposition to SST that may roughly double with familiarity (weak evidence), and a VIP-driven widening of the active set
   when an expected input is missing. Ensembles were not analysed.

## Two cautions

- **The skipped-image response depends on how it is measured.** Tasks 1 and 2 subtract a baseline from dF/F,
  with different windows; task 3 subtracts the activity after a shown image, on events. On the same cells and
  image slots, every measure has Vip positive on familiar images (5/5 mice) and falling with new images (0/4
  mice up). Lamp5 falls too, Pvalb clearly only on dF/F, and Sst shows no fall. Elsewhere the sign depends on
  the measure, for example for Pvalb on familiar images. Sst is about −0.11 on dF/F whatever is subtracted and
  0.00 on events (p = 0.95). dF/F decays slowly, so we read the negative value as the missing image response,
  though dF/F alone cannot rule out suppression. Task 2's Sst result drops only from 24.5% to 20.8% when image-response size
  is controlled, but on dF/F it may reflect calcium kinetics; rerunning it on events would tell.
- **Six mice limit the statistics.** None of task 1's 92 across-mouse comparisons passes correction for
  multiple tests, and with this test none could (smallest possible p 0.031; corrected, 0.051 at best). Counting
  signs says more: 23 of the 56 six-mouse comparisons have the same sign in every mouse, against 1.75 expected
  if signs were random (a rough guide, since the comparisons overlap). All nine such changes with new images
  reverse in the OPHYS_6 sessions that task 1 labels extinction. Those sessions also add exposure to the new
  images, so the reversal may be returning familiarity.

## To settle before presenting

- **Vip–Chat (task 2).** *Resolved:* task 2 now calls it a lead, not a replication, using the split in point 6
  (`reconciliation/overview.md`, claim 12). The discovery mice are 788406, 790322, 800995 and 804363.
- **Outcome coding (task 2).** *Resolved:* task 2 now says neither subclass (0.014) nor genes predict hit − miss
  coding (`reconciliation/overview.md`, claims 5 and 10).
- **NEMO sentence (task 2).** *Resolved:* task 2 now says a model with one population per subclass, such as task
  4's rule, would miss within-Vip (and possibly within-Sst) differences; NEMO itself has no per-subclass rule.
- **Task-2 numbers.** *Resolved:* the full-run tables are now committed on task 2's branch (`task-2/outputs/`), and
  the numbers above follow task 2's revised write-up. On the repeat-response question: Lamp5's "six of seven
  measures" do include the repeat response, because task 2's counts table requires q < 0.05 and a positive held-out
  score but not a confidence interval above 0. Lamp5's repeat effect is small (1.4%, CI includes 0), so "near zero"
  in the text and "six of seven" in the table are both right for their criteria; task 2 has been asked to align the
  label (`reconciliation/task2_fixes.md`).
- **One skipped-image measure for the talk,** or name the measure on each slide. *Resolved by convention:* name
  the measure on each slide, as in the glossary of `reconciliation/overview.md`.
- **Session mapping.** *Still open:* task 1 has typed cells for 782149's first new-image session and for 804363's
  familiar OPHYS_1 sessions; task 3's data build does not. Aligning the first would add the second new mouse to task
  3's Chat check.

## Where things are

- Task 1: `subclass_analysis.ipynb` and `results/neuron_features.csv` (main).
- Task 2: `task-2/TASK2_FULL_RESULTS.md` and the notebook beside it (branch `thilinabalasooriya-task-2`).
- Task 3: `vip_sst/README.md`, with code in `vip_sst/code/` and tables in `vip_sst/results/`.
- Task 4: `task4_oe/README.md`, `task4_oe/inhibition_rule.md` and `task4_oe/vip_sst_summary.md` (main).
- Checks made for this draft (Chat by mouse, the three skipped-image measures, task 1's sign counts):
  `vip_sst/code/group_checks.py`, tables `vip_sst/results/group_*.csv`.
- Cross-task audit, claim statuses and one-page story: `reconciliation/overview.md`, `reconciliation/narrative.md`.
