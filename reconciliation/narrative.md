# Inhibitory cell types during visual learning: the project story

*Allen Institute Visual Learning dataset: two-photon imaging of 2,212 molecularly typed inhibitory neurons (775 Pvalb,
699 Vip, 539 Lamp5, 199 Sst) in mouse V1, tracked across 76 image sessions in 6 mice during an image-change detection
task. Stages: training on image set A, familiar A (OPHYS_1), novel set B (first OPHYS_4), B second exposure (second
OPHYS_4), B repeated with reward largely absent (OPHYS_6).*

**1. Subclass predicts how a neuron responds to the image schedule, much less to the mouse's choice (Task 1).**
* Within every mouse, subclass separates responses to repeated images and to omitted images strongly (median
  rank effect 0.45 and 0.31). It separates image changes, running (0.05–0.08) and hits versus misses (0.01) weakly.
* The clearest contrast holds in all six mice: Sst responds more than Vip to a repeated image, and Vip more than Sst
  to an omitted one. The Sst side reflects its missing image response, not suppression (point 3).
* Changes of a subclass across learning are consistent in sign in many comparisons, but with six mice none passes
  correction.

**2. Within a subclass, genes add a modest amount beyond the label (Task 2).**
* Cell-to-cell differences are reliable across days.
* A 14–16-gene panel predicts about 5–25 % of them, including in mice left out of the fit:
  * Lamp5 change responses: 15 %;
  * Vip omitted-image responses: 13 % after controlling each cell's image-response size;
  * Sst cells' dF/F after an omitted image: 21 % after the same control. Sst has no detectable omission response on events,
    so this may reflect calcium-signal kinetics rather than omission coding.
* About half of each Pvalb effect is explained by cortical depth.
* Hit-versus-miss coding is barely separated by subclass (0.01) and not predicted by genes on familiar images (< 5 %
  for Pvalb, Vip and Lamp5, an effect size the design could detect; the bound for Sst is ≈ 20 %). In the novel session
  Lamp5 shows a small gene effect (2.7 %), still under 5 %.
* A link between Chat and the familiarization of Vip omission responses is a lead for future work, not a replicated
  finding.

**3. VIP carries a learned expectation; SST carries the stimulus (Task 3; the omitted-image results confirmed by
Task 4).**
* SST responds to every image and has no detectable response when an expected image is omitted (a small suppression
  can't be ruled out on events).
* VIP learns to ramp up before each expected image and rises when an expected image is omitted (+48 % to +100 %,
  6/6 mice).
* Both VIP signals shrink for novel images. The omitted-image response returns on the second B session, before the
  low-engagement OPHYS_6 sessions; the ramp returns in later B sessions (second OPHYS_4 and OPHYS_6 pooled).
* Novel images raise Vip and Lamp5 (and, less reliably, Pvalb) image responses; SST's does not jump. In a separate
  Allen dataset with both training orders, novelty itself, not image identity, raises Vip responses (on events in
  both orders; on dF/F only when B is new, so an image-set contribution can't be excluded on that signal) and lowers
  Sst responses (clearly on dF/F, more weakly on events).
* VIP and SST are **not anticorrelated**: their raw and task-residual correlation is about 0 to +0.09, Sst's weakest
  pairing. After removing activity shared with Pvalb and Lamp5, they are opposed in all six mice (partial r −0.12 to
  −0.25). The same step also pushes Lamp5–Sst negative, so the opposition is not shown to be specific to VIP.
* The data are at most consistent with a graded form of VIP-mediated disinhibition; an on/off switch is ruled out.
  Before changes the mouse detects, Sst is slightly lower.
* Running drives Vip but not Sst on a grey screen; with images on, Sst follows running too.

**4. Inhibitory plasticity is familiarity-dependent; a homeostatic rule is not established (Task 4).**
* Familiarity lowers Pvalb, Vip and Lamp5 responses (same sign in 5–6 of 6 mice; not significant after correction in
  Task 4 alone, while Task 3's drop on re-exposure is significant, q = 0.02).
  Novel images bring them back to or above early-training levels (5/6 mice per subclass, not significant), consistent
  with a decrease specific to the trained images. Stimulus history significantly predicts how Vip and Lamp5 cells
  change, though not significantly better than a cell's starting level.
* An apparent homeostatic reversion to the mean also appears between sessions with no stimulus change (only weakly,
  and not significantly, between the two familiar OPHYS_1 sessions), so it can't be attributed to learning.
* The VIP omission response is carried by a stable set of cells, which novelty turns down and familiarity turns back
  up.
* VIP–SST opposition is strongest while an image is on screen and weakens for novel images in quiet periods. It is
  also slightly stronger when the mouse is disengaged than engaged (6/6, q = 0.020), the opposite of a simple "VIP
  gates SST during engagement" account.
* The VIP–SST correlation falls with training: the residual correlation drops from slightly positive to about zero
  (6/6, q = 0.026), and the partial correlation becomes more negative, though not significantly (q = 0.071).
* These measurements set a **candidate inhibition rule for the NEMO assembly model**, replacing its fixed top-k cap:
  * an effective cap about 1.6–1.8 × larger for novel inputs that shrinks with exposure (1.6× lower bound from Pvalb's
    +62 %, moderate; ≈ 1.8× from Vip and Lamp5, +78–83 %; ≈ 1.4–1.5× on stationary trials only);
  * VIP opposition to SST that may roughly double with familiarity (weak evidence);
  * a VIP-driven widening of the active set when an expected input is missing.
* The rule is a proposal with testable predictions, not a simulated result. NEMO itself makes no Vip or Sst
  prediction, and in 321 simulations its learning rule did not produce a VIP-like anticipatory ramp.

**Limitations everyone should state**
* **Correlational, mostly population-level.** There was no manipulation. "Opposition" and "coupling" are statistical,
  not synaptic.
* **Few animals.** 5–6 mice per test; the mouse is the statistical unit. With six mice, an all-same-sign result is
  p = 0.031 at best, and several consistent effects do not survive correction.
* **Measures differ.** dF/F with a pre-image baseline (Tasks 1–2) versus deconvolved events (Tasks 3–4). Deconvolved
  events leak backward in time, and dF/F decays slowly. Name the measure on every slide; Sst "omission" values on
  dF/F mostly reflect its missing image response.
* **Order confound.** Familiar versus novel is confounded with session order in this dataset; OPHYS_6 adds both
  exposure and reward removal.
* **Only inhibitory neurons were imaged.** Excitatory and assembly effects are inferred, or come from a separate
  dataset. Ensembles were not analysed and are future work.
* **Small Sst samples.** 13–35 Sst cells per session, and 1–6 in mouse 782149. Results are reported with and without
  that mouse.

**Withdrawn, not supported or inconclusive after cross-checks; do not present as findings:** an SST dip below baseline
during omitted images; "VIP leads SST"; a homeostatic learning rule (inconclusive); a replicated Vip–Chat link.
