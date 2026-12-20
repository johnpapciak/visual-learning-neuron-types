# Vip and Sst interneurons during visual learning

Charan Santhirasegaran · Allen Visual Learning dataset · December 2026

This folder answers the professor's questions about Vip and Sst interneurons. Do they differ functionally? Does
disinhibition (Vip silencing Sst) hold, so that the two are anticorrelated? How do they behave around images,
skipped images and running, and does that change with learning? And how does NEMO compare with the data? It contains this
report, the figures (`figures/`), the code that produces every number (`code/`) and the result tables (`results/`).

**Background.** Cortex contains excitatory neurons and inhibitory interneurons. The interneurons fall into a few
genetically defined classes: Pvalb, Sst, Vip and Lamp5 (plus the smaller Sncg). A textbook circuit links three of
them: Sst cells inhibit excitatory cells, and Vip cells inhibit Sst cells. So when Vip cells fire, they silence Sst
cells and release the excitatory cells from inhibition. This is *disinhibition*, and if it dominates, Vip and Sst
activity should be anticorrelated. NEMO (Papadimitriou, Vempala, Dabagia, Mitropolsky and colleagues) is a
mathematical model of the brain in which computation is carried out by *assemblies*, sets of neurons that fire
together. One of its mechanisms switches a whole brain area off and on (inhibition and disinhibition), and its
authors point to Vip cells when arguing that this switch is biologically plausible. That is why we compare the
data with it, under a mapping of our own (section 5).

## Answers in brief

- **Vip and Sst do different jobs.** Sst responds to every image, and here that response barely changes with
  training or new images. Vip tracks expectation: it learns to ramp up before each expected image and keeps rising
  when an expected image is skipped. Both Vip signals shrink on the first day of new images and recover with
  re-exposure.
- **They are not anticorrelated as populations.** Once task events and running are removed, the Vip–Sst
  correlation is about zero, Sst's weakest pairing. It becomes negative in all six mice only after also
  removing activity shared with Pvalb and Lamp5 (partial r −0.18 on events, −0.25 on dF/F). That step also pushes
  Lamp5–Sst negative, so the effect is not shown to be specific to Vip. About a third of individual Sst cells are
  anticorrelated with Vip in their residual activity (dF/F); most are opposed to Vip after removing Pvalb/Lamp5
  activity (Task 4: 149/199), but 98 of those 149 are also anti-coupled to Lamp5 (123/199 cells are anti-coupled to
  Lamp5 overall).
- **The data are at most consistent with a graded form of disinhibition.** A strict on/off form, with Sst off exactly when Vip is on, is
  ruled out. (NEMO's area switch has this form; treating Sst and Vip as its two populations is our assumption,
  section 5.) Two effects go the predicted way: in Allen Visual Behavior, new images raise Vip's response and
  cut Sst's; and before image changes the mouse detects, Sst is slightly lower (and Vip slightly higher, though not
  significantly after correction).
- **Running.** On a gray screen Vip follows running and Sst does not; once images are on, Sst follows running too.
- **NEMO.** As far as we can tell, NEMO makes no prediction about Vip or Sst in this task. It does not model
  local interneurons explicitly (their effect is the rule that only the k most excited cells of an area fire),
  and it has no general rule for when a whole area is released from inhibition: that follows from a schedule or
  wiring chosen for each model. To our knowledge its publications do not treat skipped images or the timing of
  an expected image. Every comparison here is therefore our own reading of its mechanisms. Under our mapping,
  its on/off area switch does not describe Vip and Sst (see the disinhibition point above). Vip's rise before an
  expected image resembles one use of disinhibition in the framework (after a transitive verb, a parser built in
  the Assembly Calculus releases an area "in anticipation of" the object that must follow), but that is a
  resemblance, not a prediction: such a ramp would have to be designed into a model. In our own simulations
  with NEMO's public simulator, anticipation did not emerge from the learning rule: the model's visual area
  showed no ramp toward the next image, with or without a clock input (321 runs; the largest rise, in one
  control, is 0.05 of the assembly, and 0.08 in a downstream area). One NEMO mechanism is consistent with the
  data: new-image patterns settle over the first session, as forming assemblies would. We see no replay of a
  skipped image.

## Data and methods

![Task and stages](figures/fig1_task.png)

**Figure 1.** (a) The change-detection task. One of 8 natural images flashes every 0.75 s (0.25 s image, then
0.5 s gray screen; we call one such cycle a *slot*). Now and then the image changes to another of the 8, and licking
soon after a change earns a water reward (a *hit*; no lick is a *miss*). Occasionally an expected flash is skipped
and the gray screen simply continues (a skipped image, called an omitted image or omission in tasks 1, 2
and 4). (b) The five learning stages, all imaged. Skipped images occur only in the
last three.

- **Data.** Allen Visual Learning dataset: two-photon calcium imaging in primary visual cortex (V1) of mice that
  express a fluorescent calcium indicator in inhibitory neurons only (Vgat-Cre × GCaMP8s), so every imaged cell is
  inhibitory. After imaging, each cell's type was read from the genes it expresses (HCR, a method that labels RNA in
  the tissue): Vip, Sst, Pvalb, Lamp5 or Sncg. Six mice, 65 sessions across learning.
  Typing here is stricter than in the shared table: HCR ids claimed by more than one track or ROI are dropped,
  and a label must be confident in every session. This gives 65 typed image sessions and 163 Sst cells, against 76
  and 199 in Tasks 1/4 (project count: 2,212 typed neurons).
- **Population averages.** Each result uses the mean of all cells of one type in a session. As the professor
  suggested, this matters most for Sst, since sessions have few Sst cells (median 18, against 64 Vip, 75 Pvalb
  and 53 Lamp5).
- **The mouse is the unit.** Session values are averaged within each mouse and tested across mice (one-sample
  t-test, two-sided, not corrected for multiple tests). Benjamini–Hochberg q values within each result table are
  given for claims near p = 0.05. "5/6" means five of six mice share the sign. Familiar A and the first
  B session each have five mice (one mouse's familiar sessions and another's first B session have no typed cells),
  so comparisons between those two stages have four. These gaps reflect this analysis's stricter cell mapping; Tasks 1,
  2 and 4 type both sessions.
- **Signals.** Each cell's fluorescence is given as dF/F (its change relative to baseline), which follows activity
  but rises and decays slowly. The dataset also provides *events*: dF/F deconvolved into estimated moments of firing
  (arbitrary units), which show timing much more sharply. Events are used unless noted; correlations with running
  and between cell types also use dF/F.
- **A second dataset, for novelty.** Here the new images (set B) always come after set A. To separate novelty from
  image identity, we also used a separate, earlier Allen release: the Visual Behavior Optical Physiology dataset
  ("Allen Visual Behavior"). Its 49 mice used here are different animals doing the same task. Each mouse expresses
  the indicator (GCaMP6) in one cell type only: Vip, Sst or excitatory cells. Some were trained on A first, others on
  B first.

## 1. Vip and Sst respond differently

![Traces](figures/fig2_traces.png)

**Figure 2.** Average activity of each cell type around an image (events; mean ± SEM across mice; gray bars mark
images). Solid: familiar images (5 mice); dashed: first session with new images (5 mice). (a, c) Around a shown
image, relative to the mean over the 1.5 s before it, so values below zero are below the usual level. Vip ramps up
before each expected image, while Sst responds to each image. (b, d) Activity when the image at 0 s is skipped minus
activity at the same moment when it is shown (dotted box: the skipped image). Vip keeps rising through the skip. Sst
lacks its image response and shows no excess later in the slot; it responds more strongly to the next image
(0.75 s), and its small dip before the skip is a deconvolution artifact (events are estimated partly from later
fluorescence).

![Learning](figures/fig3_learning.png)

**Figure 3.** Three measures across learning stages (events; gray: single mice, broken where a mouse lacks a
stage; colored: mean ± SEM). Brackets give the change between two stages: the direction, the mice that changed
that way, and p. Pre-image ramp: activity in the last 0.125 s before an image minus a reference window 0.25–0.375 s before it.
Image response: 0.125–0.375 s after onset minus the same reference window. Skipped-image excess: skipped minus
shown, 0.375–0.75 s after the expected onset, with no baseline subtracted.

- **Sst responds to every image, and that response barely changes.** It is positive in every mouse at every stage.
  It does not change with training (4/6 mice up, p = 0.21) or on the first day of new images (p = 0.71).
- **Vip learns a ramp before each expected image.** The ramp grows from early to late training (6/6 mice,
  p = 0.007), falls to about a quarter of that on the first day of new images (lower in 5/5, p = 0.011), and returns
  with re-exposure (5/5, p = 0.010; later B sessions pooled, the second OPHYS_4 with OPHYS_6; not tested for the second
  OPHYS_4 alone). Sst has no ramp at any stage. One check: on the first day of new images, Vip's
  larger image response is followed by a dip. The dip lowers the reference window, which would make that day's ramp
  look larger, not smaller, so it cannot explain the drop.
- **Vip keeps rising through a skipped image; Sst does not rise.** Late in a skipped image's slot, Vip is above its
  level after a shown image in every mouse at every stage (familiar images: 5/5, p < 0.001). Sst's excess is about
  zero at every stage (p ≥ 0.67). Vip's excess is smaller for new images (4/4 mice, p = 0.028) and returns with
  re-exposure (5/5, p = 0.029; q = 0.050 and 0.051; Task 4 confirms both independently: per-cell tests 6/6, population tests 5/5, q ≤ 0.026), as
  expected if it reflects a learned expectation.
- **New images raise Vip's image response** (5/5, p = 0.006). Pvalb's and Lamp5's rise too, but Sst's does not.
- **Every type responds more to a changed image than to a repeat**, in every mouse at every stage. This is not a
  Vip–Sst difference.
- **What is specific to Vip.** Pvalb and Lamp5 also ramp before images and also rise through skipped images (5/5
  mice each, familiar images); Sst is the exception. What only Vip shows is a ramp that is learned: it grows with
  training (Pvalb 3/6, Lamp5 5/6, neither significant) and is the only one that drops significantly for new images.
  Vip also has the largest skip excess.

In short, Sst carries the visual input, while Vip carries a learned expectation of when the next image will come.
That expectation resets when the images are new.

## 2. New images: novelty or image identity?

In our dataset the new images (set B) always come after set A, so a change on the first B day could come from
novelty or from the images themselves. Allen Visual Behavior trained some mice on A first and others on B first,
which separates the two. We compared each mouse's last familiar session with its first session of new images
(Vip: 5 A-first and 5 B-first mice; Sst: 6 and 4).

![Novelty](figures/fig4_novelty.png)

**Figure 4.** Change from the familiar to the new-image session in Allen Visual Behavior (events), for mice
trained on A first (B is new) and on B first (A is new). Gray dots: single mice; colored: mean ± SEM. Measures as
in Figure 3. Panel b is on events; on dF/F, Sst's drop is larger and seen in every mouse (text).

- **Vip's image response grows for new images whichever set is new** on events: 5/5 mice in each order
  (p = 0.015 and 0.016; both orders pooled 10/10, p < 0.001). In dF/F the growth is clear only when B is new (5/5, p = 0.024;
  B first 2/5, p = 0.83), so an image-set contribution cannot be excluded on that signal.
- **New images cut Sst's image response.** In dF/F it falls to 0.40 and 0.25 of its familiar size (0/6 and 0/4
  mice up; pooled p = 0.003). Events point the same way but more weakly (8/10 mice down, p = 0.040). In our
  dataset Sst moves the same way but only slightly (dF/F, 3/4 mice down, p = 0.26).
- **Vip's skipped-image excess shrinks for new images** on average (pooled p = 0.030), clearly only in the
  B-first mice (5/5, p = 0.010; A first 3/5, p = 0.39).

New images therefore push Vip up and Sst down: a graded, opposite movement of the kind disinhibition predicts.

## 3. Are Vip and Sst anticorrelated?

Disinhibition predicts that when Vip is more active than usual, Sst is less active. We tested this on the
moment-to-moment fluctuations left after removing everything the task explains. For each 0.75 s slot we subtracted
the average activity for that kind of slot (image, skip, change, lick, reward), regressed out running speed, and
correlated what was left between cell types. Correlations are averaged on the Fisher z scale, the standard
transform for comparing correlations.

![Disinhibition tests](figures/fig5_disinhibition.png)

**Figure 5.** (a) Correlation of Sst's leftover fluctuations with each other type (gray lines: single mice;
colored: mean ± SEM). (b) The Vip–Sst correlation in slots where the mouse is still versus running. (c) Each
single cell's correlation with the Vip population, pooled over its sessions (dF/F). "Anticorrelated" means
significantly below zero, with the test calibrated by pairing each cell with Vip activity from the mouse's other
sessions, where no real coupling can exist (false calls 0–6% when checked on held-out sessions). (d) Activity in the 1.5 s before image changes the mouse detected (hits) minus missed ones, in units of
each session's standard deviation (dF/F; adjusted for running, time in session, position in the trial and reward
rate).

- **Vip–Sst is about zero, not negative.** dF/F −0.04 (1/6 mice above zero), events +0.09 (5/6). It is Sst's
  weakest pairing, below Pvalb–Sst in every mouse (by 0.36 in Fisher z on dF/F, p = 0.007). Shared signals push
  every pair positive, so this ranking is the fairer comparison. Disinhibition predicts
  a clearly negative value, which we do not see.
- **Vip–Sst is lower while the mouse runs** than while it is still: dF/F −0.15 versus +0.12 (running: 1/6 mice above
  zero, p = 0.044; q = 0.073 after BH; p = 0.10 without mouse 782149; Task 4's partial measure is slightly more
  negative when stationary, n.s.); events −0.01 versus +0.23. Not significant after correction.
- **Holding Pvalb and Lamp5 fixed makes Vip–Sst negative** (partial correlation −0.25, 0/6, p = 0.010). But this
  step pushes other pairs negative too (Lamp5–Sst becomes −0.11), so it is weak evidence for direct inhibition.
- **A third of single Sst cells are anticorrelated with Vip (residual dF/F):** 60 of 163, in all six mice, against 1 of 647 Pvalb
  cells; as many (60 of 163) are positively coupled and 43 uncoupled. Each cell keeps its coupling across days (odd versus even sessions, r = 0.90). Coupling varies
  continuously, so these cells are the low end of a continuum rather than a separate class. The standard correction
  for out-of-focus light from surrounding tissue (neuropil subtraction) can itself create negative correlations, so
  their sign, unlike their low rank, is uncertain.
- **Before image changes the mouse detects, Sst is lower** (Vip's rise is not significant after correction), the
  direction disinhibition predicts:
  Sst −0.15 SD (0/6 mice above zero, p = 0.004), Vip +0.10 SD (5/6, p = 0.034, q = 0.057, not significant after correction), Vip − Sst +0.25 SD (6/6,
  p < 0.001). The effects are small.

## 4. Running

![Running](figures/fig6_running.png)

**Figure 6.** Each type's correlation with running speed (dF/F, 0.75 s bins, licks and rewards excluded), on the
gray screen before and after the task versus during ordinary image slots, in the 42–43 sessions with at least 60 s
of gray screen. Gray lines: single mice; colored: mean ± SEM. Brackets: change from gray screen to images (Fisher z).

- **On a gray screen, running drives Vip but not Sst:** Vip r = 0.33 (6/6 mice, p = 0.011), Sst r = 0.05 (2/6,
  p = 0.65). Sst is not unresponsive: it rises briefly when running starts, in every mouse.
- **With images on, Sst follows running as strongly as Vip.** Sst's correlation rises from 0.05 to 0.36 (6/6,
  p = 0.020) and Pvalb's from 0.27 to 0.52; Vip's barely changes (0.33 to 0.37). This matches Dipoppa et al.
  (2018), where large visual stimuli make running drive Sst.
- **No anticorrelation even on the gray screen,** where disinhibition should be clearest: after removing running,
  Vip–Sst is −0.01 (3/6 mice above zero), while Vip correlates strongly with Pvalb (+0.66) and Lamp5 (+0.77).
- Events give the same picture.

## 5. NEMO

NEMO is a mathematical model of the brain. It was set out in Papadimitriou, Vempala, Mitropolsky, Collins & Maass
(PNAS 2020) together with the Assembly Calculus, a set of operations and control commands built on it. The name
NEMO comes from later papers, which cite PNAS 2020 for the model; one calls the Assembly Calculus a model "very
closely related to" it (arXiv:2306.03812). A brain area is a set of n excitatory neurons, each pair connected at
random with probability p. Time runs in discrete steps, and in each step only the k neurons with the highest
input fire (the "k-cap"). A synapse is strengthened by a factor 1 + β each time its target neuron fires one step
after its source, and each neuron's incoming weights are renormalized on a slower time scale (homeostasis). A
repeated input then forms an *assembly*: a stable set of about k neurons that fires again whenever that input
returns.

Inhibition enters NEMO in two ways, and the difference decides what can be compared with our data:

- **Local inhibition is the k-cap.** In NEMO, "local inhibitory neurons are not modeled explicitly; their effect
  is captured by the k-cap operation" (Mitropolsky & Papadimitriou, arXiv:2306.15364). Interneurons that only
  keep the activity of their own area in check therefore have no explicit counterpart in the model.
- **Whole areas can be switched off and on.** In PNAS 2020 an area is inhibited by default; a command,
  *disinhibit*, opens it for a limited period, and a second command, *inhibit*, ends that period. PNAS counts
  these among the control operations that "lack in such justification" (the simulations, proofs and experimental
  results that back the assembly operations) "and were added for the purpose of rendering the Assembly Calculus
  a programmable computational system", and adds that replacing them with more biologically plausible ones
  "would be very interesting". Later papers do that with circuits. In Dabagia, Papadimitriou & Vempala
  (arXiv:2306.03812) an area is silenced by a population of inhibitory neurons, which is in turn suppressed by
  disinhibitory neurons "which receive input from other brain areas". Such long-range interneurons are
  "distinct populations of inhibitory neurons, extrinsic to the brain areas", which certain areas excite and
  which inhibit certain areas or other such populations (Mitropolsky & Papadimitriou, arXiv:2306.15364).
  Mitropolsky & Papadimitriou (arXiv:2507.11788) instead place sets of areas "in mutual inhibition", so that
  only the area with the most input fires.
- **The switch is where Vip comes in.** PNAS 2020 says the plausibility of inhibit and disinhibit "is argued in
  ref. 26 in terms of vasoactive intestinal peptide cells" (Vip cells). The published version of that reference
  (Müller, Papadimitriou, Maass & Legenstein, eNeuro 2020) says a "special type of inhibitory neuron (VIP cells)
  has been identified as a likely candidate for triggering disinhibition, since VIP cells target primarily
  other types of inhibitory neurons (PV+ and SOM+ cells) that inhibit pyramidal cells". SOM is Sst, PV is Pvalb,
  and pyramidal cells are excitatory cells. Other papers in this line of work name other candidates for the switch: the brain's
  neuromodulatory systems, called "plausible candidates to implement these mechanisms" (arXiv:2110.03171), and
  long-range interneurons or "the brain's more global rhythms" (arXiv:2406.07715).
- **What triggers the switch is specified for each model.** NEMO's website lists the "inhibition schedule of
  brain areas" among "the choices available to the designer" and says area inhibition is generally taken to be
  periodic, "meant to abstract the brain's rhythmic activity"; the paper on statistical learning
  (arXiv:2406.07715) notes that such inhibition "does not depend on the state of the model". With long-range
  interneurons or mutual inhibition, the timing follows instead from the wiring between areas, which is part of
  each model's design. The parser built in the Assembly Calculus even releases an area ahead of an expected
  input: after a transitive verb, its rules include "the disinhibition of Obj in anticipation of an obligatory
  object" (Obj is the area that will hold the sentence's object; Mitropolsky, Collins & Papadimitriou,
  arXiv:2108.02189). The trigger there is the preceding word.

So NEMO has no general rule for when an area is released, and therefore none for when Vip cells should fire.
Anticipatory disinhibition as such fits the framework, as the parser shows, and Vip's rise before an expected
image resembles it. But that is a resemblance, not a prediction: for this task someone would have to choose the
circuit, and to our knowledge no NEMO publication does, or treats skipped stimuli or the timing of an expected
stimulus. (NEMO does model learning *which* stimulus tends to come next: it learns the statistics of stimulus
sequences and then samples a next state from them, arXiv:2406.07715. The timing there is an inhibition schedule
assumed by the modelers. An earlier operation by two of NEMO's authors, PJOIN ("predictive join",
arXiv:1412.7955), does predict a missing part of a pattern: when only one of two joined items fires, "the
structure will predict" the other and "initiate a sequence of downstream events whose purpose is to check this
prediction". It is defined in Valiant's neuroidal model, not in NEMO, and does not concern when a stimulus is
due.) NEMO is also "intended to capture cognitive phenomena in the association cortex" (PNAS 2020), that is,
cortex beyond the primary sensory and motor areas, and its stimuli come from designated input areas whose
activity can be set from outside. Treating primary visual cortex as a NEMO area, rather than as its input, is
therefore our choice too.

None of the comparisons below is a published NEMO prediction. Each asks what NEMO's mechanisms would mean for
this task, and that reading is ours. For the area switch we need a mapping. We take Vip as the disinhibitory
population because that is the cell type the cited argument names. Taking Sst as the inhibitory one is our
choice: the argument names PV+ and SOM+ cells together, and Pvalb would fare no better, since Vip and Pvalb are
strongly positively correlated on the gray screen (section 4). The mapping is an assumption in any case: the
later papers describe the switch's populations as long-range interneurons "extrinsic to the brain areas", driven
by one area and acting on another, while Vip and Sst cells are local interneurons, acting within V1. The
excitatory-cell result comes from Allen Visual Behavior, since our dataset images only inhibitory cells.

| NEMO mechanism | What it would mean in this task (our reading) | What we found |
|---|---|---|
| A whole area is switched off by an inhibitory population and on by a disinhibitory one | Under our mapping: Sst silent whenever Vip fires, and whenever the area's excitatory cells fire | Not what the data show: the Vip–Sst correlation is about zero and Sst responds to every image (sections 1, 3). Vip and Sst do move oppositely, but in a graded way (section 2) that an on/off switch does not describe. An Sst response to every image is what cells providing local inhibition would show, and NEMO folds that inhibition into the k-cap (our interpretation; our dataset has no excitatory cells to test it) |
| Assemblies form with repeated input | Patterns for new images stabilize as the images repeat | Yes, qualitatively: within the first session, new images' patterns grow more like the next day's, by 0.20 more than already-seen images' (5/5 mice, p = 0.008). The pace differs: PNAS 2020 has an assembly forming in about 10 steps with typical parameters (β = 0.1; more slowly at lower β), about 0.2 s if a step is 20 ms as later papers suggest, and conjectures that the human brain can form and modify assemblies at 4 Hz, whereas in the data the patterns settle over a few hundred presentations of 0.25 s each. These are also inhibitory cells, while NEMO's assemblies are excitatory |
| A memorized sequence replays from a cue | Our extrapolation only: a skipped image's pattern might reappear when it was due. NEMO's sequence memory is formed from a different input at each step, so we would not expect one to form across a constant gray gap | No replay: decoding of the expected image does not rise (0/6 mice, p = 0.004) |
| k neurons fire per time step | Not testable here: the data count cells active at any time in a 0.5 s window, which spans many model steps (about 20 ms each, the duration NEMO's authors suggest), and an assembly that has not yet settled fires different neurons on different steps | 1.5-fold more excitatory cells respond to new images (24/29 mice) |
| Timing of disinhibition | Follows from a schedule or wiring chosen for each model, so NEMO by itself does not predict Vip's ramp. Our question instead: can a ramp emerge from NEMO's learning rule? | Not in our simulations with its public simulator, with or without a clock input (below; Figure 7d) |

![NEMO](figures/fig7_nemo.png)

**Figure 7.** (a) Excitatory cells active per image flash, new-image session over familiar session (Allen Visual
Behavior; gray dots: single mice; colored: geometric mean ± SEM of the log ratios). Cells are counted over a 0.5 s window, so this is not a
test of NEMO's per-step cap (text). (b) Decoding of the
expected image around a skipped image (dashed) versus a shown one (solid): a classifier trained on the cells'
responses to shown images, applied in 0.125 s bins (accuracy above chance), on familiar
images (familiar A and later B sessions; events; 6 mice; shaded: when the image is due). The first peak is the
previous image. (c) How similar each image's response pattern is to its pattern on the next day, against how often
the image had been shown: in the first session with new images (solid, 5 mice) and in a later session whose images
were already familiar (dashed, 6 mice). (d) Top: Vip in the data over one image cycle (events, familiar images, 5
mice; mean ± SEM; aligned so the previous image starts at 0). Bottom: our NEMO simulations of the same cycle. Each line is the share of the next
image's assembly that is active in the model's visual area at each step, before a repeated image (so it is high
during the image itself); one line per simulated condition (mean of 3 seeds): the area without a clock, and with
each clock as a second input at full or reduced strength. Dark: the 6 conditions in which each image keeps its
own stable assembly. Faint: the other 50, in which the images' assemblies overlap or merge (with a clock, or with
no inhibition at all) or the patterns do not repeat; in most of them part of the pattern stays active through
the gap. No line rises toward the next image. Not drawn: schedules that silence the area between images, runs
with the clock sent only downstream (the visual area then behaves as it does without a clock), and the controls
described in the text. Gray bars mark images.

- **No replay at skipped images.** When an expected image is skipped, decoding of that image does not rise when it
  was due (0/6 mice, p = 0.004). The test would have detected the image returning at about 30% of its real
  response. These are inhibitory cells, which may not mirror excitatory activity.
- **New-image patterns settle.** Within the first session with new images, each image's pattern becomes steadily
  more like its pattern the next day (+0.19, 5/5 mice), more than in a session whose images are already familiar
  (difference +0.20, 5/5, p = 0.008), as forming assemblies would.
- **More excitatory cells respond to new images,** about 1.5-fold whichever image set is new (24 of 29 mice; ×1.74
  when B is new, ×1.34 when A is new). As explained above, this does not test NEMO's cap.
- **Timing: no Vip-like ramp emerges in our NEMO simulations.** Because NEMO has no general rule for when an
  area is released, a Vip-like ramp would have to be designed: for example, disinhibitory neurons driven by a
  clock. That would be a modeling choice, not a prediction. The parts exist: clocks built from NEMO's sequence
  memory and from the simulator's finite-state machine keep time through the gap (below), and two of them,
  which run as a rhythm, keep it through skipped images too, so a population driven by them could keep firing
  when an image is skipped, as Vip does. We did not build that design. We tested a different question: can
  anticipation emerge from NEMO's own learning rule, in the excitatory assemblies of the visual area?
  - **Setup.** We used NEMO's public simulator (github.com/mdabagia/nemo, by Max Dabagia), imported unchanged,
    with the parameters of its sequence-memory demo (n = 1000, k = 30, p = 0.4, β = 0.1; far smaller than the
    simulations of PNAS 2020, typically n = 10⁶ to 10⁷ with p = 0.001). The mapping of the task onto the model
    is ours: one visual area that receives each image and the gray screen as distinct inputs, and a downstream
    area that reads it; 37 steps per 0.75 s slot, about 20 ms each, the duration NEMO's authors suggest for a
    step ("think of each step as 20 ms", arXiv:2108.02189; "approximately 50 Hz", arXiv:2306.15364); weights
    renormalized once per slot; and five schedules for when the area is inhibited (a sixth, a reset only at
    image offset, in two controls). A reset is an instant of inhibition that clears the area's activity.
    Because the k-cap fixes how many cells fire, an area's total activity cannot ramp. What can change before
    an image is which cells fire, so as the Vip-like signal we took the share of the next image's assembly that
    is already active (1 when all of it is). "Ramp" below is that share in the last 0.12 s of the gap minus
    its mid-gap value.
  - **Check.** NEMO's sequence memory works in this setup: it memorizes a chain of 25 distinct inputs and replays
    it to the end from a cue of the first (overlap with the last element 0.98–0.99 on average after 6–10
    presentations, and 0.99 with 80% of the cue replaced; lowest single run 0.93).
  - **Visual area alone (30 runs).** A constant gray screen is one repeated input, and NEMO's sequence memory is
    formed from a different input at each step. What the area does depends on the inhibition schedule. Never
    inhibited, it locks onto a single pattern for every image and the gray screen. Reset at every change of input
    (our main schedule), it forms a separate assembly for each image and a gray pattern that is in place from the
    first step of the gap (fixed without input noise; with 20% input noise, 6 of an input's 30 cells replaced at
    random at every step, it jitters from step to step). Reset
    only when an image is due, its activity keeps changing and does not repeat from one presentation to the
    next. Under the two schedules that close the area between images, it is silent in the gap by construction.
    None shows a ramp (values between −0.002 and 0.000).
  - **With a clock (228 runs).** We then gave the area a second input that marks time through the gap, in nine
    versions plus an empty control: four external inputs that change at every step, like time cells (cells that
    fire at successive moments of a delay); three in
    which NEMO's sequence memory, trained on such an input and cued at each image offset, replays it; and two in
    which the simulator's finite-state machine, taught its transitions, counts the gray steps. Four of these
    five NEMO-built clocks keep time: on average their active cells match the expected step's at 0.99–1.00, and
    at 0.94–0.99 with 20% input noise (no single run below 0.91). In the fifth, a loop of slowly drifting
    states, all states merged into one. No run shows a ramp: the values lie between −0.02 and +0.01 in the
    visual area and between −0.03 and +0.01 downstream, also when the clock is sent only downstream. Two regimes
    appear instead. A clock that starts about as strong as the image input is the same whichever image is on, and
    the images'
    assemblies come to overlap or merge (mean overlap between two images' assemblies 0.65, against 0.01 without
    a clock). In 84 of these 120 runs (all 54 without a reset at image offset, 30 of 66 under the main
    schedule), more than a tenth of the next image's assembly is still active at the end of the gap, at the
    same level as in mid-gap. With the clock's weights scaled down 3- or 10-fold (eight conditions), the
    assemblies stay separate in four. There the gap activity is a fixed gray pattern that does not follow the
    clock (the gap step cannot be decoded from it), and the next image's assembly is absent throughout the gap
    (share below 0.01). A larger pool of clock cells (two more conditions) left the overlap at 0.65–0.66.
  - **Why (our analysis).** NEMO strengthens a synapse when its target fires one step after its source, so each
    clock state becomes tied to whatever the area fired right after it. Under the main schedule without noise,
    late-gap clock states are followed by the gap's own pattern, and an image's assembly first fires with the
    clock state present at image onset. The learned weights agree (means of three runs): for three of the four
    external clocks, the cells of the last gap step's state carry 0.000–0.0003 of the clock weight onto an
    image-assembly neuron (0.03 before learning, a state being 30 of the 1000 clock cells), and those of the
    onset state 0.22–0.77. With the fourth clock, the merged pattern stays active through the gap, and late-gap states
    are tied to it as well in two of the three runs (0.18 on average, against 0.43 for the onset state). With
    input noise or without a reset at image offset, the late-gap states of the two drifting clocks also gain
    weight (0.11–0.44 on average), while those of the two clocks with distinct states gain little or nothing
    (0.0003–0.09). None of these conditions shows a ramp. In these runs a clock state called up what had
    followed it during learning, at the step where it occurred, and nothing moved a pattern to an earlier step.
    Overlap between successive clock states could in principle do that; with the drifting clocks it gave a flat
    level, not a ramp.
  - **Controls (63 runs).** Without a reset at image onset (27 runs), all images merge into one pattern. With
    the area open only when an image is due (15 runs), it is silent in the gap by construction. Without the
    gray-screen input (21 runs), only the clock and the area's own connections drive the gap, and the largest
    ramps of all 321 runs occur there, with NEMO's memorized sequence as the clock: about a third of the image's
    assembly (0.13 to 0.57 in the three runs) is active again within 0.1 s after the image ends and then
    drifts up only slightly, by +0.02 from mid-gap to the end of the gap in the visual area and +0.03 downstream
    on average, and by +0.05 and +0.08 in one run. Vip, by contrast, climbs from its trough at the end of the
    image to its peak just before the next one (Figure 7d). We draw no conclusion about skipped images from the
    simulations: whether the expected image's assembly counted as returning depended on how it was scored.

## Caveats

- **Few mice.** Comparisons use 4–6 mice and many tests are uncorrected, so a single p-value near 0.05 is weak
  evidence. With 4–5 mice, even a sign shared by every mouse cannot reach p < 0.05 on its own (exact sign test:
  0.125 for 4/4, 0.0625 for 5/5), so the p-values rest on the t-test's assumptions.
- **Population averages hide spread.** Single Sst cells vary widely (section 3).
- **Signals.** dF/F is slow. Events are sharper, but the deconvolution uses later fluorescence, so activity leaks
  slightly backward in time. That is why the skipped-image measure compares raw levels instead of subtracting a
  baseline taken just before the skip. On dF/F that measure is dominated by the decay of the shown image's response,
  so it is reported on events only.
- **Image order.** Here the new images always come after A. Allen Visual Behavior separates novelty from image
  identity, but its two training orders are different cohorts (and, for the excitatory mice, partly different
  indicators).
- **NEMO simulations.** They test whether a ramp emerges by learning in one small setup of our own design (n =
  1000, the sequence demo's parameters, 321 runs). They do not show that NEMO cannot produce a ramp. Timing can
  be designed: our counters keep time through the gap and could drive a disinhibitory population at a chosen
  step; the Turing-machine tape construction of arXiv:2306.03812 (which NEMO's website says is "not intended as
  a serious hypothesis about how cognition is implemented in the brain") assumes interneurons that release one
  area for T steps after another has fired T times; and its authors show that NEMO with long-range interneurons
  is Turing complete. We did not build such a design, and we did not simulate two published NEMO mechanisms
  that bear on expectation: disinhibition of the visual area driven by other areas' activity, and the
  statistical-learning circuit, in which the assembly of a next state fires, chosen at random according to the
  learned transition weights. The simulator's finite-state machine also makes one transition per time step,
  where the published construction alternates two areas through interneurons and takes two.
- **Later B sessions** include two or three per mouse in which the mice almost stop licking. Pooling the second
  OPHYS_4 with OPHYS_6 does not hide a difference for the Vip skipped-image response or Vip–Sst opposition: recovery
  is already present on the second OPHYS_4 session (Task 4; `crosscheck_vip_sst/comparison.md` §3.2).

## Reproducing the results

Everything runs in the team's conda environment (`environment.yml` at the repo root); the data build also needs
the AWS command-line tool (no account). Run from the repo root:

```bash
python vip_sst/code/build_data.py all --workers 8   # download and build the tables (about 10 GB kept; see its docstring)
python vip_sst/code/responses.py                    # Figures 2-3
python vip_sst/code/visual_behavior.py              # Figures 4 and 7a (downloads part of Allen Visual Behavior)
python vip_sst/code/coupling.py                     # Figure 5a-c
python vip_sst/code/behavior.py                     # Figure 5d
python vip_sst/code/running.py                      # Figure 6
python vip_sst/code/patterns.py                     # Figure 7b-c
python vip_sst/code/nemo.py                         # Figure 7d (needs NEMO's code; see its docstring; about 2 h)
python vip_sst/code/figures.py                      # all figures, from results/
python vip_sst/code/group_checks.py                 # group checks: results/group_{chat,omission_measures,sign_tests}.csv
```

| File | What it does |
|---|---|
| `code/common.py` | Paths, stage names, slot selection and the across-mouse test shared by every script |
| `code/build_data.py` | Downloads the dataset, types the cells of all six mice and builds the per-slot tables |
| `code/responses.py` | Population traces around shown, skipped and changed images; ramp, image response, skip excess |
| `code/visual_behavior.py` | The same measures, new versus familiar images, in Allen Visual Behavior; excitatory active fraction |
| `code/coupling.py` | Leftover-fluctuation correlations between types; single Sst and Pvalb cells' coupling with Vip |
| `code/behavior.py` | Activity before detected versus missed image changes |
| `code/running.py` | Correlation with running speed on the gray screen and during the task |
| `code/patterns.py` | Recall of skipped images and settling of new-image patterns (single-cell patterns) |
| `code/nemo.py` | NEMO simulations of the task with its public code, with and without a clock input |
| `code/figures.py` | All figures, from the tables in `results/` |
| `code/group_checks.py` | Checks for the group report, written to `results/`: `group_chat.csv` (the Vip–Chat link in the four mice it was found in and in the one new mouse the data can test), `group_omission_measures.csv` (the group's three skipped-image measures on the same slots and cells) and `group_sign_tests.csv` (recount of task 1's across-mouse tests; reads `results/neuron_features.csv` at the repo root) |

Data locations can be changed with environment variables: `VL_DERIVED` (built tables, default
`allen_visual_learning_data/derived`), `VB_DATA` (Allen Visual Behavior, default
`allen_visual_learning_data/visual_behavior`) and `NEMO_EXTERNAL` (NEMO's code, default `../external`). The scripts warn
if the tables they find hold fewer than six mice.
