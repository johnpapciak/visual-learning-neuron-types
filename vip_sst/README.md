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
together. It switches whole brain areas on and off with inhibitory and disinhibitory populations, and its authors
cite Vip cells as a plausible basis for disinhibition, so the data can be compared with it (section 5).

## Answers in brief

- **Vip and Sst do different jobs.** Sst responds to every image, and here that response barely changes with
  training or new images. Vip tracks expectation: it learns to ramp up before each expected image and keeps rising
  when an expected image is skipped. Both Vip signals shrink on the first day of new images and recover with
  re-exposure.
- **They are not anticorrelated as populations.** Once task events and running are removed, the Vip–Sst
  correlation is about zero. That is Sst's weakest pairing, but it is not negative. About a third of individual
  Sst cells are much less coupled to Vip than the rest.
- **Disinhibition holds only in a graded form.** A strict on/off form, with Sst off exactly when Vip is on, is
  ruled out (this is what NEMO's area switch would give if Sst were its inhibitory population and Vip its
  disinhibitory one). Two effects go the predicted way, both small: in Allen Visual Behavior, new images raise Vip's response and cut Sst's; and
  before image changes the mouse detects, Sst is lower and Vip higher.
- **Running.** On a gray screen Vip follows running and Sst does not; once images are on, Sst follows running too.
- **NEMO.** To our knowledge its published work does not address skipped images, expectation timing or novelty,
  so we asked what its mechanisms imply here. Simulated on the task with its public simulator, NEMO does not anticipate the next image the
  way Vip does, even when given a clock: a constant gray screen gives its sequence memory nothing to chain.
  New-image patterns settle over the first session, as forming assemblies would. We see no replay of a skipped
  image.

## Data and methods

![Task and stages](figures/fig1_task.png)

**Figure 1.** (a) The change-detection task. One of 8 natural images flashes every 0.75 s (0.25 s image, then
0.5 s gray screen; we call one such cycle a *slot*). Now and then the image changes to another of the 8, and licking
soon after a change earns a water reward (a *hit*; no lick is a *miss*). Occasionally an expected flash is skipped
and the gray screen simply continues. (b) The five learning stages, all imaged. Skipped images occur only in the
last three.

- **Data.** Allen Visual Learning dataset: two-photon calcium imaging in primary visual cortex (V1) of mice that
  express a fluorescent calcium indicator in inhibitory neurons only (Vgat-Cre × GCaMP8s), so every imaged cell is
  inhibitory. After imaging, each cell's type was read from the genes it expresses (HCR, a method that labels RNA in
  the tissue): Vip, Sst, Pvalb, Lamp5 or Sncg. Six mice, 65 sessions across learning.
- **Population averages.** Each result uses the mean of all cells of one type in a session. As the professor
  suggested, this matters most for Sst, since sessions have few Sst cells (median 18, against 64 Vip, 75 Pvalb
  and 53 Lamp5).
- **The mouse is the unit.** Session values are averaged within each mouse and tested across mice (one-sample
  t-test, two-sided, not corrected for multiple tests). "5/6" means five of six mice share the sign. Familiar A and the first
  B session each have five mice (one mouse's familiar sessions and another's first B session have no typed cells),
  so comparisons between those two stages have four.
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
  with re-exposure (5/5, p = 0.010). Sst has no ramp at any stage. One check: on the first day of new images, Vip's
  larger image response is followed by a dip. The dip lowers the reference window, which would make that day's ramp
  look larger, not smaller, so it cannot explain the drop.
- **Vip keeps rising through a skipped image; Sst does not rise.** Late in a skipped image's slot, Vip is above its
  level after a shown image in every mouse at every stage (familiar images: 5/5, p < 0.001). Sst's excess is about
  zero at every stage (p ≥ 0.67). Vip's excess is smaller for new images (4/4 mice, p = 0.028) and returns with
  re-exposure (5/5, p = 0.029), as expected if it reflects a learned expectation.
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
  zero, p = 0.044); events −0.01 versus +0.23.
- **Holding Pvalb and Lamp5 fixed makes Vip–Sst negative** (partial correlation −0.25, 0/6, p = 0.010). But this
  step pushes other pairs negative too (Lamp5–Sst becomes −0.11), so it is weak evidence for direct inhibition.
- **A third of single Sst cells are anticorrelated with Vip:** 60 of 163, in all six mice, against 1 of 647 Pvalb
  cells. Each cell keeps its coupling across days (odd versus even sessions, r = 0.90). Coupling varies
  continuously, so these cells are the low end of a continuum rather than a separate class. The standard correction
  for out-of-focus light from surrounding tissue (neuropil subtraction) can itself create negative correlations, so
  their sign, unlike their low rank, is uncertain.
- **Before image changes the mouse detects, Sst is lower and Vip higher**, the direction disinhibition predicts:
  Sst −0.15 SD (0/6 mice above zero, p = 0.004), Vip +0.10 SD (5/6, p = 0.034), Vip − Sst +0.25 SD (6/6,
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

NEMO is a mathematical model of the brain. A brain area is a set of n excitatory neurons with random connections.
In each discrete time step only the k neurons with the highest input fire; this "k-cap" stands for local
inhibition. A synapse is strengthened by a factor 1 + β each time its target neuron fires one step after its source,
and each neuron's incoming weights are renormalized after each round of training (homeostasis). Repeated input then
forms an assembly, a stable set of k neurons that fires in response to that input. Whole areas are switched off by
an inhibitory population and on by a disinhibitory population that suppresses it; the authors cite Vip cells as a
plausible basis for disinhibition (PNAS 2020, citing Müller et al.).

To our knowledge, NEMO's published work does not address skipped stimuli, expectation timing or novelty, so none of
the comparisons below is a published NEMO prediction. Each asks what NEMO's mechanisms would mean for this task. For
the area switch this needs a mapping, which is ours: Sst as NEMO's inhibitory population and Vip as its
disinhibitory one. In NEMO these populations are long-range interneurons outside the areas, so this mapping is an
assumption. The excitatory-cell result comes from Allen Visual Behavior, since our dataset images only inhibitory
cells.

| NEMO mechanism | What it would mean in this task (our reading) | What we found |
|---|---|---|
| Areas switched on and off by inhibition and disinhibition | Under our mapping, Sst off exactly when Vip is on, and silent while the area is active | Vip–Sst correlation about zero; Sst responds to every image (sections 1, 3). Vip and Sst do move oppositely, but in a graded way (section 2) that a binary switch does not describe |
| Assemblies form with repeated input | Patterns for new images stabilize as the images repeat | Yes: within the first session, new images' patterns grow more like the next day's, by 0.20 more than already-seen images' (5/5 mice, p = 0.008). How fast this should happen depends on the plasticity rate β |
| A memorized sequence replays from a cue | Our extrapolation only: a skipped image's pattern might reappear when it was due. NEMO's sequences need a different input at each step, so we would not expect it across a constant gray gap | No replay: decoding of the expected image does not rise (0/6 mice, p = 0.004) |
| k neurons fire per time step | Not testable here: the data count cells active at any time in a 0.5 s window, which spans many model steps (20 ms each in our simulation), and an assembly that has not yet settled fires different neurons on different steps | 1.5-fold more excitatory cells respond to new images (24/29 mice) |
| Timing | Can NEMO produce Vip's ramp before each expected image? | Not in our simulations with its public simulator, even with a clock (below; Figure 7d) |

![NEMO](figures/fig7_nemo.png)

**Figure 7.** (a) Excitatory cells active per image flash, new-image session over familiar session (Allen Visual
Behavior; gray dots: single mice; colored: mean ± SEM). Cells are counted over a 0.5 s window, so this is not a
test of NEMO's per-step cap (text). (b) Decoding of the
expected image around a skipped image (dashed) versus a shown one (solid): a classifier trained on the cells'
responses to shown images, applied in 0.125 s bins (accuracy above chance), on familiar
images (familiar A and later B sessions; events; 6 mice; shaded: when the image is due). The first peak is the
previous image. (c) How similar each image's response pattern is to its pattern on the next day, against how often
the image had been shown: in the first session with new images (solid, 5 mice) and in a later session whose images
were already familiar (dashed, 6 mice). (d) Top: Vip in the data over one image cycle (events, familiar images, 5 mice; mean ± SEM; aligned so the
previous image starts at 0). Bottom: in NEMO, the share of the next image's assembly already active in the visual
area at each step, before a repeated image; one gray line per model condition (mean of 3 seeds). Conditions that
send the clock only downstream, and schedules that silence the area during the gap, are left out. No line rises
toward the next image. Gray bars mark images.

- **No replay at skipped images.** When an expected image is skipped, decoding of that image does not rise when it
  was due (0/6 mice, p = 0.004). The test would have detected the image returning at about 30% of its real
  response. These are inhibitory cells, which may not mirror excitatory activity.
- **New-image patterns settle.** Within the first session with new images, each image's pattern becomes steadily
  more like its pattern the next day (+0.19, 5/5 mice), more than in a session whose images are already familiar
  (difference +0.20, 5/5, p = 0.008), as forming assemblies would.
- **More excitatory cells respond to new images,** about 1.5-fold whichever image set is new (24 of 29 mice; ×1.74
  when B is new, ×1.34 when A is new). As explained above, this does not test NEMO's cap.
- **Simulated on the task, NEMO does not anticipate the next image.** We used NEMO's public simulator
  (github.com/mdabagia/nemo, by Max Dabagia), imported unchanged, with the parameters of its demo notebook
  (n = 1000, k = 30, p = 0.4, β = 0.1). The task mapping is ours: one visual area, 37 steps per 0.75 s slot (about
  20 ms each), images and the gray screen as distinct inputs, and five schedules for when to inhibit the area (NEMO
  leaves this to the modeler). As a check, NEMO's sequence memory works in this setup: it memorizes a chain of 25
  distinct inputs and replays it to the end from a cue of the first (overlap with the last element 0.98–0.99 after
  6–10 presentations; 0.99 with 80% of the cue replaced). But a constant gray screen gives it nothing to chain.
  Under every schedule the visual area holds one gray pattern, keeps changing without a reproducible path, or is
  held silent, and in none does it ramp toward the next image. We then gave NEMO a clock during the gap, in nine
  versions (inputs that change at every step like time cells, NEMO's own learned sequences, and its
  finite-state-machine construction used as a counter) plus an empty control. The clock areas keep time (their
  active cells match the expected time step's at 0.99–1.00), but the visual area never activates the next image's
  assembly early: in every clock run, the share of that assembly active in the last 0.12 s stays within 0.02 of its
  mid-gap level (0.03 in a downstream area), with no trend. In these simulations the current input's pattern holds
  the cap through the gap, and the learned connections from the clock's last gap state into each image's assembly
  end up near zero, while those from the clock states present during the image are strong (for three of the four
  external clocks; with the fourth, all images merge into one pattern).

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
- **Later B sessions** include two or three per mouse in which the mice almost stop licking. An earlier check that
  separated them changed no conclusion; that check is not part of this package.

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

Data locations can be changed with environment variables: `VL_DERIVED` (built tables, default
`allen_visual_learning_data/derived`), `VB_DATA` (Allen Visual Behavior, default
`allen_visual_learning_data/visual_behavior`) and `NEMO_EXTERNAL` (NEMO's code, default `../external`). The scripts warn
if the tables they find hold fewer than six mice.
