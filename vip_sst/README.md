# Vip and Sst interneurons during visual learning

Charan Santhirasegaran · Allen Visual Learning dataset · December 2026

This folder answers the professor's questions about Vip and Sst interneurons. Do they differ functionally? Does
disinhibition (Vip silencing Sst) hold, so that the two are anticorrelated? How do they behave around images,
skipped images and running, and does that change with learning? And do NEMO's predictions hold? It contains this
report, the figures (`figures/`), the code that produces every number (`code/`) and the result tables (`results/`).

## Answers in brief

- **Vip and Sst do different jobs.** Sst responds to every image, and here that response barely changes with
  training or new images. Vip tracks expectation: it learns to ramp up before each expected image and keeps rising
  when an expected image is skipped. Both signals shrink on the first day of new images and recover with
  re-exposure.
- **They are not anticorrelated as populations.** Once task events and running are removed, the Vip–Sst
  correlation is about zero. That is Sst's weakest pairing, but it is not negative. About a third of individual
  Sst cells are much less coupled to Vip than the rest.
- **Disinhibition holds only in a graded form.** Strict complementarity (Sst = 1 − Vip) is ruled out. Two effects
  go the predicted way, both small: in Allen Visual Behavior, new images raise Vip's response and cut Sst's; and
  before image changes the mouse detects, Sst is lower and Vip higher.
- **Running.** On a gray screen Vip follows running and Sst does not; once images are on, Sst follows running too.
- **NEMO.** One prediction fits: patterns for new images settle within the first session. Three do not: the
  skipped image is not recalled, the number of active excitatory cells is not fixed, and NEMO never anticipates
  the next image the way Vip does, even when given a clock.

## Data and methods

![Task and stages](figures/fig1_task.png)

**Figure 1.** (a) The task: an image flashes every 0.75 s; the mouse licks when it changes. (b) The five learning
stages, all imaged. Skipped images occur only in the last three.

- **Data.** Allen Visual Learning dataset: Vgat-Cre × GCaMP8s mice, so every imaged cell is inhibitory. Cells were
  typed after imaging (HCR) as Vip, Sst, Pvalb, Lamp5 or Sncg. Six mice, 65 sessions.
- **Population averages.** Each result uses the mean of all cells of one type in a session. As the professor
  suggested, this matters most for Sst, since sessions have few Sst cells (median 18, against 64 Vip, 75 Pvalb
  and 53 Lamp5).
- **The mouse is the unit.** Session values are averaged within each mouse and tested across mice (one-sample
  t-test, not corrected for multiple tests). "5/6" means five of six mice share the sign. Familiar A and the first
  B session each have five mice (one mouse's familiar sessions and another's first B session have no typed cells),
  so comparisons between those two stages have four.
- **Signals.** Deconvolved events are used unless noted, because they show timing sharply; correlations with
  running and between cell types also use dF/F.
- **A second dataset, for novelty.** Here the new images (set B) always come after set A. To separate novelty from
  image identity, we also used a separate, earlier Allen release: the Visual Behavior Optical Physiology dataset
  ("Allen Visual Behavior"). Its 49 mice used here are different animals doing the same task. Each is a Cre line that
  shows one cell type (Vip, Sst or excitatory cells, GCaMP6), and some were trained on A first, others on B first.

## 1. Vip and Sst respond differently

![Traces](figures/fig2_traces.png)

**Figure 2.** Population activity around images (events; mean ± SEM across mice; gray bars mark images). Solid:
familiar images (5 mice); dashed: first session with new images (5 mice). (a, c) Around a shown image: Vip ramps
up before each expected image, while Sst responds to each image. (b, d) A skipped image minus a shown image at the
same moment (dotted box: the skipped image). Vip keeps rising through the skip. Sst lacks its image response and
shows no excess late in the slot; it responds more strongly to the image after the skip (0.75 s), and its small dip
before the skip is a deconvolution artifact (events borrow from later fluorescence).

![Learning](figures/fig3_learning.png)

**Figure 3.** Three measures across learning stages (events; gray: single mice, broken where a mouse lacks a
stage; colored: mean ± SEM). Brackets give the change between two stages: the direction, the mice that changed
that way, and p. Pre-image ramp: the last 0.125 s before an image minus 0.25–0.375 s before it. Image response:
0.125–0.375 s after onset minus that pre-image trough. Skipped-image excess: skipped minus shown, 0.375–0.75 s
after the expected onset, on raw levels.

- **Sst responds to every image, and that response barely changes.** It is positive in every mouse at every stage.
  It does not change with training (4/6 mice up, p = 0.21) or on the first day of new images (p = 0.71).
- **Vip learns a ramp before each expected image.** The ramp grows from early to late training (6/6 mice,
  p = 0.007), falls to about a quarter of that on the first day of new images (lower in 5/5, p = 0.011), and returns
  with re-exposure (5/5, p = 0.010). Sst has no ramp at any stage. On the first day of new images, Vip's larger image
  response is followed by a dip, and recovery from it overlaps the ramp window; the dip lowers the reference
  window, which if anything enlarges that day's measured ramp, so the drop is not produced by the dip.
- **Vip keeps rising through a skipped image; Sst does not rise.** Late in a skipped image's slot, Vip is above its
  level after a shown image in every mouse at every stage (familiar images: 5/5, p < 0.001). Sst stays within 0.001
  of its level (p ≥ 0.67). Vip's excess is smaller for new images (4/4 mice, p = 0.028) and returns with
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
(Vip 5 + 5 mice, Sst 6 + 4).

![Novelty](figures/fig4_novelty.png)

**Figure 4.** Change from the familiar to the new-image session in Allen Visual Behavior (events), for mice
trained on A first (B is new) and on B first (A is new). Gray dots: single mice; colored: mean ± SEM. Measures as
in Figure 3.

- **Vip's image response grows for new images whichever set is new** on events: 5/5 mice in each order
  (p = 0.015 and 0.016; together 10/10, p < 0.001). In dF/F the growth is clear only when B is new (5/5, p = 0.024;
  B first 2/5, p = 0.83), so an image-set contribution cannot be excluded on that signal.
- **New images cut Sst's image response.** In dF/F it falls to 0.40 and 0.25 of its familiar size (0/6 and 0/4
  mice up; together p = 0.003). Events point the same way but more weakly (8/10 mice down, p = 0.040). In our
  dataset Sst moves the same way but only slightly (dF/F, 3/4 mice down, p = 0.26).
- **Vip's skipped-image excess shrinks for new images** on average (together p = 0.030), clearly only in the
  B-first mice (5/5, p = 0.010; A first 3/5, p = 0.39).

New images therefore push Vip up and Sst down: a graded, opposite movement of the kind disinhibition predicts.

## 3. Are Vip and Sst anticorrelated?

Disinhibition predicts that when Vip is more active than usual, Sst is less active. We tested this on the
moment-to-moment fluctuations left after removing everything the task explains. For each 0.75 s slot we subtracted
the average activity for that kind of slot (image, skip, change, lick, reward), regressed out running speed, and
correlated what was left between cell types.

![Disinhibition tests](figures/fig5_disinhibition.png)

**Figure 5.** (a) Correlation of Sst's leftover fluctuations with each other type (gray lines: single mice;
colored: mean ± SEM). (b) The Vip–Sst correlation in slots where the mouse is still versus running. (c) Each
single cell's correlation with the Vip population, pooled over its sessions (dF/F). "Anticorrelated" means
significantly below zero after calibrating against mismatched sessions (false calls 0–6% when checked on held-out
sessions). (d) Activity in the 1.5 s before image changes the mouse detected (hits) minus missed ones, in units of
each session's standard deviation (dF/F; adjusted for running, time in session, position in the trial and reward
rate).

- **Vip–Sst is about zero, not negative.** dF/F −0.04 (1/6 mice above zero), events +0.09 (5/6). It is Sst's
  weakest pairing, below Pvalb–Sst in every mouse (by 0.36 in Fisher z on dF/F, p = 0.007). Disinhibition predicts
  a clearly negative value, which we do not see.
- **Vip–Sst is lower while the mouse runs** than while it is still: dF/F −0.15 versus +0.12 (running: 1/6 mice above
  zero, p = 0.044); events −0.01 versus +0.23.
- **Holding Pvalb and Lamp5 fixed makes Vip–Sst negative** (partial correlation −0.25, 0/6, p = 0.010). But this
  step pushes other pairs negative too (Lamp5–Sst becomes −0.11), so it is weak evidence for direct inhibition.
- **A third of single Sst cells are anticorrelated with Vip:** 60 of 163, in all six mice, against 1 of 647 Pvalb
  cells. Each cell keeps its coupling across days (odd versus even sessions, r = 0.90). Coupling varies
  continuously, so these cells are the low end of a continuum rather than a separate class. Neuropil subtraction can
  itself create negative correlations, so their sign, unlike their low rank, is uncertain.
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

## 5. NEMO's predictions

NEMO models the brain as areas of excitatory cells. A cap lets only a fixed number of the most driven cells fire
in each step, repeated co-firing builds assemblies through Hebbian learning, and an area is switched on or off by
its inhibitory population. We tested each idea that makes a prediction for this task. The excitatory-cell tests
use Allen Visual Behavior, since our dataset images only inhibitory cells.

| NEMO idea | Prediction here | What we found | Verdict |
|---|---|---|---|
| Gating: inhibition = 1 − disinhibition (Sst = 1 − Vip, our mapping) | Vip and Sst strictly anticorrelated; Sst silent while an area is on | Vip–Sst about zero; Sst responds to every image (sections 1, 3) | Strict form ruled out; graded form possible |
| Sequence recall | At a skipped image, its pattern reappears when it was due | Decoding of the expected image does not rise (0/6 mice, p = 0.004) | Not seen |
| Assembly settling | Patterns for new images converge with repetition | New images' patterns grow more like the next day's than already-seen images' do (+0.20, 5/5 mice, p = 0.008) | Supported |
| Cap on active cells | A fixed number of excitatory cells active | New images raise the active fraction 1.5-fold (24/29 mice) | Conflicts |
| Timing | Activity anticipates the next image, like Vip's ramp | NEMO keeps time but shows no ramp toward the next image, even with a clock input | Gap in NEMO |

![NEMO](figures/fig7_nemo.png)

**Figure 7.** (a) Excitatory cells active per image flash, new-image session over familiar session (Allen Visual
Behavior; gray dots: single mice; colored: mean ± SEM). A fixed cap would put every mouse at 1. (b) Decoding of the
expected image from single-cell patterns around a skipped image (dashed) versus a shown one (solid), on familiar
images (familiar A and later B sessions; events; 6 mice; shaded: when the image is due). The first peak is the
previous image. (c) How similar each image's response pattern is to its pattern on the next day, against how often
the image had been shown: in the first session with new images (solid, 5 mice) and in a later session whose images
were already familiar (dashed, 6 mice). (d) Top: Vip in the data over one image cycle (events, familiar images, 5 mice; mean ± SEM; aligned so the
previous image starts at 0). Bottom: in NEMO, the share of the next image's assembly already active in the visual
area at each step, before a repeated image; one gray line per model condition (mean of 3 seeds). Conditions that
send the clock only downstream, and schedules that silence the area during the gap, are left out. No line rises
toward the next image. Gray bars mark images.

- **No recall at skipped images.** When an expected image is skipped, decoding of that image does not rise when it
  was due (0/6 mice, p = 0.004). The test would have detected the image returning at about 30% of its real
  response. These are inhibitory cells, which may not mirror an excitatory recall.
- **New-image patterns settle.** Within the first session with new images, each image's pattern becomes steadily
  more like its pattern the next day (+0.19, 5/5 mice), more than in a session whose images are already familiar
  (difference +0.20, 5/5, p = 0.008), as forming assemblies would.
- **The number of active excitatory cells is not fixed.** New images raise it about 1.5-fold whichever image set
  is new (24 of 29 mice; ×1.74 when B is new, ×1.34 when A is new).
- **NEMO keeps time but never anticipates the next image.** We ran the task with NEMO's public code (Dabagia,
  Papadimitriou & Vempala; imported unchanged, with the parameters of its demo). As a check, its sequence memory
  learns a chain of distinct inputs and replays it from a cue of the first (0.98–0.99 after 6–10 presentations, 0.99
  with 80% of the cue replaced). But the unchanging gray screen gives it nothing to chain. Under its inhibition
  schedules the visual area either holds one gray pattern, keeps changing without a reproducible path, or is held
  silent by the schedule; in none does it ramp toward the next image. We then gave NEMO a clock during the gap, in
  nine versions (external time cells, its own memorized chain or loop, its finite-state counter) plus an empty
  control. NEMO's own areas keep time (0.99–1.00), but its visual area never activates the next image's pattern
  early: in every clock run the overlap in the last 0.12 s stays within 0.02 of its mid-gap level (0.03 in a
  downstream area), with no trend. Two things cause this. Whatever pattern the present input drives wins NEMO's cap,
  so the visual area holds one pattern through the gap (the gray pattern, or with one rhythmic clock a single pattern
  merged across all images); and Hebbian learning ties each image mostly to the clock states active during the
  image, not to the state just before it.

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
