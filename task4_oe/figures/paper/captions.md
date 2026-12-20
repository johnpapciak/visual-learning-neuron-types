# Task 4 paper figures: draft captions

Figures are in this folder as vector PDF and 300 dpi PNG, built by `task4_oe/07_paper_figures.ipynb` from cached data.
Stage names: Early training (TRAINING_3), Late training (TRAINING_4, TRAINING_5), Familiar A (OPHYS_1), B 1st exposure
(first OPHYS_4, the only novel session), B 2nd exposure (second OPHYS_4), B repeated, likely extinction (OPHYS_6, reward
largely absent). "Raw events" = mean deconvolved event rate 0–0.5 s after onset, with no baseline subtracted. The mouse is
the statistical unit. Tests are one-sample t-tests across mice, with Benjamini–Hochberg (BH) correction within the
family named in each caption. Plasticity contrasts of the image response use Step 3's 20-test family (4 subclasses × 5
comparisons). "k/n" = mice sharing the sign of the mean.

---

## Figure A. VIP's omission signal is plastic and is carried by a stable set of cells.

**(a)** Response to an omitted (expected but not shown) image, 0–0.25 s after the expected onset, minus the same omission
trials' own pre-window (−0.25 to 0 s), for the VIP and SST populations (raw events; dots = mice). This reference is not
affected by the backward leak of deconvolved events into the grey period before a regular image. Pooled over all OPHYS
sessions (36 sessions with ≥ 5 SST cells), VIP rises by 48 % (6/6 mice, q < 0.001). Across all five reference windows
tested, the rise is +48 % to +100 % (6/6 each). SST shows no detectable response (+7 %, 5/6 mice above their pre-window,
q = 0.089); a small suppression cannot be ruled out. BH family: 10 tests (2 subclasses × 5 reference windows). Per-stage
values are descriptive and untested on this reference: VIP 5.4, 3.0 and 4.8 × 10⁻³ events at Familiar A (6 mice), B 1st
exposure (5 mice) and B 2nd exposure (6 mice). This reference differs from the one in (b). **(b)** Omission response of the 490 VIP neurons tracked through all four
OPHYS stages (omitted image minus the late grey period before regular images, raw events; grey = mice, green = mean).
Tests use the cells tracked across each pair of stages. The response drops with B 1st exposure (6/6 mice, q = 0.004; 535
cells) and recovers with B 2nd exposure (6/6, q = 0.016; 515 cells), before the low-engagement OPHYS_6 sessions.
**(c)** Contributions to the B 1st → 2nd exposure recovery, by cell category (515 tracked VIP cells; dots = mice). Cells
that were omission-responsive in both sessions carry most of it (6/6, q = 0.018). Cells that become responsive contribute
less (6/6, q = 0.043; difference 6/6, q = 0.022). BH family for (b, c): 15 tests (Step 3 §3.5). The responsive cells are
largely the same with Familiar A and with B 2nd exposure (Spearman ρ = 0.81, 6/6, q < 0.001; not plotted).

*Caveats.* The reference in (b, c) precedes regular images and is affected by deconvolution leak; for SST that reference
produced a dip that was later withdrawn. VIP's rise holds under every reference tested, so (b) is shown for its
within-cell tracking, not as a measure of size. The size of the drop with B 1st exposure depends on the measure (25–50 %
of the familiar size across the reported measures). No manipulation was made.

## Figure B. VIP and SST are not anticorrelated; they are opposed only after removing Pvalb and Lamp5 activity.

**(a)** Correlation between VIP and SST population event traces per mouse: raw; residual (stimulus-locked activity and
running removed); and partial (residual, also controlling for Pvalb and Lamp5 population activity). Lamp5–SST partial r
is shown for comparison. 69 sessions with ≥ 5 SST cells, 6 mice. Raw and residual r are slightly positive (+0.06; 5/6,
q = 0.17). Partial r is negative in every mouse (−0.12; 6/6, q < 0.001). It is not significantly more negative than
Lamp5–SST (4/6, q = 0.17), so the opposition is not shown to be specific to VIP. BH family: 5 tests. **(b)** Partial
VIP–SST r by epoch, all stages pooled (dots = mice; omission epochs in 4 mice, 14 sessions). It is more negative while an
image is on screen than in grey periods (5/6, q = 0.019). Running and stationary periods do not differ significantly (5/6
more negative when stationary, q = 0.19). It is more negative when the mouse is disengaged (rolling hit rate < 0.1) than
engaged (≥ 0.3), compared within sessions (−0.13 vs −0.11; 6/6, q = 0.020). This runs opposite to a simple "VIP gates SST
during engagement" account; disengaged periods are concentrated in OPHYS_6. BH family: 11 tests. **(c)** Residual (left) and partial (right) VIP–SST r
across stages (grey = mice; black = mean ± SEM; Late training (T4, T5) and B 1st exposure have 5 mice). The VIP–SST
correlation falls with training: the residual correlation drops from slightly positive to about zero (6/6, q = 0.026), and
the partial correlation becomes more negative, though not significantly (5/6, q = 0.071; q = 0.019 without mouse 782149,
which has 1–6 SST cells per session).
With B 1st exposure both rise towards zero (5/5; residual q = 0.056, partial q = 0.14). BH family: 20 tests (Step 2
§2.3: 4 contrasts × 5 measures).

*Caveats.* "Opposition" means a negative partial correlation between population activities. It is statistical, not
synaptic, and is not specific to VIP. Removing shared Pvalb and Lamp5 activity also pushes Lamp5–SST slightly negative.
The data are at most consistent with a graded form of VIP-mediated disinhibition. Directionality (VIP leading SST) was
not supported (Fig. S2).

## Figure C. Familiarity-dependent plasticity of inhibitory responses.

**(a, b)** Population responses of Pvalb, Sst, Vip and Lamp5 neurons to image changes (a) and to repeated, expected
images (b) at each stage (raw events; mean ± SEM across 6 mice; all recorded typed neurons of each subclass). **(c)**
Within-cell change of the image response (all shown images) at each transition, for neurons tracked across the two
stages. Values are Δ / starting level; dots are mice, bars are means. Tracked cells per transition: Pvalb 486–560, Vip
515–575, Lamp5 361–409, Sst 95–132. The right-most group compares B 1st exposure with early training (Pvalb 530, Vip
551, Lamp5 394, Sst 108 cells). *[Panel group reserved for the candidate inhibition rule schematic and NEMO results; to
be added.]*

Pvalb, Vip and Lamp5 responses fall during training on set A (−19 %, −28 %, −25 %, early training → Familiar A) and
again from the first to the second session with set B (−18 %, −27 %, −25 %). They rise with the first exposure to set B
(+62 %, +78 %, +83 %). After the first B exposure they are back to or above early-training levels (+24 % to +36 %, 5/6
mice per subclass, n.s.), consistent with decreases specific to the trained images. Statistics test the absolute change in
events (Step 3's 20-test family). Vip and Lamp5's rise with B 1st exposure is significant (6/6, q = 0.026 and 0.019).
Their decreases with familiarity are consistent (6/6) but not significant after correction (q = 0.051); Pvalb's are 5/6
(q = 0.071 and 0.12).

*Caveats.* Responses are raw event levels with no baseline. Sst's rise from early training to Familiar A (+13 %, 6/6,
q = 0.026 on this measure; marked † and not bold in (c)) is **weak** (claim #16): after subtracting pre-image activity it is +12 %, 4/6 mice, n.s. Familiarity is
confounded with session order, and B repeated (OPHYS_6) also removes most reward. With stationary presentations only, the
rise with B 1st exposure is smaller (+41 % to +46 %; Fig. S1b).

## Figure S1. Robustness checks.

**(a)** Homeostatic reversion. Split-half reversion slope (change on even trials regressed on starting level on odd
trials; negative = cells revert towards their population's level) for each mouse. The slope is shown for the Familiar A
day 1 → day 2 control, the mean of three no-stimulus-change controls (early training, Familiar A and B repeated, day 1 →
day 2) and the mean of four learning transitions. Learning transitions do not revert more than no-change controls in any
subclass (BH family: 32 homeostasis tests, Step 5 §5.1; smallest q = 0.14). Pvalb and Lamp5 revert more than the weakest
control, Familiar A day 1 → 2 (5/5 and 4/5 mice, uncorrected p = 0.017 and 0.044). A homeostatic contribution therefore
cannot be separated from day-to-day variation. **(b)** Familiarity and novelty changes of the image response with
running controlled, for tracked Pvalb, Vip and Lamp5 cells (42 sessions): raw; with each cell's per-presentation running
regressed out; and on stationary presentations only (running < 2 cm/s, ≥ 10 presentations). Dots are mice and large
markers are means. Tables give k/n and BH q. Each version is corrected within Step 3's 20-test family, with that
version's 9 tests in place of the raw ones, so the raw q values equal those of Fig. C. Every change keeps its direction
in all three versions. Vip and Lamp5's rise with B 1st exposure stays significant in every version (q ≤ 0.027). Their
decrease from early training to Familiar A stays borderline (q = 0.051 raw, 0.046 with running regressed out, 0.059
stationary only). Pvalb's rise with B 1st exposure is q = 0.046–0.066. Running speed differs little between stages
(+0.4 to +4.4 cm/s, n.s.). On stationary presentations the effects are smaller: the rise with B 1st exposure is +41 % to
+46 % instead of +62 % to +83 %, and Vip's decrease from the 1st to the 2nd B exposure is −10 %, not significant
(q = 0.14).

*Caveats.* Stationary-only values are robustness bounds, not corrected estimates. Fig. S1a uses its own correction family
(homeostasis tests), not the 20-test plasticity family.

## Figure S2. The check that withdrew "VIP leads SST".

Lead–lag asymmetry of the partial cross-correlation between each population and SST (mean over positive lags, SST
later, minus mean over negative lags, within ±2 s; stimulus-locked activity and running removed, other two subclasses
partialled out). Computed on deconvolved events (left) and on dF/F (right) for the same 69 sessions, cells, control pairs
and tests (dots = mice). On events, VIP–SST is asymmetric in every mouse and more so than both control pairs (6/6,
q = 0.031 each). Its most negative lag is 0.07 s, shorter than one imaging frame (0.093–0.105 s). On dF/F the asymmetry
is not found: VIP–SST is negative in 3/6 mice (q = 0.36), more negative than Lamp5–SST in 5/6 (q = 0.33) and than
Pvalb–SST in 3/6 (q = 0.49). BH family: 9 tests per signal. The events result may reflect cell-type differences in
deconvolution, so no lead of VIP over SST is claimed.

---

### Notes for authors (not part of the captions)

* Every q value and k/n above is copied from executed outputs (`02` cells 4 and 10, `03` cell 7, `04` cells 9 and 14,
  `05` cells 4 and 9; `crosscheck_vip_sst/out/step3a_summary.csv` and `step5_family_*_all_mice.csv`). The notebook
  recomputes each p value from the plotted per-mouse values and checks it against these sources (81 of 81 match).
* Step 3's 20-test family is used for every image-response plasticity contrast (Fig. C(c) and Fig. S1(b), all three
  versions). Fig. A (b, c) uses Step 3 §3.5's own 15-test family, Fig. B uses Step 2's families, and Fig. S1a the 32
  homeostasis tests, because those tests are not image-response contrasts.
* The Fig. A(a) per-stage values (5.4, 3.0, 4.8 × 10⁻³) are new descriptive numbers from the cross-check's per-session
  table; no test exists for them. Treat them as illustration, or run a pre-specified test before quoting a drop size.
* These figures replace `step2_fig2_expected_omitted.png`, panel 4 of `step2_fig3_across_conditions.png` and
  `step2b_figB_directionality.png` for any use in the paper.
