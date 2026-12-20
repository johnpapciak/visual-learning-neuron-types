# VIP vs SST interneurons during visual learning: key findings (Steps 2 and 2b)

Allen Institute Visual Learning dataset: two-photon imaging of molecularly typed (HCR) inhibitory neurons in mouse V1 during
an image-change detection task. 6 mice, 76 image sessions from training (image set A) through OPHYS 1 (familiar A),
OPHYS 4 (novel set B, first and second session) and OPHYS 6 (set B repeated, mostly unrewarded / disengaged).
Notebooks: `02_step2_vip_sst.ipynb`, `03_step2b_vip_sst_deeper.ipynb`. Figures: `figures/`.

## Methods in brief

* **Signal:** deconvolved event traces. Each subclass's population-average trace per session uses only sessions with ≥ 5 SST cells
  (69 of 76 sessions; SST median 13–35 cells per session, except mouse 782149 with 1–6 cells; that mouse is flagged and
  every population result was repeated without it).
* **Opposition strength** = −(partial VIP–SST correlation). The partial correlation is computed after removing the
  stimulus-locked response and running speed, and after controlling for the Pvalb and Lamp5 population activity (a proxy for
  shared network or brain state). Larger means VIP and SST are more opposed.
* **Statistics:** the mouse is the unit. Session values are averaged within each mouse, then tested across mice (one-sample
  t-test, exact sign-flip test, number of mice agreeing in sign). Benjamini–Hochberg (BH) correction is applied within each
  family. Time-shift nulls (500 circular shifts of ≥ 60 s) are used for correlations within a session.
* **Labels used below:** T3 = first image-training stage; O1 = OPHYS 1 (familiar set A); O4 = OPHYS 4 (novel set B, first
  or second session); O6 = OPHYS 6 (set B repeated); n.s. = not significant.

**VIP–SST correlations by condition** (mean across mice). Every measure moves the same way across conditions:

| Condition | raw r | residual r | partial r | opposition strength | mice |
|---|---|---|---|---|---|
| T3 (training, A) | +0.141 | +0.119 | −0.102 | 0.102 | 6 |
| T4 (training, A) | +0.029 | +0.054 | −0.145 | 0.145 | 5 |
| T5 (training, A) | +0.052 | +0.060 | −0.136 | 0.136 | 5 |
| OPHYS 1 (familiar A) | −0.035 | −0.001 | −0.154 | 0.154 | 6 |
| OPHYS 4 (novel B, first) | +0.258 | +0.131 | −0.077 | 0.077 | 5 |
| OPHYS 4 (B, second) | +0.033 | +0.049 | −0.123 | 0.123 | 6 |
| OPHYS 6 (B repeated) | +0.034 | +0.062 | −0.127 | 0.127 | 6 |

## Solid findings (consistent across mice, BH q < 0.05)

1. **VIP–SST becomes negative only after removing shared Pvalb/Lamp5 activity (6/6 mice in both analyses), and
   specificity to VIP is not established (VIP–SST vs Lamp5–SST: p = 0.15 here, 0.076 in `vip_sst/`).**
   * Raw population traces are slightly *positively* correlated (r = +0.06, 5/6 mice, n.s.), because all interneurons
     co-fluctuate with running and brain state.
   * After the controls, the partial correlation is −0.12 (negative in 6/6 mice, q = 0.0007). It is below the time-shift
     null in 66 of 69 sessions. The independent `vip_sst/` analysis finds −0.18 (events) and −0.25 (dF/F), 0/6 mice above
     zero.
   * The same control step pushes Lamp5–SST slightly negative too (−0.04, n.s.). VIP–SST is not significantly more
     negative than Lamp5–SST (−0.078, 4/6 mice, p = 0.15).
   * *Figure: `step2_fig1_vip_sst_correlation.png`*
2. **Omitted images: VIP rises; SST shows no detectable response.**
   * After an omission, VIP is +0.0087 events above its level after an expected image (6/6 mice, q = 0.001). SST is
     −0.0074 below (6/6, q = 0.004). For SST this is mostly the missing image response.
   * VIP rises under every reference window tested, +48 % to +100 % (6/6 mice). The references are grey before regular
     images, the omission trials' own pre-window and the pre-task grey screen.
   * The apparent SST dip below grey (24 % in an earlier version) was an artifact of the reference window: deconvolution
     smears the next image's response backward into the grey before a regular image. It is absent against the omission
     trials' own pre-window (+7 %, 1/6 mice lower, p = 0.089) and in dF/F. SST stays at its pre-omission level, while VIP
     rises; a small suppression can't be ruled out.
     Details: `crosscheck_vip_sst/comparison.md` §4.1.
   * *Figure: `step2_fig2_expected_omitted.png`*
3. **The VIP omission response needs a familiar image sequence.**
   * It is much smaller in the first novel-B session than with familiar A (−0.0078, 5/5 mice, q = 0.013).
   * It returns with the second B session (+0.0051, 5/5, q = 0.026) and in OPHYS 6 (+0.0060, 5/5, q = 0.002).
   * *Figure: `step2_fig3_across_conditions.png`*
4. **When the opposition is strongest.**
   * It is present in every epoch tested (image, grey, running, stationary, engaged, disengaged; 6/6 mice each).
   * It is strongest while an image is on screen (partial r −0.16 vs −0.11 in grey; 5/6 mice, q = 0.019).
   * It is slightly stronger when the mouse is disengaged (6/6, q = 0.020).
   * *Figure: `step2b_figA_epochs.png`*
5. **Novel images weaken the opposition, mainly during quiet periods.**
   * When stationary, the partial correlation rises by +0.15 from familiar A to novel B (5/5 mice, q = 0.011).
   * It strengthens again on the second B session (−0.10, 5/5, q = 0.027).
   * During image and grey epochs, the same direction is seen in 5/5 mice but is not significant (q ≈ 0.10).
   * *Figure: `step2b_figA_epochs.png`*

## Trends (consistent sign but not significant after correction, or significant but not specific)

* **After removing Pvalb/Lamp5 activity, most single SST cells are anti-coupled to VIP, along a continuum** (moderate:
  significant, but not specific to VIP).
  * Of 199 SST cells, 149 are significantly anti-coupled to the VIP population under a calibrated null, and 34
    positively coupled. The mean cell is anti-coupled in 6/6 mice (q = 0.048).
  * 123 cells are also anti-coupled to Lamp5. Only 51 are anti-coupled to VIP but not to Lamp5.
  * Without removing Pvalb/Lamp5 activity, the count drops to 49/199 (`vip_sst/`: 60/163 on dF/F).
  * There is no clear evidence for a separate anti-coupled subset: Gaussian-mixture BIC differs by less than 3 between
    1, 2 and 3 groups.
  * *Figure: `step2b_figC_sst_cells.png`*
* **The VIP–SST correlation falls with training (population).** From T3 to OPHYS 1 the residual correlation drops from
  slightly positive to about zero (6/6, q = 0.026), and the partial correlation becomes more negative (−0.10 → −0.15),
  though not significantly (q = 0.071; q = 0.019 without mouse 782149).
* **The same SST cells' opposition to VIP strengthens from T3 to OPHYS 1** (132 tracked cells, 6/6 mice, p = 0.010,
  **q = 0.059**). Their coupling to Lamp5 does not change (3/6). The opposition weakens with novel B (4/6 mice, q = 0.17).
* **Molecular correlates of a cell's opposition.**
  * Calb2-type SST cells are more anti-coupled than their mouse's average in 6/6 mice (sign-flip p = 0.031, **q = 0.16**).
  * Within mice, more anti-coupled cells express more *Sst*, *Calb2* and *Npy* and are more active, while cells with more
    *Pvalb* signal are less anti-coupled. Each of these holds in 5/5 mice, q ≈ 0.07–0.08.
* **Population opposition is weaker for novel B than familiar A when all epochs are pooled** (partial r +0.08, 5/5 mice,
  q = 0.14).

## Not supported

* **Trial-by-trial "VIP ramps, then SST dips"** before an expected image is not supported. The correlation between the size
  of the VIP pre-image ramp and the SST change is +0.06 (n.s.), and SST traces split by VIP ramp size overlap. On average,
  SST declines before an image, but that is the decay of its previous-image response.
* **VIP-specific coupling at the single-cell level** is not established. 123 SST cells are also anti-coupled to Lamp5, only
  51 are anti-coupled to VIP but not Lamp5, and VIP vs Lamp5 coupling does not differ significantly (q = 0.33).
* **An SST dip below grey while an expected image is missing** is not supported. It came from the reference window
  (finding 2).
* **No gene, cluster or depth predictor of coupling** survives correction (20 genes measured in all mice). Predicting coupling
  in a held-out mouse from genes is unreliable.
* **VIP leads SST** is not supported.
  * On deconvolved events, the VIP–SST correlation is most negative about 0.07 s after VIP activity, and its asymmetry
    exceeds both control pairs (6/6 mice, q = 0.031–0.034; 52 of 69 sessions significant, 51 in the expected direction). Figure:
    `step2b_figB_directionality.png`.
  * Rerun on dF/F (same 69 sessions, cells, controls and mouse-level BH tests), VIP–SST is more asymmetric than both
    Lamp5–SST and Pvalb–SST in only 2/6 mice. VIP minus Lamp5: 5/6 more negative, q = 0.33. VIP minus Pvalb: 3/6,
    q = 0.49.
  * The events lag is below one frame and could reflect cell-type differences in deconvolution. Time-reversed traces
    flip every asymmetry, confirming the sign convention.
* **The lead–lag pattern does not change reliably across learning** (q ≥ 0.17).

## Interpretation

**SST** acts as a stimulus-locked signal: it fires to each image and simply lacks that response when an expected image is
missing. **VIP** acts as a signal of violated expectations or behavioural state: it ramps between images and rises through
omissions, but only once the image sequence is familiar. After removing activity shared with Pvalb and Lamp5, the two are
opposed, most strongly during image presentation; which one leads is not established. This is consistent with VIP-mediated
disinhibition, but the opposition is not shown to be specific to VIP over Lamp5. With training, the VIP–SST correlation
falls: the residual correlation drops from slightly positive to about zero (6/6, q = 0.026), and the partial correlation
becomes more negative, though not significantly (q = 0.071). The opposition weakens when images become novel (mostly in
quiet periods) and recovers with re-exposure.

## Caveats

* The evidence is correlational: there was no manipulation. Coupling is functional, not synaptic connectivity.
* SST results rest on population averages of 13–35 cells per session (fewer in mouse 782149).
* With 5–6 mice per test, an exact sign-flip test cannot go below p = 0.031 (6 mice) or 0.0625 (5 mice). The t-test is
  therefore the primary test.
* Network-state control relies on Pvalb and Lamp5 activity. Removing it also pushes Lamp5–SST negative, so the partial
  correlation alone does not show VIP specificity.
* Deconvolved events leak backward in time (they are partly estimated from later fluorescence), so any reference window
  just before an image carries part of that image's response.
* These findings were cross-checked against the independent `vip_sst/` analysis: `crosscheck_vip_sst/comparison.md`.
* The 0.07 s lead seen on events is shorter than one imaging frame (0.093–0.105 s). Differences in indicator or
  deconvolution kinetics between cell types could create apparent lags, and the lead did not hold on dF/F.
* Familiar vs novel comparisons are confounded with session order. OPHYS 6 is largely unrewarded.
* Imaging rates differ by mouse (9.48 vs 10.74 Hz). All windows and lags are defined in seconds.
* Gene panels differ across mice, and transcriptomic clusters are numbered per mouse (they were compared by marker name).
