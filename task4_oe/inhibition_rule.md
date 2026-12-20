# A candidate familiarity-dependent inhibition rule for the NEMO assembly model

This rule is derived from Task 4 (Steps 1–3) on the Allen Visual Learning dataset. It is meant to replace NEMO's fixed
"top-k neurons fire" cap. It is a proposal for future testing; NEMO was not implemented here.

Sources: notebooks `01`–`04` in `task4_oe/`, with figures in `task4_oe/figures/`. Evidence labels used below:

* **significant** = BH q < 0.05 across mice
* **consistent** = the same sign in ≥ 5 of 6 (or 5 of 5) mice, but not significant after correction
* **weak** = significant for one measure or one comparison only, and not for others (see the row)
* **descriptive** = a measured value that was not formally tested
* **free** = not set by our data

---

## 1. The rule in plain language

NEMO (the assembly calculus) has these parts:

* brain areas of *n* neurons with random connectivity;
* in each step, the *k* neurons with the largest synaptic input fire (the k-cap, which stands in for inhibition);
* Hebbian plasticity: a synapse is strengthened when its presynaptic neuron fires one step before its postsynaptic neuron.

We keep the connectivity and the Hebbian plasticity, and replace the fixed cap with four inhibitory components.

1. **Fast inhibition sets a familiarity-dependent cap.** Fast inhibition fixes how many cells may fire. That number is
   not fixed: it is **larger for a novel input and shrinks as that particular input becomes familiar**. A new input gets
   a large active set again, even after other inputs have become familiar. The size of the novelty effect comes from the
   fast-interneuron novelty responses: 1.6× is the lower bound from Pvalb's +62 % (moderate); ≈ 1.8× from Vip and Lamp5
   (+78–83 %). On stationary trials only the multiplier is ≈ 1.4–1.5× (`05_robustness_checks.ipynb`).
2. **A slower SST-like threshold grows with familiarity.** SST-like inhibition sets a threshold that a cell's input must
   exceed. This threshold is input-specific and **grows as the input becomes familiar**, so weakly driven cells drop out of
   familiar assemblies. *Evidence is weak.* The SST rise is significant for the raw response at OPHYS 1 only. It is 4/6
   mice and n.s. after subtracting pre-image activity, matching `vip_sst/`.
3. **VIP opposes SST, more so with familiarity.** VIP-like activity lowers the SST threshold (disinhibition). This
   **opposition is weaker for novel inputs and becomes stronger with familiarity** (*evidence for the size of this change
   is weak*, §3). Whether VIP acts before SST is
   **free**: an apparent 0.07 s lead on events did not hold on dF/F. The opposition is measured as a partial correlation after removing Pvalb/Lamp5 activity, and it is
   not significantly stronger than the same measure for Lamp5–SST, so specificity to VIP is not established.
4. **A missing expected input causes a brief release, driven by VIP.** When an expected input is **missing** from a
   familiar sequence, VIP rises (+48 % to +100 % under every reference window, 6/6 mice). The rule lets this VIP rise
   transiently widen the active set on a fixed subset of cells. In a novel sequence the VIP rise is much smaller (25–50 %
   as large, depending on the measure: 25 % population omitted − expected; 42 % per cell vs grey; ≈ 50 % `vip_sst/` skip
   excess) and returns after one more exposure. How much SST itself drops is **free**: the measured SST dip was a
   reference-window artifact.

Hebbian plasticity is unchanged. **Homeostatic set-point plasticity is deliberately not included**: it was tested and not
supported (see §5).

---

## 2. The rule as pseudocode, in NEMO's terms

```text
Area A: n neurons; synaptic input u_i(t) = Σ_j W_ij x_j(t)   (stimulus area + recurrent, as in NEMO)
Hebbian update unchanged: W_ij ← W_ij · (1 + β) if j fired at t−1 and i fires at t

New state
  f[s] ∈ [0, 1]   familiarity of input s (0 = never seen, 1 = fully familiar)
  R ⊂ A           fixed subset of cells that receive VIP-mediated release (the same for all inputs)

Parameters (values in §3)
  k_fam    cap for a fully familiar input             d_nov   extra cap fraction for a novel input
  τ_f      familiarity time constant (presentations)
  θ0       SST threshold scale                        a_sst   growth of SST threshold with familiarity
  o_nov, o_fam   VIP→SST opposition for novel / familiar inputs
  λ_img    extra opposition while an input is present
  d        VIP lead over SST in steps (free: 0 or 1)
  g_om     VIP omission gain                          G_nov   omission gain for a novel sequence (fraction of familiar)
  δ_om     SST release on an omission step (free)     r_om    cap widening on an omission step

each step t, current input s(t) (None if nothing is shown), expected input e(t) (from the learned sequence):

  omission = (s(t) is None) and (e(t) is not None)
  f  = f[s(t)] if s(t) is not None else (f[e(t)] if omission else 0)

  # 1. fast (PV/Lamp5-like) inhibition → input-specific effective cap
  k_eff = k_fam · (1 + d_nov · (1 − f))

  # 2. slow SST-like threshold, grows with familiarity of the current input
  θ_sst = θ0 · (1 + a_sst · f)

  # 3. VIP opposes SST; assumed: opposition (partial r) strengthens with familiarity; weak evidence; VIP lead d is free (0 or 1 step; not supported by data)
  o   = (o_nov + (o_fam − o_nov) · f) · (λ_img if s(t) is not None else 1)
  vip = vip_state(t − d)                        # default 1; what raises it is free (running is NOT used: see §5)
  θ_i = θ_sst · (1 − o · vip)                   # for every cell i

  # 4. missing expected input → VIP-driven release on the fixed subset R (set by the VIP rise only)
  if omission:
      G   = G_nov + (1 − G_nov) · f             # omission gain grows with familiarity of the sequence (VIP data)
      θ_i = θ_i · (1 − δ_om · G)   for i in R   # δ_om free: no SST drop was measured (0 is allowed)
      k_eff = k_eff · (1 + r_om · G)            # active set transiently widens

  candidates = { i : u_i(t) > θ_i }
  y(t) = top-k_eff of candidates by u_i(t)      # fewer than k_eff fire if few cells pass the threshold
  if s(t) is not None:
      f[s(t)] ← f[s(t)] + (1 − f[s(t)]) / τ_f   # familiarity accrues per presentation
```

Setting `d_nov = a_sst = o_fam − o_nov = g_om = 0` and `θ0 = 0` recovers NEMO's fixed top-k cap.

---

## 3. Parameters and the measurements that set them

All percentages are within-cell changes of image responses in tracked neurons (mean of mouse means) unless stated otherwise.
"T3" = first image-training stage (set A); "O1" = familiar set A; "O4" = first session with novel set B; "O4 2nd" = second
set-B session; "O6" = set B repeated, largely unrewarded.

| Parameter | Value | Measurement it comes from | Evidence | Source |
|---|---|---|---|---|
| `k_fam` | free (NEMO's k) | — | free | — |
| `d_nov` | **0.62–0.83** (novel cap ≈ 1.6–1.8 × familiar: 1.6× lower bound from Pvalb's +62 % (moderate); ≈ 1.8× from Vip and Lamp5 (+78–83 %)) | Fast-interneuron image responses at the switch familiar A → novel B: Pvalb +62 %, Vip +78 %, Lamp5 +83 %. The novelty multiplier is 1.6–1.8× on all trials and ≈ 1.4–1.5× on stationary trials only (+41 % to +46 %; `05_robustness_checks.ipynb`) | Vip and Lamp5 **significant** (q = 0.027, 0.020; 6/6 mice); Pvalb **consistent** (6/6, q = 0.066) | `04` §3.3; `05` §5.2; `step3_fig3_stimulus_vs_homeostatic.png`, `step3_fig1_responses.png`, `step5_fig2_running_control.png` |
| — (check) | familiar A vs early training: −19 % to −28 % | T3 → O1: Pvalb −19 %, Vip −28 %, Lamp5 −25 % | **consistent** (5–6/6 mice, q = 0.05–0.07) | `04` §3.3 |
| — (check) | Task 1 cross-check | Pvalb change responses larger for novel B than familiar A with the new event measure | **consistent** (6/6 mice, sign-flip p = 0.031) | `01` §5 |
| `τ_f` | **≈ 1.1–1.6 sessions of exposure** (≈ 650–950 presentations per image) | One session of B already lowers responses by 18–27 % (Pvalb −18 %, Vip −27 %, Lamp5 −25 %). With `d_nov` above, this implies f ≈ 0.47–0.60 after one session | Vip, Lamp5 **consistent** (6/6, q = 0.051); Pvalb consistent (5/6, q = 0.12) | `04` §3.3 |
| `a_sst` | **≈ 0.15–0.5** (≈ 0.3 from the one significant comparison, T3 → O1, taking f(T3) ≈ 0.55) | SST image responses *rise* with familiarity: +13 % T3 → O1; +24 % O4 → O4 2nd; −13 % familiar A → novel B (1/0.87 − 1 ≈ 0.15) | **weak**: T3 → O1 significant only for the raw 0–0.5 s response (6/6, q = 0.027). After subtracting pre-image activity: +12 %, 4/6, n.s. T3 → T4+T5: +8 %, 4/6, n.s. This matches `vip_sst/` (4/6, p = 0.21). Others **consistent** (5/6, n.s.) | `04` §3.1, §3.3; `step3_fig1_responses.png`; `crosscheck_vip_sst/comparison.md` §4.3 |
| `θ0` | free | Absolute inhibitory weight is not measurable from activity | free | — |
| `o_fam / o_nov` | **≈ 2.0** (opposition strength 0.154 vs 0.077) | Opposition strength = −(partial VIP–SST r): T3 0.102 → O1 0.154; novel B 0.077; B 2nd 0.123; O6 0.127. The ≈ 2× compares means over different mouse sets (O1: 6 mice; novel B: 5) | **weak**: the paired familiar → novel change is not significant (+0.079, 5/5, q = 0.14). T3 → O1: the VIP–SST correlation falls with training: the residual correlation drops from slightly positive to about zero (6/6, q = 0.026), and the partial correlation becomes more negative, though not significantly (q = 0.071; q = 0.019 without mouse 782149). Novel weakening **significant in stationary periods** (+0.15, 5/5, q = 0.011), consistent overall (5/5, q = 0.14). Same SST cells: +0.015 (6/6, q = 0.026–0.059). Caveat: the partial is not significantly more negative for VIP–SST than for Lamp5–SST (p = 0.15; `vip_sst/` p = 0.076), so the ratio may partly reflect the removal of shared activity | `02` §2.3 table; `03` A; `04` §3.6; `step2_fig3_across_conditions.png`, `step2b_figA_epochs.png`, `step3_fig4_vip_omission_sst_opposition.png` |
| `o_nov` (absolute) | free | Partial r is a correlation, not a weight; only the ratio is constrained | free | — |
| `λ_img` | **≈ 1.5** | Opposition is stronger while an image is on screen (partial r −0.16) than in grey (−0.11) | **significant** (5/6, q = 0.019) | `03` A; `step2b_figA_epochs.png` |
| VIP → SST order (`d`) | **free** (0 or 1 step) | Events: VIP–SST correlation most negative ≈ 0.07 s after VIP, asymmetry larger than both control pairs (6/6, q = 0.031–0.034), below one imaging frame. dF/F (same sessions, controls and tests): VIP–SST more asymmetric than both controls in only 2/6 mice. VIP − Lamp5: 5/6 more negative, q = 0.33. VIP − Pvalb: 3/6, q = 0.49 | **not supported** (events only; may reflect cell-type deconvolution kinetics) | `03` B; `crosscheck_vip_sst/comparison.md` (addendum), `crosscheck_vip_sst/out/step5_family_dff_all_mice.csv` |
| `g_om` | VIP **+48 % to +100 %** depending on the reference | VIP during a missing image (0–0.25 s) vs grey before regular images (+60 %; +88 % for 0.25–0.75 s), vs the omission trials' own pre-window (+48 %) and vs the pre-task grey screen (+100 %) | **significant** under every reference (6/6) | `03` Quick 1; `step2_fig2_expected_omitted.png`; `crosscheck_vip_sst/comparison.md` §4.1 |
| `δ_om` | **free** (0 allowed) | No SST drop was measured. The earlier −24 % was against grey before regular images, which deconvolution inflates with the next image's response. Against the omission trials' own pre-window SST is +7 % (1/6 mice lower), and `vip_sst/`'s dF/F shows no deficit | free (earlier value withdrawn) | `crosscheck_vip_sst/comparison.md` §4.1 |
| `G_nov` | **≈ 0.25–0.5** | VIP omission response in the first novel-B session relative to familiar A: 0.25 (population, omitted − expected), 0.42 (per cell, omission − grey) or ≈ 0.5 (`vip_sst/` skip excess) | **significant** drop (population 5/5, q = 0.013; per cell 6/6, q = 0.004) | `02` §2.3, `04` §3.5; `step3_fig4_vip_omission_sst_opposition.png` |
| recovery of `G` | 0.78–0.83 after one re-exposure; 0.90–0.93 in O6 | Same measures, second B session and O6 | **significant** (second B session: population 5/5, q = 0.026; per cell 6/6, q = 0.016. O6: population 5/5, q = 0.002; per cell 6/6, q = 0.004) | `02` §2.3, `04` §3.5 |
| `R` (fixed subset) | the same cells across inputs | The cells carrying VIP omission responses are the same with familiar A and re-familiarised B (Spearman ρ = 0.81; log odds ratio 3.4). ≈ 83 % of the recovery comes from cells that were already responsive. 73 % (novel) to 94 % (familiar) of VIP cells pass the per-cell test | **significant** (6/6; Spearman ρ q < 0.0001, log odds q = 0.0012; stayers > joiners q = 0.023) | `04` §3.5 |
| size of `R` among excitatory cells | free | We do not observe which excitatory cells the VIP → SST pathway releases | free | — |
| `r_om` | **≈ 0.2–1.0** | Fast-interneuron activity during a missing image vs an expected image in familiar sessions: Pvalb 0.0105 vs 0.0088 (+19 %), Lamp5 0.0134 vs 0.0067 (+100 %) | **descriptive** (not tested) | `04` §3.1 tables |

**Derived check.** Under the rule, the T3 → O1 decreases imply that early-training images (T3) were already partly
familiar: f ≈ 0.62 (Pvalb), 0.49 (Vip), 0.60 (Lamp5). Together with `d_nov`, the rule then predicts novel B responses
28–38 % above T3 levels. The measured value is 24–36 % (5/6 mice, n.s.; `04` §3.3). This is a consistency check, not an
independent test: the same transitions enter both numbers.

---

## 4. Key assumptions

1. **Activity stands in for delivered inhibition.** We measure the *activity* of inhibitory neurons (deconvolved calcium
   events), not the inhibition they deliver to excitatory cells. **We assume each subclass's inhibitory output scales with
   its population activity.**
2. **Fast-interneuron activity tracks the active set.** To turn PV/Lamp5/VIP activity changes into an effective cap, we
   also assume fast-interneuron activity scales with the size of the active excitatory set. Excitatory neurons were not
   analysed here. `vip_sst/` gives indirect support from a separate dataset (Allen Visual Behavior, prediction 1 in §6).
3. **Roles come from the literature.** The functional roles (PV-like → cap; SST → threshold; VIP → disinhibition of SST)
   are standard circuit motifs. Our data constrain how each changes with familiarity, not the wiring itself.
4. **Correlations set relative changes only.** Opposition strength is a correlation, so it sets the *relative* change
   (`o_fam / o_nov`), not an absolute synaptic weight.
5. **Familiarity is input-specific.** Novel set B restored responses, so f is tracked per input. The rule does not
   separate familiarity from session order or reward (our familiar vs novel comparisons share those confounds).

---

## 5. What is deliberately left out

* **Homeostatic set-point plasticity was not supported.** Cells above their population's level did decrease and cells below
  increased (split-trial slopes ≈ −0.3, q ≤ 0.004). But the same reversion appeared **between two sessions with no stimulus
  change** (−0.28 to −0.32, q ≤ 0.046). So it is a general day-to-day effect, indistinguishable from measurement variation,
  not a learning rule (`04` §3.2; `step3_fig2_homeostasis.png`).
* **An anticipatory VIP ramp that suppresses SST on each image** was not supported trial by trial (ramp coupling +0.06, n.s.;
  `02` §2.2).
* **A measured SST drop at omissions.** The earlier 24 % SST dip was a reference-window artifact of event deconvolution, so
  component 4 rests on the VIP rise alone and `δ_om` is free (`crosscheck_vip_sst/comparison.md` §4.1).
* **Running as a VIP state signal.** `vip_sst/` finds that on a grey screen running drives VIP but not SST (r 0.33 vs 0.05).
  With images on, running drives SST up as strongly as VIP (r 0.36, 6/6 mice). A running-driven VIP term that lowers the
  SST threshold conflicts with this, so running is not used to set `vip_state`.
* **SST molecular subtypes** are not included. No gene, cluster or depth predictor of coupling to VIP survived correction (Calb2-type
  cells: a trend, q = 0.16; `03` C). Within-subclass heterogeneity in response size is real (Task 2: genes explain
  5–25 % of within-subclass differences in omitted-image and change responses, largest for Sst's dF/F trace shape (possibly calcium kinetics) and
  Vip omission responses). The rule models each
  subclass as one population and leaves this out; adding gene-graded gains within VIP is future work.

---

## 6. Predictions for NEMO that differ from fixed top-k (for future testing)

1. **Novel inputs recruit larger assemblies.** The active set is about **1.6–1.8 × larger** for a novel input (1.6× lower bound from Pvalb's +62 %, moderate;
   ≈ 1.8× from Vip and Lamp5, +78–83 %; ≈ 1.4–1.5× on stationary trials only) and shrinks over
   roughly one to one-and-a-half sessions' worth of presentations. This is **input-specific**: a novel input shown alongside
   familiar ones still gets the large set. (Fixed top-k: always *k*.)
   *Independent support:* in Allen Visual Behavior (a separate dataset, 29 mice with excitatory cells), `vip_sst/` finds
   1.53 × more excitatory cells responding to new images (24/29 mice; ×1.74 when B is new, ×1.34 when A is new), whichever
   image set is new. Cells were counted over a 0.5 s window, so this supports a larger active set, not a per-step cap.
2. **Assemblies become sparser and more stable with repetition.** The rising SST-like threshold removes weakly driven cells
   first, so a familiar input's assembly is a **core subset of its novel-stage assembly**. Overlap between successive
   presentations of the same input should be higher for familiar inputs. (Fixed top-k: size constant; sparsening only through
   competition.)
   *Independent support:* the sparser part matches the same Allen Visual Behavior result (fewer excitatory cells respond
   to familiar images). The more-stable part matches `vip_sst/`'s finding in this dataset (inhibitory cells, not Allen
   Visual Behavior): new-image response patterns settle within the first session (+0.20 more than an already-familiar
   control, 5/5 mice). The SST-threshold mechanism proposed for it has weak evidence (component 2).
3. **A missing expected input transiently widens the active set, mainly for familiar sequences.** On an omission step the active
   set grows, with the extra cells drawn from the fixed subset *R*. For a novel sequence the widening is only 25–50 % as large
   (depending on the measure: 25 % population omitted − expected; 42 % per cell vs grey; ≈ 50 % `vip_sst/` skip excess),
   and it recovers after one re-exposure. (Fixed top-k: no input means only recurrent dynamics at the same *k*, regardless of
   familiarity.) The release is driven by the measured VIP rise. A measured SST drop does not contribute (`δ_om` free).
4. **State-dependent gating is stronger for familiar inputs.** VIP opposes SST more strongly for familiar inputs, so raising a
   VIP-like state signal should enlarge familiar assemblies more than novel ones. (Fixed top-k: no such interaction.) The
   timing of disinhibition relative to the change in the active set is not constrained: a VIP lead was not supported on
   dF/F. What drives the state signal is open. Running is
   **not** a candidate, because it drives SST up when images are on (§5).
