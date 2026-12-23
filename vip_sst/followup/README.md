# Follow-up analyses behind Sections 4.3 and 4.4

These analyses were run after the `vip_sst/` report and are used in the final paper. The mouse is the unit throughout
(one-sample t-tests, Benjamini–Hochberg q values).

| In the paper | Result | Table | Script |
|---|---|---|---|
| 4.3, Fig. 4d | Vip's rise is present when familiar gratings are flashed at the image rhythm, before any image (6/6 mice, q = 0.013), and gone on the first day of images (5/5, q = 0.023) | `output/q1_tests.csv` (events, Vip, ramp: `G_last` and `A1 - G_last`), `paper/ramp_by_mouse.csv` | `q1_gratings.py` |
| 4.3 | Vip steps up when a passively viewed grating ends (6/6 mice in both sets of gratings, q ≤ 0.017) | `paper/passive_step.csv` | `q5_release.py` (part 3) |
| 4.4, Fig. S3 | The third of Sst neurons most opposed to Vip responds 1.4 times as strongly to familiar as to novel images (5/5 mice, q = 0.013) | `paper/sst_coupling_tests.csv`, `paper/sst_ratio_by_mouse.csv` | `q31_familiarity_cells.py`, `paper_numbers.py` |
| 4.4 | In ten more mice, Sst-like neurons are less active before detected changes (9/10, p = 0.004; one test fixed in advance) | `output/q143_putative_more.csv` (model `base`, window `0.5 s`, kind `go`, image_control `fixed`, measure `dff_Sst`); typing accuracy in `output/q142_lomo.csv` | `q139`, `q142`, `q143` |
| 4.5 (suggested) | In spike recordings, responses to repeated images about double for novel images in regular-spiking units (49/49 mice), not in tagged Sst units (20 mice) | `output/q92_tests.csv` (kind `repeats`, window `full`), `output/q92_mouse.csv` | `q90`, `q92` |

**Sst coupling and background fluorescence.** We repeated the link between coupling and familiarity (ρ = −0.52 above) with
different corrections for the fluorescence around each neuron. It is −0.20 with no correction, −0.38 and −0.35 with standard
amounts subtracted, and −0.13 (95% CI −0.45 to 0.19) when the surrounding fluorescence is regressed out completely, a step
that also removes real shared activity.

## Running

- `python paper_numbers.py`, then `python paper_figures.py`, rebuild `paper/` from the saved tables. No download is needed.
- The `q*` scripts recompute the tables from the recordings. They need the data built by `vip_sst/code/build_data.py` (the ten
  extra mice are built by `q139_more_vgat_mice_build.py`). Usage is at the top of each script.
- `q90` and `q92` use shared Neuropixels helper scripts that are not included here, so they are for reading only.
