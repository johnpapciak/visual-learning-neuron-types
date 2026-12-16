# Task 2: do genes add anything beyond the subclass label?

Within each inhibitory subclass, the question is whether a neuron's gene expression (14–16 HCR genes) predicts its responses beyond its subclass label. Start with **`TASK2_FULL_RESULTS.md`**: it lists the findings, the caveats, and the changes made after the cross-task audit (`reconciliation/task2_fixes.md` on `main`).

| Path | What it is |
|---|---|
| `TASK2_FULL_RESULTS.md` | Results write-up (updated after the audit) |
| `task2_genes_beyond_label_v3.ipynb` | Main pipeline. The saved outputs are the full run: 6 mice, 23 sessions, 1000 permutations |
| `outputs/` | Tables and figure written by the v3 full run (step 1–8, plus the per-cell and per-ROI measure tables) |
| `post_reconciliation/task2_reconciliation_reruns.ipynb` | Checks requested by the audit: reproduction of Step 4, image-size control for omitted-image targets, Vip–Chat in the two independent mice, depth check |
| `post_reconciliation/task2_depth_check.py` | Depth check as a standalone script (same output as Section D of the notebook) |
| `post_reconciliation/outputs/` | Tables from the re-run notebook (`fix8_*`, `fix9_*`, `depth_check.csv`) |
| `post_reconciliation/Task2_slides_7-9_v2.pptx` | Task 2 slides with the audit wording |

## Running

- **Re-run notebook and depth script.** These need only `outputs/`. Run the notebook from inside `post_reconciliation/` (about 1 minute). The script runs from anywhere.
- **v3 pipeline.** This needs the Allen Visual Learning data (about 10 GB of NWB files plus the gene and co-registration tables). It writes to `allen_visual_learning_data/task2_outputs/`; copy those tables into `outputs/` to update this folder.
- **Environment.** `environment.yml` at the repo root (`coms`), plus `statsmodels`.
