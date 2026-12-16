"""Task 2 depth check (TASK2_FULL_RESULTS.md §5), standalone version of Section D of
task2_reconciliation_reruns.ipynb.

Question: genes vary with cortical depth, and v3 controls depth only as a straight line. Do the headline gene
effects survive a flexible depth control (cubic terms + depth-quintile bins within each mouse), and total counts?

Reads  task-2/outputs/{per_cell_model_table,step5_gene_selection}.csv (v3 full run)
Writes task-2/post_reconciliation/outputs/depth_check.csv

Uses its own simpler CV (5-fold, sklearn RidgeCV, averaged over 5 fold seeds), so the linear-depth column
approximates but does not equal the official ΔR² in step4_main_results.csv.

Run from anywhere:  python task-2/post_reconciliation/task2_depth_check.py
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import RidgeCV
from sklearn.model_selection import KFold

HERE = Path(__file__).resolve().parent
IN = Path(os.environ.get("TASK2_OUTPUTS", HERE.parent / "outputs")).resolve()
OUT = HERE / "outputs"
NUISANCE = ["depth_um", "noise_sd", "GFP", "hcr_background"]
HEADS = [("Pvalb", "omission@familiar"), ("Pvalb", "running_corr@familiar"), ("Pvalb", "change_minus_repeat@familiar"),
         ("Pvalb", "change@familiar"), ("Sst", "omission@familiar"), ("Vip", "omission@familiar"),
         ("Vip", "omission@delta_novel"), ("Vip", "change@familiar"), ("Vip", "running_corr@familiar"),
         ("Lamp5", "change@familiar"), ("Lamp5", "change_minus_repeat@familiar"), ("Lamp5", "omission@familiar")]


def cen(a, m):
    """Center within mouse (1-D or 2-D)."""
    a = np.asarray(a, float)
    one = a.ndim == 1
    a2 = a.reshape(len(a), -1)
    o = a2 - pd.DataFrame(a2).groupby(m).transform("mean").to_numpy()
    return o[:, 0] if one else o


def cv_dr2(y, N, X, reps=5):
    """Held-out gain in R² from ridge(genes) on top of OLS(N), as a fraction of total variance."""
    out = []
    for r in range(reps):
        p0, p1 = np.zeros_like(y), np.zeros_like(y)
        for tr, te in KFold(5, shuffle=True, random_state=r).split(y):
            b = np.linalg.lstsq(N[tr], y[tr], rcond=None)[0]
            p0[te] = N[te] @ b
            mdl = RidgeCV(alphas=np.logspace(-2, 4, 30)).fit(X[tr], y[tr] - N[tr] @ b)
            p1[te] = p0[te] + mdl.predict(X[te])
        out.append((np.sum((y - p0) ** 2) - np.sum((y - p1) ** 2)) / np.sum(y ** 2))
    return float(np.mean(out))


def main():
    cells = pd.read_csv(IN / "per_cell_model_table.csv", dtype={"mouse": str})
    gsel = pd.read_csv(IN / "step5_gene_selection.csv")
    genes_by = {s: sorted(g.gene.unique()) for s, g in gsel.groupby("subclass")}
    rows = []
    for s, t in HEADS:
        genes = genes_by[s]
        d = cells[cells.subclass.eq(s)].dropna(subset=[t] + NUISANCE + genes + ["log_total_counts"]).reset_index(drop=True)
        m = d.mouse.to_numpy()
        y = cen(d[t], m)
        X = cen(d[genes], m)
        X = (X - X.mean(0)) / X.std(0)
        N1 = np.column_stack([np.ones(len(y)), cen(d[NUISANCE], m)])              # as v3: linear depth
        dz = ((d.depth_um - d.depth_um.mean()) / d.depth_um.std()).to_numpy()
        q = d.groupby("mouse").depth_um.transform(lambda v: pd.qcut(v.rank(method="first"), 5, labels=False)).astype(int)
        bins = pd.get_dummies(d.mouse + "_" + q.astype(str), drop_first=True).to_numpy(float)
        N2 = np.column_stack([N1, cen(np.column_stack([dz ** 2, dz ** 3]), m), cen(bins, m)])  # flexible depth
        N3 = np.column_stack([N2, cen(d["log_total_counts"], m)])                  # + total HCR counts
        rows.append(dict(subclass=s, target=t, n=len(y), n_genes=len(genes),
                         dR2_linear_depth=cv_dr2(y, N1, X), dR2_flex_depth=cv_dr2(y, N2, X),
                         dR2_flex_depth_totcounts=cv_dr2(y, N3, X),
                         genes_predict_depth_R2=cv_dr2(cen(d.depth_um, m), np.ones((len(y), 1)), X, reps=2)))
    res = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    res.to_csv(OUT / "depth_check.csv", index=False)
    print(res.round(3).to_string())


if __name__ == "__main__":
    main()
