"""Two panels in the paper's style: Vip's rise by stage (Fig. 4d) and Sst cells by coupling to Vip (Fig. S3).
Reads paper/*.csv written by paper_numbers.py. Run: python paper_figures.py"""
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, pandas as pd
D = Path(__file__).resolve().parent / 'paper'
GREEN, ORANGE, TEXT, TEXT2, MOUSE, GRID = '#00b894', '#f47230', '#191919', '#666666', '#b8b8b8', '#e6e6e6'
plt.rcParams.update({'savefig.dpi': 300, 'savefig.bbox': 'tight', 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': TEXT2,
    'axes.labelcolor': TEXT, 'xtick.color': TEXT2, 'ytick.color': TEXT2, 'axes.titlesize': 10, 'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8,
    'axes.titleweight': 'bold', 'axes.titlecolor': TEXT, 'font.size': 9, 'axes.grid': True, 'axes.grid.axis': 'y', 'grid.color': GRID, 'grid.linewidth': .6, 'axes.axisbelow': True})
def save(fig, name):
    for e in ('png', 'pdf'): fig.savefig(D / 'figures' / f'{name}.{e}')
def bracket(ax, a, b, y, text, bold=True):
    ax.plot([a, b], [y, y], color=TEXT if bold else TEXT2, lw=1); ax.text((a + b) / 2, y + .12, text, ha='center', va='bottom', fontsize=7.5, fontweight='bold' if bold else None, color=TEXT if bold else TEXT2)

t = pd.read_csv(D / 'ramp_by_mouse.csv', dtype={'mouse': str}); v = t[t.subclass == 'Vip'].set_index('mouse')
cols = ['flashed_gratings', 'first_image_day', 'imagesA_early', 'imagesA_late', 'familiar_A', 'novel_B_first', 'novel_B_repeat']
lab = ['Gratings, flashed\n(before any image)', 'Images, first day', 'Early training (T3)', 'Late training (T4–T5)', 'Familiar A', 'B, 1st exposure', 'Later B sessions']
def rise(cols, lab, brackets, name, width, divider=False):
    y = v[cols].to_numpy(float) * 1e3; x = np.arange(len(cols)); fig, ax = plt.subplots(figsize=(width, 3.1))
    for r in y: ok = np.isfinite(r); ax.plot(x[ok], r[ok], '-o', color=MOUSE, lw=1, ms=3)
    ax.plot(x, np.nanmean(y, 0), '-o', color=GREEN, lw=2.6, ms=7, mec='white', mew=1); ax.axhline(0, color=TEXT2, lw=.8)
    if divider: ax.plot([.5, .5], [-2.6, 6.9], color='#dddddd', lw=2)
    for a, b, h, s in brackets: bracket(ax, a, b, h, s)
    ax.set_xticks(x, lab, rotation=30, ha='right'); ax.set_ylim(-2.6, 9.6); ax.set_ylabel('rise before each image\n(events × 10⁻³)')
    ax.set_title("Vip's rise before each image\n(green = mean; gray = mice)", loc='left'); save(fig, name); plt.close(fig)
rise(cols, lab, ((0, 1, 7.3, '5/5, q = 0.023'), (2, 3, 7.3, '6/6, q = 0.020'), (3, 5, 8.4, '5/5, q = 0.023'), (5, 6, 7.3, '5/5, q = 0.023')), 'fig4_vip_rise_by_stage', 5.6, True)
rise(cols[2:], lab[2:], ((0, 1, 7.3, '6/6, q = 0.020'), (1, 3, 8.4, '5/5, q = 0.023'), (3, 4, 7.3, '5/5, q = 0.023')), 'fig4_vip_rise_by_stage_without_gratings', 4.3)

r = pd.read_csv(D / 'sst_ratio_by_mouse.csv', index_col=0); q = pd.read_csv(D / 'sst_coupling_tests.csv').set_index('test')
fig, ax = plt.subplots(figsize=(3.5, 3.1)); x = np.arange(3)
for m in r.to_numpy(float): ax.plot(x, m, '-o', color=MOUSE, lw=1, ms=3)
ax.plot(x, 2 ** np.log2(r).mean().to_numpy(), '-o', color=ORANGE, lw=2.6, ms=7, mec='white', mew=1); ax.axhline(1, color=TEXT2, lw=.8)
ax.set_yscale('log', base=2); ax.set_yticks([.5, 1, 2], ['0.5', '1', '2']); ax.minorticks_off(); ax.set_ylim(.38, 2.9)
for i, k in enumerate(('opposed third', 'middle third', 'coupled third')):
    n = int(max(q.n_pos[k], q.n[k] - q.n_pos[k])); ax.text(i, 2.25, f"{n}/{int(q.n[k])}\nq = {q.q[k]:.3f}" if q.q[k] < .1 else f"{n}/{int(q.n[k])}\nq = {q.q[k]:.2f}", ha='center', fontsize=7.5, fontweight='bold' if q.q[k] < .05 else None, color=TEXT if q.q[k] < .05 else TEXT2)
ax.set_xticks(x, ['most opposed\nto Vip', 'middle', 'most correlated\nwith Vip']); ax.set_xlim(-.35, 2.35); ax.set_ylabel('response to familiar ÷ novel images')
ax.set_title('Sst neurons, by correlation with Vip\n(orange = mean; gray = mice)', loc='left'); save(fig, 'figS3_sst_coupling_familiarity'); plt.close(fig)
