"""Per-mouse values and tests behind Section 4.3 (second paragraph), Fig. 4d, the Sst coupling result in Section 4.4 and
Fig. S3. Reads the saved tables in this folder and in vip_sst/results. Run from anywhere: python paper_numbers.py"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
HERE = Path(__file__).resolve().parent
VIP_SST = HERE.parent / 'results'
Q, OUT = HERE / 'output', HERE / 'paper'

def across(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return len(v), v.mean(), int((v > 0).sum()), stats.ttest_1samp(v, 0).pvalue
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n); m = 1.0
    for i in range(n - 1, -1, -1):
        m = min(m, p[o[i]] * n / (i + 1)); q[o[i]] = m
    return q
def line(name, v, scale=1.0):
    n, mean, k, p = across(v); print(f'{name:58s} n={n} mean={mean*scale:+.2f} above zero={k}/{n} p={p:.4f}')

# 1. Vip's rise before each image, by stage (events), with the flashed-grating sessions that came before any image
m = pd.read_csv(VIP_SST / 'responses_measures.csv', dtype={'mouse': str})
m = m[(m.signal == 'events') & (m.measure == 'ramp')]
s = pd.read_csv(Q / 'q1_sessions.csv', dtype={'mouse': str}); s = s[s.signal == 'events'].sort_values('date')
grat = s[s.label.isin(['G1', 'G2'])].groupby(['subclass', 'mouse']).ramp.last()       # last flashed-grating session
first = s[s.label == 'A1'].groupby(['subclass', 'mouse']).ramp.mean()                  # first day of images
order = ['flashed_gratings', 'imagesA_early', 'imagesA_late', 'familiar_A', 'novel_B_first', 'novel_B_repeat']
tab = m.pivot_table(index=['subclass', 'mouse'], columns='stage', values='value')
tab['flashed_gratings'] = grat; tab['first_image_day'] = first
tab = tab.loc[['Vip', 'Sst'], order + ['first_image_day']]; tab.to_csv(OUT / 'ramp_by_mouse.csv')
print('1. Rise before each image, events x1e-3'); print((tab.loc['Vip'] * 1e3).round(2).to_string()); v = tab.loc['Vip']
for a in order + ['first_image_day']: line(f'Vip {a} > 0', v[a], 1e3)
for a, b in (('flashed_gratings', 'imagesA_early'), ('flashed_gratings', 'first_image_day'), ('imagesA_early', 'imagesA_late'), ('first_image_day', 'imagesA_late'),
             ('imagesA_late', 'novel_B_first'), ('novel_B_first', 'novel_B_repeat'), ('flashed_gratings', 'imagesA_late')): line(f'Vip {a} -> {b}', v[b] - v[a], 1e3)
t = pd.read_csv(Q / 'q1_tests.csv'); t = t[(t.signal == 'events') & t.p.notna()].copy(); t['q'] = bh(t.p)
print(t[(t.subclass == 'Vip') & (t.measure == 'ramp') & t.test.isin(['G_last', 'A1 - G_last', 'late - A1', 'B1 - famA'])][['test', 'n_mice', 'n_pos', 'mean', 'p', 'q']].to_string(index=False), f'\n(BH over the {len(t)} event tests in q1_tests.csv)')

# 2. The step after a passive grating ends (no task)
p = pd.read_csv(Q / 'q5_passive.csv', dtype={'mouse': str}); p = p[p.block != 'all']
g = p.groupby(['mouse', 'subclass', 'block']).off_step.mean().reset_index()
r = pd.DataFrame([(c, b, *across(d.off_step)) for (c, b), d in g.groupby(['subclass', 'block'])], columns='subclass block n mean n_pos p'.split()); r['q'] = bh(r.p)
print('\n2. Step after a passive grating ends, events'); print(r.assign(mean=(r['mean'] * 1e3).round(2)).to_string(index=False)); r.to_csv(OUT / 'passive_step.csv', index=False)

# 3. Sst cells: coupling to Vip against the change with familiarity (raw fluorescence, whole-recording divisor)
c = pd.read_csv(Q / 'q31_sst_cells.csv'); coupling = pd.read_csv(VIP_SST / 'coupling_cells.csv')
c = c[(c.subclass == 'Sst') & (c.signal == 'raw_all')]
c = c.pivot_table(index=['mouse', 'cell_uid', 'set'], columns='group', values='all', aggfunc='mean').dropna(subset=['novel', 'familiar']).reset_index()
c = c.groupby(['mouse', 'cell_uid'])[['novel', 'familiar']].mean().reset_index()
c = c.merge(coupling[coupling.subclass == 'Sst'][['cell_uid', 'r_vip']], on='cell_uid'); c = c[c.groupby('mouse').cell_uid.transform('size') >= 8].copy()
c['third'] = c.groupby('mouse').r_vip.transform(lambda x: pd.qcut(x.rank(method='first'), 3, labels=[0, 1, 2]).astype(int))
c['change'] = c.familiar - c.novel; c.to_csv(OUT / 'sst_coupling_cells.csv', index=False)
print('\n3. Sst cells', len(c), 'in', c.mouse.nunique(), 'mice')
rho = c.groupby('mouse').apply(lambda d: stats.spearmanr(d.r_vip, d.change)[0], include_groups=False); print(rho.round(2).to_dict()); line('Spearman, coupling vs change', rho)
w = c.pivot_table(index='mouse', columns='third', values=['novel', 'familiar']); ratio = w['familiar'] / w['novel']; ratio.to_csv(OUT / 'sst_ratio_by_mouse.csv'); print(ratio.round(2).to_string())
a = c.groupby('third')[['novel', 'familiar']].mean(); print('pooled ratio by third', (a.familiar / a.novel).round(2).to_dict())
K = {"rho, coupling vs change": rho, "opposed third": np.log2(ratio[0]), "middle third": np.log2(ratio[1]), "coupled third": np.log2(ratio[2]), "opposed minus coupled": np.log2(ratio[0]) - np.log2(ratio[2])}
R = pd.DataFrame([(k, *across(x)) for k, x in K.items()], columns="test n mean n_pos p".split()); R["q"] = bh(R.p); R.to_csv(OUT / "sst_coupling_tests.csv", index=False); print(R.round(4).to_string(index=False), "\n(log2 of familiar over novel; BH over these five tests)")
