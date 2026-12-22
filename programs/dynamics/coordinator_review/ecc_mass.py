"""Coordinator check of 'heavier dark companions are more eccentric': held-out DR4 orbits only, period matched, with and without the agent's detection weights."""
import numpy as np, pandas as pd
d = pd.read_csv('nodes/dark-companions-100pc/heldout.csv.gz'); print(d.shape, list(d.columns)); print(d.describe().T.iloc[:, [0, 1, 3, 5, 7]].round(3).to_string())
u = d[d.dark & (d.m2.between(.45, .8) | d.m2.between(.95, 2))].copy(); u['h'] = u.m2 >= .95; rng = np.random.default_rng(0); print(u.groupby('h')[['P', 'e', 'm1', 'significance', 'pd']].agg(['size', 'mean', 'median']).round(2).to_string()); print(u[u.h].sort_values('P')[['P', 'e', 'm1', 'm2', 'pd', 'significance']].round(2).to_string())
def test(u, keys, w=None, n=20000):
    g = u.groupby(keys).ngroup().values if keys else np.zeros(len(u), int); w = np.ones(len(u)) if w is None else w; h = u.h.values; e = u.e.values; f = lambda h: sum(((e[(g == k) & h] * w[(g == k) & h]).sum() - (w[(g == k) & h].sum()) * np.average(e[(g == k)], weights=w[g == k])) for k in np.unique(g)) / w[h].sum(); o = f(h); c = 0
    for _ in range(n):
        x = h.copy()
        for k in np.unique(g): i = np.flatnonzero(g == k); x[i] = h[rng.permutation(i)]
        c += f(x) >= o
    return o, (c + 1) / (n + 1)
u['pb'] = pd.cut(u.P, [2, 2.5, 3, 3.5, 4.5, 6], labels=False, include_lowest=True); u['mb'] = pd.qcut(u.m1, 3, labels=False)
for nm, k, w in (('plain', [], None), ('period matched', ['pb'], None), ('period and host mass matched', ['pb', 'mb'], None), ('period matched, detection weights', ['pb'], 1 / np.clip(u.pd.values, .1, 1))): print('%-36s excess eccentricity %.3f, p = %.4f' % (nm, *test(u, k, w)))
v = d[~d.dark & (d.m2.between(.45, .8) | d.m2.between(.95, 2))].copy(); v['h'] = v.m2 >= .95; print('control, luminous companions:', v.h.sum(), 'heavy of', len(v), 'mean e', v.groupby('h').e.mean().round(3).to_dict())
from scipy.stats import spearmanr; z = d[d.dark & d.m2.between(.45, 2)]; print('all dark companions 0.45 to 2: Spearman e against mass', spearmanr(z.m2, z.e), len(z))
