"""Report of the frozen test (Goal A). -> out/orbrep.txt, data/planets/orb/verdict.parquet"""
import numpy as np, pandas as pd; O = 'programs/planets/out/'; D = 'data/planets/orb/'; a = pd.read_parquet(D + 'tab.parquet'); r = pd.read_parquet(D + 'rvtest.parquet'); N = np.load(D + 'rvnull.npy', mmap_mode='r'); r['j'] = np.arange(len(r)); old = set(pd.read_csv(O + 'candrvstack.csv').source_id); w = a.join(r, how='inner'); w['es'] = np.sqrt(w.A); w['lam'] = w.B.abs() / w.A; w['old'] = w.index.isin(old); G = np.linspace(0, 3, 301)
def stack(u):
    A, B = u.A.values, u.B.values; z = np.zeros(len(G))
    for i in range(0, len(A), 5000): x = G[:, None] * B[None, i:i + 5000]; z += (np.logaddexp(x, -x) - np.log(2) - .5 * G[:, None] ** 2 * A[None, i:i + 5000]).sum(1)
    q = np.exp(z - z.max()); q = np.cumsum(q) / q.sum(); return G[np.minimum([np.searchsorted(q, y) for y in (.5, .16, .84, .025, .975)], 300)], z[100]
def null(u): x = N[np.sort(u.j.values)]; s = np.zeros(x.shape[1]); A, B = x[..., 0].astype(float), x[..., 1].astype(float); return (np.logaddexp(B, -B) - np.log(2) - .5 * A).sum(0)
def use(u): return u[(u.es > .5) & (u.es < 10) & (u.f < 9)]
def row(lab, u, nul=True):
    v = use(u)
    if len(v) < 5: return
    q, l1 = stack(v); n = null(v) if nul else np.zeros(1); print('%-46s %5d of %5d, S/N %5.1f: lambda %.2f (%.2f to %.2f; 95%% %.2f to %.2f) ln L %8.1f, null max %8.1f' % (lab, len(v), len(u), np.sqrt(v.A.sum()), *q, l1, n.max()), flush=True); return q
def one(u): e = 1 / u.es; v = np.where((abs(u.lam - 1) < 2 * e) & (u.lam > 2 * e), 'as predicted', np.where((u.lam < 1 - 3 * e) & (u.lam < .5), 'no such motion', np.where(u.lam > 1 + 3 * e, 'larger', 'undecided'))); return pd.Series(np.where(u.es > 3, v, 'weak'), u.index)
w['one'] = one(w); PB = [0, 500, 1000, 1500, 2000, 1e6]; SB = [0, 5, 10, 20, 40, 1e5]; w['pb'] = np.digitize(w.period, PB) - 1; w['sb'] = np.digitize(w.sig, SB) - 1
if __name__ == '__main__':
    t = w[~w.old]; print('stars tested', len(t), 'scale above 9:', (t.f >= 9).sum()); print('CONTROLS'); e = pd.read_csv('data/planets/cand/art/eu.csv', low_memory=False); e = e[e.detection_type.astype(str).str.contains('Radial') & e.ra.notna()]; from scipy.spatial import cKDTree; u = lambda x, y: np.column_stack([np.cos(np.radians(y)) * np.cos(np.radians(x)), np.cos(np.radians(y)) * np.sin(np.radians(x)), np.sin(np.radians(y))]); h = cKDTree(u(e.ra.values, e.dec.values)).query(u(w.ra.values, w.dec.values))[0] < 20 / 206265
    row('AstroSpectroSB1, 5 to 150', t[(t.cls == 'SB1') & t.m2.between(5, 150)]); row('known from velocities (exoplanet.eu), all masses', w[h]); row('Orbital, sig > 40, P < 1000 d, 13 to 80', t[(t.cls == 'Orbital') & (t.sig > 40) & (t.period < 1000) & t.m2.between(13, 80)]); row('Orbital, sig > 40, P < 1000 d, 80 to 150', t[(t.cls == 'Orbital') & (t.sig > 40) & (t.period < 1000) & t.m2.between(80, 150)])
    print('GOLD SAMPLE'); g = t[t.gold]
    for x, y in ((0, 5), (5, 13), (13, 23), (23, 40), (40, 80), (80, 120)): row(f'gold {x} to {y} M_J', g[g.m2.between(x, y)])
    for i in range(5): row(f'gold P {PB[i]:.0f} to {PB[i + 1]:.0f}', g[g.pb == i])
    for lo, hi in ((13, 80), (5, 13), (80, 150)):
        print(f'\n{lo} TO {hi} M_J'); m = t[t.m2.between(lo, hi)]
        for c in ('OA strict', 'OA loose', 'Orbital', 'Poorly'):
            k = m[m.cls == c]; row(f'{c} all', k); print('    one by one (expected S/N > 3):', k.one[k.one != 'weak'].value_counts().to_dict())
            for i in range(5): row(f'{c} P {PB[i]:.0f}-{PB[i + 1]:.0f}', k[k.pb == i])
            if lo == 13 and c in ('OA strict', 'Orbital'):
                for i in range(5):
                    for j in range(5): row(f'{c} P {PB[i]:.0f}-{PB[i + 1]:.0f} sig {SB[j]:.0f}-{SB[j + 1]:.0f}', k[(k.pb == i) & (k.sb == j)], nul=False)
    w.drop(columns='j').to_parquet(D + 'verdict.parquet')
