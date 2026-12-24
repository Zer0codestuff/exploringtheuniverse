"""own epoch fit of 1655320150095987968, then mass of the hidden star with this orbit"""
import sys; sys.path.insert(0, '.'); sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); import numpy as np, light as L; from gdr4 import epochs; rng = np.random.default_rng(1); i = 1655320150095987968
b = epochs.load(i); b = b.rename(columns={'fw': 'fp'}).sort_values('t').reset_index(drop=True); F = []
for P in (1300, 1500, 1727, 2000, 2400):
    for e in (.3, .6, .8):
        for ph in np.arange(0, 1, .125):
            try: z = L.orbit(b, (P, e, ph), .15); F.append((np.minimum((z['res'] / np.hypot(b.s, .15)) ** 2, 25).sum(), z))
            except Exception: pass
F.sort(key=lambda z: z[0]); f = F[0][1]; print('best chi2', [(round(a, 1), round(z['P']), round(z['e'], 2)) for a, z in F[:6]]); k = abs(f['res']) < 5 * max(1.4826 * np.median(abs(f['res'])), .3); b = b[k].reset_index(drop=True); j = next(x for x in np.arange(0, 2, .01) if np.mean((f['res'][k] / np.hypot(b.s, x)) ** 2) < 1); f = L.orbit(b, (f['P'], f['e'], f['ph']), j); print('kept', k.sum(), 'jitter', j, {q: f[q] for q in f if q not in ('res', 'lin')}); print('linear', f['lin'].round(3))
g = np.r_[0, np.cumsum(np.diff(b.t) * 365.25 > 1)]; n = g.max() + 1; B = []
for _ in range(150):
    try: B.append(L.orbit(b, (f['P'], f['e'], f['ph']), j, np.bincount(rng.integers(0, n, n), minlength=n)[g] + 1e-9))
    except Exception: pass
print('visits', n); [print(q, round(f[q], 3), '95%', np.percentile([x[q] for x in B], [2.5, 16, 50, 84, 97.5]).round(3)) for q in ('P', 'e', 'A')]; print('parallax', f['lin'][4], np.std([x['lin'][4] for x in B])); np.save('data/planets/hwd/hw2A.npy', [[x['A'], x['lin'][4]] for x in B])
