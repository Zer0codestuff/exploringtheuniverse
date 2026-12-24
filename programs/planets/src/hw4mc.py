import sys; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); import fourth as F4, numpy as np, pandas as pd; from multiprocessing import Pool
b = pd.read_parquet('data/planets/hwd/epochs.parquet'); z = np.load('data/planets/hwd/orbit.npz'); o = (float(z['P']), float(z['e']), float(z['ph'])); j = float(z['j']); import light as L; r = L.orbit(b, o, j); b = b[abs(r['res']) < 6 * 1.4826 * np.median(abs(r['res']))].reset_index(drop=True); c0 = F4.fit(b, b.w.values, j, [o]); print('chi2', c0, flush=True)
print({R: round(F4.still(b, j, o, c0, R), 1) for R in (50, 60, 75, 90, 120, 200, 300)}, flush=True)
def f(k): return F4.orbits(b, j, o, c0, 100, np.random.default_rng(k))
with Pool(3) as p: R = np.concatenate(p.map(f, range(6)))
np.save('data/planets/hwd/mc4.npy', R)
for lim in (4, 9, 16): k = R[:, 2] < lim; print('chi2 rise below', lim, ':', k.mean().round(3), 'of', len(R), 'arrangements; distances', np.percentile(R[k, 0], [0, 50, 100]).round(1) if k.any() else '', 'projected mas', np.percentile(R[k, 1], [0, 50, 100]).round(0) if k.any() else '')
for lo, hi in ((13, 15), (15, 20), (20, 30), (30, 60)): k = (R[:, 0] > lo) & (R[:, 0] < hi); print(lo, hi, 'au: survive (9)', (R[k, 2] < 9).mean().round(3), k.sum())
print('best', R[R[:, 2].argsort()[:6]].round(2))
