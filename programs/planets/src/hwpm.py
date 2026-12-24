"""Motion of the pair against the wide white dwarf with the period free, chance of more than the escape speed, and what single-star fits of the same epochs give"""
import sys; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); import light as L, numpy as np, pandas as pd; rng = np.random.default_rng(4); z = np.load('data/planets/hwd/pm.npz'); bs, f = z['bs'], z['f']; k = 4.74047 / 6.0623
C = np.array([[.0416 ** 2, .2354 * .0416 * .0496], [.2354 * .0416 * .0496, .0496 ** 2]]); w = rng.multivariate_normal([49.6365, .6274], C, 20000); p = bs[rng.integers(0, len(bs), 20000)]; v = k * np.hypot(*(p - w).T); d = (f - [49.6365, .6274]); c = np.cov((p - w).T); u = d / np.hypot(*d)
print('own fit, P free: difference %.2f %.2f mas/yr, %.2f +- %.2f km/s; 99%% below %.2f; share above 2.1 km/s: %.5f; above 1.5: %.4f' % (*d, k * np.hypot(*d), k * np.sqrt(u @ c @ u), np.quantile(v, .99), (v > 2.1).mean(), (v > 1.5).mean()))
D = np.array([49.480 - 49.6365, 1.8084 - .6274]); C4 = np.array([[.10382 ** 2, -.8318 * .10382 * .067806], [-.8318 * .10382 * .067806, .067806 ** 2]]) + C; u = D / np.hypot(*D); print('DR4 orbit solution: %.2f %.2f mas/yr, %.2f +- %.2f km/s' % (*D, k * np.hypot(*D), k * np.sqrt(u @ C4 @ u)), 'chance above 2.1 km/s', (k * np.hypot(*(rng.multivariate_normal(D, C4, 200000)).T) > 2.1).mean())
b = pd.read_parquet('data/planets/hwd/epochs.parquet'); s, c_, t = np.sin(b.th.values), np.cos(b.th.values), b.t.values; X = np.column_stack([s, c_, t * s, t * c_, b.fp])
for n, m in (('DR3 period (until 2017-05-28)', t < -.1), ('DR4 period', t > -2.6)):
    y = b.w.values; W = np.ones(len(b)) * m
    for _ in range(20): q = np.linalg.lstsq(X * W[:, None] ** .5, y * W ** .5, rcond=None)[0]; r = y - X @ q; W = m / (1 + (r / (2 * 1.48 * np.median(abs(r[m])))) ** 2)
    print('single star fit of the epochs,', n, 'proper motion %.1f %.1f, parallax %.1f' % (*q[2:4], q[4]))
print('archive: DR3 51.74 -8.94 (plx 6.70), DR4 single star 46.84 4.06 (plx 8.13)')
