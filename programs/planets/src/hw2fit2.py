"""1655320150095987968: one white dwarf against SDSS u, g (red dwarf locus from r - i), GALEX NUV and own orbit"""
import sys; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); import numpy as np, pandas as pd, light as L, joblib; G0, P = joblib.load('data/planets/hwd/grid.joblib'); rng = np.random.default_rng(1)
PLX, EP = 2.392, .12; U, eU, Gg, eG, r, i_, NUV, eN, K, G = 21.41, .11, 19.888, .02, 18.724, 17.526, 21.93, .32, 14.491, 18.248; CO = [-.642, -.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
B = np.load('data/planets/hwd/hw2A.npy'); A_ = np.log(B[:, 0]); lo, me, hi = np.percentile(A_, [16, 50, 84]); me = np.log(.8307); print('A 0.83, minus %.3f plus %.3f in ln' % (me - lo, hi - me))
def lnp(p, orb=True, light=True):
    m, l, plx, gr, ug = p
    if not (.45 < m < 1.36 and 3.75 < l < 4.7 and 1.8 < plx < 3): return -np.inf
    g_ = P if m > 1.1 else G0; D = 5 * np.log10(100 / plx); w = {b: float(g_[b]((m, l))) + D + a for b, a in (('u', .1), ('g', .07), ('G', .05), ('NUV', .15))}
    if not np.isfinite(sum(w.values())): return -np.inf
    wr = w['g'] + .15; rh = -2.5 * np.log10(max(10 ** (-.4 * r) - 10 ** (-.4 * wr), 1e-12)); gh = rh + gr; uh = gh + ug; o = 0.
    if light: o -= .5 * (((L.add(w['g'], gh) - Gg) / eG) ** 2 + ((L.add(w['u'], uh) - U) / eU) ** 2 + ((w['NUV'] - NUV) / eN) ** 2)
    M1 = 10 ** sum(z * (K + 5 * np.log10(plx / 100) - 7.5) ** k for k, z in enumerate(CO)); f = 10 ** (-.4 * (w['G'] - G))
    if orb: x = np.log(max(L.pull(m, M1, f), 1e-3)) + np.log(2.392 / plx) * 0 - me; o -= .5 * (x / ((hi - me) if x > 0 else (me - lo))) ** 2
    return o - .5 * ((plx - PLX) / EP) ** 2 - .5 * ((gr - 1.43) / .06) ** 2 - .5 * ((ug - 2.61) / .14) ** 2
def run(N=40000, **k):
    q = np.array([1.05, 4.06, 2.39, 1.47, 2.65]); l = lnp(q, **k); V = np.diag([.05, .02, .08, .03, .1]) ** 2; R = []
    for n in range(N):
        if n in (3000, 8000): V = np.cov(np.array(R[-2500:])[:, :5].T) + 1e-8 * np.eye(5)
        p = rng.multivariate_normal(q, V * .9); x = lnp(p, **k)
        if np.log(rng.random()) < x - l: q, l = p, x
        R.append(np.r_[q, l])
    return np.array(R[10000:])
pc = lambda x: '%.2f (68%% %.2f to %.2f, 95%% %.2f to %.2f)' % tuple(np.percentile(x, [50, 16, 84, 2.5, 97.5]))
for nm, k in (('light only', dict(orb=False)), ('light and orbit', {}), ('orbit and parallax only', dict(light=False))): R = run(**k); print(nm, ': mass', pc(R[:, 0]), 'T', pc(10 ** R[:, 1]), 'best lnL %.1f' % R[:, 5].max())
R = run(); J = R[::100]; print('cooling age', pc([10 ** (P if a[0] > 1.1 else G0)['age']((a[0], a[1])) / 1e9 for a in J])); print('no white dwarf: chi2 g %.0f, u %.0f' % ((( r + 1.43 - Gg) / np.hypot(.06, .02)) ** 2, ((Gg + 2.61 - U) / np.hypot(.14, .11)) ** 2)); print('host mass', 10 ** sum(z * (K + 5 * np.log10(PLX / 100) - 7.5) ** k for k, z in enumerate(CO)))
