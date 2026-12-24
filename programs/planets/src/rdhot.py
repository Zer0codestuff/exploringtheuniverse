"""The wide white dwarf next to 312030271703261440: temperature, mass, cooling age from G, BP, RP, parallax (hydrogen grid)."""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, rdglow as W; from scipy.interpolate import RegularGridInterpolator as RGI
la = W.AG; m = np.linspace(.35, 1.3, 96); M, A = np.meshgrid(m, la, indexing='ij'); g = W.wd(M.ravel(), A.ravel()); g = {k: v.reshape(M.shape) for k, v in g.items()}
TT = np.array([np.interp(la, np.log10(W.T[k][np.argsort(W.T[k][:, 48]), 48].clip(1)), W.T[k][np.argsort(W.T[k][:, 48]), 0]) for k in W.MS]); T = RGI((W.MS, la), TT)(np.stack([M.clip(W.MS[0], W.MS[-1]), A], -1))
def fit(obs, plx, eplx, ext=.05):
    dm = 5 * np.log10(plx / 100); c = sum(((o + dm - k * ext - g[b]) / np.hypot(e, .02)) ** 2 for b, o, e, k in obs); e2 = (2.17 * eplx / plx) ** 2; p = np.exp(-.5 * (c - c.min())) * 10 ** la; p /= p.sum(); q = lambda z: [float(np.sort(z.ravel())[np.searchsorted(np.cumsum(p.ravel()[np.argsort(z.ravel())]), y)]) for y in (.5, .16, .84)]; i = np.unravel_index(c.argmin(), c.shape); print('ext %.2f chi2 %.1f T %s mass %s cooling Gyr %s' % (ext, c.min(), np.round(q(T), 0), np.round(q(M), 2), np.round(10 ** np.array(q(A)) / 1e9, 2)))
for x in (0, .05, .1): fit([('G', 18.1326, .01, .84), ('BP', 18.0975, .02, 1.07), ('RP', 18.1577, .02, .62)], 6.0623, .035, x)
