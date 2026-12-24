"""Radius of the extra light: red dwarf templates (similar single stars) + white dwarf as black body of temperature T and equivalent radius R, 420 to 960 nm, free T. Prior free; chi2 with noise measured on single stars. Output R(T) and best T; compare with one white dwarf of the orbit's mass and with two of half the mass."""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd, rdblue as B, rdnuv as n, rdglow as W; from scipy.optimize import nnls; w = B.w; use = (w > 420) & (w < 960)
def bb(T): x = 1.43878e7 / (w * T); return 1.191043e-16 / (w * 1e-9) ** 5 / np.expm1(x) * 1e-9 * np.pi                 # W m-2 nm-1 at the surface
def fit(s, tem=40, noise=None, Ts=np.r_[np.arange(4000, 9000, 500), np.arange(9000, 20001, 1000)]):
    cr, g0, S0 = B.cr, B.g0, B.S0; v = S0[S0 != s]; r = np.abs(cr[v].values - cr[s]) if np.isfinite(cr[s]) else np.abs((B.a.phot_g_mean_mag - B.a.phot_rp_mean_mag)[v].values - (B.a.phot_g_mean_mag - B.a.phot_rp_mean_mag)[s]) * 2
    r = np.where(np.isfinite(r), r, 9) + .02 * np.abs(g0[v].values - g0[s]); v = v[np.argsort(r)[:tem]]; f = B.F[B.ix[s]]; e = np.sqrt(B.E[B.ix[s]] ** 2 + ((.01 if noise is None else noise) * f) ** 2 + (.004 * np.median(f[(w > 600) & (w < 700)])) ** 2); A = B.F[[B.ix[q] for q in v]].T; A = A / A[(w > 620) & (w < 960)].mean(0) * f[(w > 620) & (w < 960)].mean(); O = []; d = 1e3 / B.a.parallax[s] * 3.0857e16
    c0 = nnls(A[use] / e[use][:, None], f[use] / e[use])[1] ** 2
    for T in Ts: b = bb(T) * (6.957e6 / d) ** 2; c, rn = nnls(np.column_stack([A, b])[use] / e[use][:, None], f[use] / e[use]); O.append((T, rn ** 2, np.sqrt(c[-1]) * .01))      # radius in solar units
    return c0, np.array(O)
if __name__ == '__main__':
    R = pd.read_parquet(B.D + 'rdsel.parquet'); u = n.stars(B.D + 'nuv.parquet', R[['parallax', 'M2']])[['Mlim', 'MN']]; hv = [6079352901264334208, 1104168716651327488, 312030271703261440, 4271998639836225920, 2825991173989127168, 5802723506661520512, 807547967268049024, 5652543721681115776, 5218815281065491584, 5336190896173400064, 988173469736683136]; L = pd.read_csv('programs/planets/out/rdblue_light.csv').set_index('source_id'); L = L[L.hit].sort_values('x', ascending=False)
    print('light hosts first: best T, radius; one 0.55 Msun white dwarf has 0.0130')
    for s in [*L.index[:20], *hv]:
        c0, O = fit(s); k = O[:, 1].argmin(); ok = O[O[:, 1] < O[k, 1] + 4]; m = R.M2[s]; print('%20d G %.1f M2 %.2f | chi2 no white dwarf %.0f best %.0f (%d points) | T %5.0f (%5.0f to %5.0f) R %.4f (%.4f to %.4f)' % (s, B.g0[s], m, c0, O[k, 1], use.sum(), O[k, 0], ok[:, 0].min(), ok[:, 0].max(), O[k, 2], ok[:, 2].min(), ok[:, 2].max()), 'Mlim %.1f MN %.1f' % tuple(u.reindex([s]).values[0]), flush=True)
