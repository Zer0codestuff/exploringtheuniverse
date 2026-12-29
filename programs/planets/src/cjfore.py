"""FORECAST, goal 'missing cold Jupiters': only injections and counts of usable stars are read, no detections. 2,706 FGK stars within 40 pc."""
import numpy as np, pandas as pd; from scipy.stats import poisson
O = 'programs/planets/out/'; b = pd.read_parquet(O + 'fgk_b.parquet', columns=['sid', 'S', 'rms1', 'se', 'n', 'mu', 'beta', 'M']); u = b[b.S.notna() & (b.rms1 < 2.2 * b.se) & (b.n >= 22)].drop_duplicates('sid').set_index('sid'); I = pd.read_parquet(O + 'fgk_inj.parquet'); I = I[I.sid.isin(u.index)]; I['lfv'] = np.log10(np.maximum(-np.expm1(-np.exp(-(I.S - I.sid.map(u.mu)) / I.sid.map(u.beta))), 1e-99)); T = len(u)
w = I.m ** -.3; print('usable', T, 'injections', len(I))
def C(P0, P1, m0, m1, acc=15, box=True):
    i = I.P.between(P0, P1) & I.m.between(m0, m1); k = (I.S > 22) & (I.Sacc > acc) & (I.lfv < -3) & (I.rr < 2.2); k = k & I.Pf.between(P0, P1) & I.mf.between(m0, m1) if box else k & i; return w[k].sum() / w[i].sum()
for nm, a in (('DPAC box 365 to 3000 d, 1 to 20', (365.25, 3000, 1, 20)), ('365 to 2000 d, 1 to 20', (365.25, 2000, 1, 20)), ('365 to 2000 d, 3 to 20', (365.25, 2000, 3, 20)), ('true Jupiters 1900 to 6000 d, 1 to 13', (1900, 6000, 1, 13)), ('1900 to 6000 d, 3 to 20', (1900, 6000, 3, 20))):
    c, c1, c2 = C(*a), C(*a, box=False), C(*a, acc=-9, box=False); print('%-40s completeness %.2f (inside box, orbit needed); %.2f (any box); %.2f (S > 22 only, curved path is enough)' % (nm, c, c1, c2))
c = C(365.25, 3000, 1, 20); lo, hi = .0208 * T * c, .054 * T * c; print('DPAC box: expected detections %.0f if 2.08%%, %.0f if 5.40%%; distance %.1f sigma' % (lo, hi, (hi - lo) / np.sqrt(lo)), '; chance that 5.4%% gives a count as low as the 2.08%% median: %.0e' % poisson.cdf(round(lo), hi))
for f in (.0208, .03, .04, .054): k = f * T * c; print('   true rate %.1f%%: measured to +- %.1f%% (counting)' % (100 * f, 100 * np.sqrt(k) / T / c))
