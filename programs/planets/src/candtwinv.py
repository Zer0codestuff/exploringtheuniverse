"""Twins against the DR4 line broadening: what two similar stars on each of these orbits would show, and how many of the planets can be twins. Broadening of a blended pair: b^2 = b0^2 + k^2 4 f(1-f) <v^2>, v = velocity difference along the line of sight averaged over the orbit; k is measured on known pairs. -> out/candtwinv.csv"""
import sys; sys.path.insert(0, 'programs/planets/src'); import numpy as np, pandas as pd; from scipy.spatial import cKDTree; from scipy.stats import gaussian_kde; from candeval import share; D = 'data/planets/cand/'; O = 'programs/planets/out/'; rng = np.random.default_rng(0)
w = pd.read_parquet(O + 'candfinal.parquet'); R = pd.read_parquet(D + 'rvcat.parquet'); M = pd.read_parquet(D + 'match.parquet'); w = w.join(R[['vbroad', 'vbroad_error', 'grvs_mag']]); c = R.loc[M.source_id.unique()]; c = c[np.isfinite(c.vbroad + c.bp_rp + c.grvs_mag)]; f = lambda x: np.column_stack([x.grvs_mag / .3, x.bp_rp / .1]); t = cKDTree(f(c))
w = w[np.isfinite(w.vbroad + w.grvs_mag + w.bp_rp)]; NB = c.vbroad.values[t.query(f(w), k=60)[1]]                              # 60 quiet stars like each host: the distribution of the broadening of single stars
M_ = np.linspace(0, 2 * np.pi, 400, endpoint=False)
def rms(r):
    E = M_ + r.eccentricity * np.sin(M_)
    for _ in range(40): E = E - (E - r.eccentricity * np.sin(E) - M_) / (1 - r.eccentricity * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + r.eccentricity) * np.sin(E / 2), np.sqrt(1 - r.eccentricity) * np.cos(E / 2)); om = np.radians(r.arg_periastron); m = r.m1 if np.isfinite(r.m1) else .9; K = 29.785 * ((1.75 if m > .6 else 1.9) * m / (r.period / 365.25)) ** (1 / 3) * np.sin(np.radians(r.inclination)) / np.sqrt(1 - r.eccentricity ** 2); v = K * (np.cos(nu + om) + r.eccentricity * np.cos(om)); return np.sqrt((v ** 2).mean())
w['v'] = [rms(r) for r in w.itertuples()]; ff = np.clip(4 * w.xT / w.equal.clip(lower=.1) * .25, .3, 1).fillna(.95).values
def lnl(i, k): b = np.sqrt(NB[i] ** 2 + k ** 2 * ff[i] * w.v.values[i] ** 2); h = .12; x = np.log(w.vbroad.values[i]); g = lambda y: np.exp(-.5 * ((x - np.log(y)) / h) ** 2).mean() / h; return np.log((g(b) + 1e-3) / (g(NB[i]) + 1e-3))
P = np.where((w.verdict == 'pair') | w.comments.astype(str).str.startswith('SB2'))[0]; ks = np.linspace(0, 4, 81); L = np.array([sum(lnl(i, k) for i in P) for k in ks]); kb = ks[L.argmax()]; ok = ks[L > L.max() - .5]; print('pairs seen in the images or marked double-lined with a broadening:', len(P), '| k = %.2f (%.2f to %.2f), ln ratio over single stars %.1f' % (kb, ok[0], ok[-1], L.max()))
w['lv'] = [lnl(i, kb) for i in range(len(w))]; w['b_twin'] = [np.median(np.sqrt(NB[i] ** 2 + kb ** 2 * ff[i] * w.v.values[i] ** 2)) for i in range(len(w))]; w['b_single'] = np.median(NB, 1)
s = (w.verdict == 'single') & (w.orbit_ok == 'yes') & (w.mp < 13)
for lab, k in (('planets that pass', s), ('all likely', w.pexo > .5), ('p 0.05 to 0.5', w.pexo.between(.05, .5)), ('image pairs', w.verdict == 'pair')): u = w[k]; F = share(u.lv.values); print('%-18s n %4d broadening median %.1f km/s, quiet stars %.1f, twins would have %.1f | twin share %.3f (95%% %.3f to %.3f)' % (lab, len(u), u.vbroad.median(), u.b_single.median(), u.b_twin.median(), F[0], F[3], F[4]))
def lnv(x, NBi, B): g = lambda y: np.exp(-.5 * ((np.log(x)[:, None] - np.log(y)) / .12) ** 2).mean(1) / .12; return np.log((g(B) + 1e-3) / (g(NBi) + 1e-3))
for lab, k in (('all likely', w.pexo > .5), ('planets that pass', s)):   # injection: a known share of the stars gets the broadening of a twin on its own orbit
    k = np.where(k)[0]; n_ = NB[k]; ex = (kb ** 2 * ff[k] * w.v.values[k] ** 2)[:, None]; B = np.sqrt(n_ ** 2 + ex)
    for q in (0., .02, .05, .13, .3):
        F = []
        for _ in range(40): x0 = n_[np.arange(len(k)), rng.integers(0, 60, len(k))]; tw = rng.random(len(k)) < q; F.append(share(lnv(np.where(tw, np.sqrt(x0 ** 2 + ex[:, 0]), x0), n_, B))[[0, 4]])
        F = np.array(F); print('  injected twin share in "%s" %.2f: recovered %.3f +- %.3f, 95%% upper limit above the truth in %d of 40' % (lab, q, F[:, 0].mean(), F[:, 0].std(), (F[:, 1] > q).sum()))
w[['vbroad', 'b_single', 'b_twin', 'v', 'lv']].to_csv(O + 'candtwinv.csv')
