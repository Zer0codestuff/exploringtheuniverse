"""White dwarf light in Gaia BP/RP spectra: star = mix of the most similar single red dwarfs + black body (T, radius); null = every single red dwarf fitted with the others of its group -> out/rdxp.csv"""
import numpy as np, pandas as pd; from scipy.optimize import nnls; D = 'data/planets/hv/'; z = np.load(D + 'xpcal.npz'); w, F, E = z['w'], z['f'], z['e']; ix = {s: i for i, s in enumerate(z['id'])}; L = pd.read_csv(D + 'xplist.csv'); a = pd.read_parquet(D + 'glow.parquet').set_index('source_id'); k = (w > 390) & (w < 960); TT = np.arange(4500, 25001, 500)
def bb(T): x = w * 1e-9; return 2 * 6.626e-34 * 2.998e8 ** 2 / x ** 5 / np.expm1(6.626e-34 * 2.998e8 / x / 1.381e-23 / T) * 1e-9 * np.pi        # W m-2 nm-1 at the surface
def go(s, ref):
    f, e = F[ix[s]], np.hypot(E[ix[s]], .012 * F[ix[s]]); A = np.array([F[ix[r]] for r in ref]).T; A = A / A[k].mean(0) * f[k].mean(); y = f[k] / e[k]; X = A[k] / e[k][:, None]; c0, r0 = nnls(X, y); best = (r0 ** 2, 0, 0, 0)
    for T in TT:
        b = bb(T); sc = f[k].mean() / b[k].mean(); c, r = nnls(np.c_[X, b[k] * sc / e[k]], y)
        if r ** 2 < best[0]: best = (r ** 2, T, c[-1] * sc, c[-1] * sc * b[(w > 420) & (w < 480)].mean() / f[(w > 420) & (w < 480)].mean())
    d = 1000 / a.parallax[s] * 3.0857e16; return dict(source_id=s, chi0=r0 ** 2, gain=r0 ** 2 - best[0], T=best[1], R=np.sqrt(best[2]) * d / 6.957e8, blue=best[3], nref=len(ref))
O = []; sing = L[(L.what == 'single') & L.source_id.isin(ix)].drop_duplicates('source_id'); S0 = sing.source_id.values; a['c'] = a.phot_bp_mean_mag - a.phot_rp_mean_mag; NEAR = 60
def ref(s, own=()): v = S0[~np.isin(S0, own)]; r = np.abs(a.phot_rp_mean_mag[v].values - a.k_m[v].values - (a.phot_rp_mean_mag[s] - a.k_m[s])); g = a.phot_g_mean_mag[v].values; r = np.where(np.isfinite(r), r, 9) + .02 * np.abs(g - a.phot_g_mean_mag[s]); return v[np.argsort(r)[:NEAR]]
for s in S0: O.append(dict(what='single', **go(s, ref(s, (s,)))))
for x in ('heavy', 'light_glow', 'light_dark'):
    for s in L[(L.what == x) & L.source_id.isin(ix)].source_id.drop_duplicates(): O.append(dict(what=x, **go(s, ref(s))))
o = pd.DataFrame(O); o.to_csv('programs/planets/out/rdxp.csv', index=False); n = o[o.what == 'single']; print(o.assign(g=o.gain / o.chi0).groupby('what').g.describe(percentiles=[.5, .9, .98]).round(3)); h = o[o.what != 'single'].copy(); h['p'] = [(n.gain / n.chi0 >= x).mean() for x in h.gain / h.chi0]; g = pd.read_parquet(D + 'glow_heavy_wd.parquet').set_index('source_id'); h = h.set_index('source_id').join(g[['M2', 'q', 'up']]); h['glow'] = h.q > h.up; l = pd.read_parquet(D + 'rdsel.parquet').M2; h['M2'] = l.reindex(h.index); print(h.sort_values(['what', 'p'])[['what', 'M2', 'chi0', 'gain', 'T', 'R', 'blue', 'p', 'glow']].groupby('what').head(28).round(4).to_string())
