"""Goal I, question 2: near-ultraviolet test (rule in LOG 23 Dec). usage: rdnuv.py light | heavy (heavy opens it)
detected = GALEX NUV source within 3 arcsec AND brighter than the red dwarf alone can be (envelope of single red dwarfs in M_NUV against M_G)."""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd; from scipy.interpolate import RegularGridInterpolator as RGI; import rdglow as W; D = 'data/planets/hv/'; Q = float(sys.argv[2]) if len(sys.argv) > 2 else .95
NUV = np.array([np.interp(W.AG, np.log10(W.T[m][np.argsort(W.T[m][:, 48]), 48]), W.T[m][np.argsort(W.T[m][:, 48]), 41]) for m in W.MS]); mnuv = lambda m, age: RGI((W.MS, W.AG), NUV)(np.stack([np.clip(np.full_like(age, m), W.MS[0], W.MS[-1]), np.log10(np.clip(age, .021, 13.4) * 1e9)], -1))
def stars(f, S):
    a = pd.read_parquet(f); a = a[a.RAJ2000.notna()]; g = a[a.NUVmag.notna()].groupby('source_id'); o = pd.DataFrame(dict(nf=g.size(), lim=g.NUVmag.quantile(Q), near=g.sep.min())); m = a[a.NUVmag.notna() & (a.sep < 3)].sort_values('sep').drop_duplicates('source_id').set_index('source_id'); o['nuv'] = m.NUVmag; o['snuv'] = m.e_NUVmag; o['fuv'] = m.FUVmag; o['sep'] = m.sep; o['ring'] = a[a.NUVmag.notna() & a.sep.between(20, 60)].groupby('source_id').size(); o = o[o.nf > 15].join(S); o['dm'] = 5 * np.log10(o.parallax / 100); o['ext'] = 1.6 / o.parallax; o['MN'] = o.nuv + o.dm - o.ext; o['Mlim'] = o.lim + o.dm - o.ext; return o   # extinction 0.6 mag/kpc in V, times 2.6
def expect(M2, o, env, kind, tmax, n=200):                          # chance of a detection above the envelope, constant birth rate
    t = np.linspace(.05, tmax, n); P = []
    for m, L, e in zip(M2, o.Mlim, env): x = mnuv(m, t) if kind == 'wd' else mnuv(m / 2, t) - .7526; P.append((x < min(L, e)).mean())
    return np.array(P)
O = []
if __name__ == '__main__':
    g = pd.read_parquet(D + 'glow0.parquet').set_index('source_id'); g['MG'] = g.phot_g_mean_mag + 5 * np.log10(g.parallax / 100); R = pd.read_parquet(D + 'rdsel.parquet'); T = stars(D + 'nuvtrain.parquet', g[['parallax', 'MG', 'phot_g_mean_mag']]); d = T[T.nuv.notna()]
    b = np.arange(7, 14.1, .5); q = [d.MN[(d.MG - x).abs() < .5].quantile(.05) if ((d.MG - x).abs() < .5).sum() >= 8 else np.nan for x in b]; q = pd.Series(q).interpolate(limit_direction='both').values; env = lambda M: np.interp(M, b, q) - .3; T['hit'] = T.nuv.notna() & (T.MN < env(T.MG)); print('single red dwarfs', len(T), 'with NUV source', len(d), 'above envelope', T.hit.sum(), '; chance source within 3 arcsec', round(T.ring.fillna(0).sum() / len(T) * 9 / 3200, 4)); print('envelope', dict(zip(b, np.round(q - .3, 1))))
    o = stars(D + 'nuv.parquet', R[['parallax', 'MG', 'M1', 'M2', 'grp', 'period', 'eccentricity', 'phot_g_mean_mag']]); o['hit'] = o.nuv.notna() & (o.MN < env(o.MG)); null = T.hit.mean(); o = o[(o.period > 100) & ~R.wdhost.astype(bool).reindex(o.index)]; O.append(null)
    if len(sys.argv) > 3: LM = float(sys.argv[3]); env = lambda M: np.full(np.shape(M), LM); T['hit'] = T.MN < LM; o['hit'] = o.MN < LM; null = T.hit.mean(); print('RULE M_NUV <', LM, ': single red dwarfs', T.hit.sum(), 'of', len(T))
    def show(x, n):
        big = x[x.M2 > 1.33]; print('  above 1.33:', len(big), 'glowing', big.hit.sum()) if len(big) else None; x = x[x.M2 <= 1.33]
        for tm in (8, 10): print(n, 'covered', len(x), 'NUV source', x.nuv.notna().sum(), 'glowing', x.hit.sum(), '| birth over', tm, 'Gyr: one white dwarf', expect(x.M2, x, env(x.MG), 'wd', tm).sum().round(1), 'two', expect(x.M2, x, env(x.MG), '2wd', tm).sum().round(1), 'dark', round(null * len(x), 1))
    show(o[o.grp == 'LIGHT'], 'LIGHT')
    if sys.argv[1] == 'heavy':
        h = o[o.M2 > .95]; show(h, 'M2 > 0.95'); show(o[o.M2.between(.85, .95)], '0.85-0.95'); show(h[h.M2 < 1.17], '0.95-1.17'); show(h[h.M2 >= 1.17], '>= 1.17'); h = h.assign(pwd=expect(h.M2, h, env(h.MG), 'wd', 8), p2=expect(h.M2, h, env(h.MG), '2wd', 8)); print(h[['phot_g_mean_mag', 'M1', 'M2', 'eccentricity', 'lim', 'Mlim', 'nuv', 'snuv', 'fuv', 'sep', 'MN', 'hit', 'pwd', 'p2']].sort_values('M2').round(2).to_string()); h.to_csv('programs/planets/out/rdnuv%s.csv' % ('2' if len(sys.argv) > 3 else ''))
