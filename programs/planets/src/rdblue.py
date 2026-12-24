"""Goal I, question 2, new statistic: white dwarf light in BP/RP spectra. Red part (620 to 960 nm) fitted with 40 similar single red dwarfs; blends thrown out; blue rest (430 to 545 nm) in units of its scatter among single stars.
usage: rdblue.py control | heavy. Expected = cooling models (g band) at the distance of the star, against its own noise."""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd; from scipy.optimize import nnls; import rdglow as W; D = 'data/planets/hv/'
z = [np.load(D + f) for f in ('xpcal.npz', 'xpcal2.npz')]; w = z[0]['w']; ID = np.concatenate([x['id'] for x in z]); F, E = np.concatenate([x['f'] for x in z]), np.concatenate([x['e'] for x in z]); ix = {s: i for i, s in enumerate(ID)}; L = pd.concat([pd.read_csv(D + 'xplist.csv'), pd.read_csv(D + 'xplist2.csv')]).drop_duplicates(['source_id', 'what']); L = L[L.source_id.isin(ix)]; a = pd.read_parquet(D + 'glow.parquet').set_index('source_id'); a = a[~a.index.duplicated()]; S = pd.read_parquet(D + 'rdsel.parquet'); red = (w > 620) & (w < 960); BL = [(430, 470), (470, 510), (510, 545)]; blue = (w > 430) & (w < 545)
S0 = L[L.what == 'single'].source_id.unique(); S0 = S0[np.isin(S0, a.index)]; cr = (a.phot_rp_mean_mag - a.k_m); g0 = a.phot_g_mean_mag; crs, gs = cr[S0].values, g0[S0].values
def one(s):
    v = S0[S0 != s]; r = np.abs(cr[v].values - cr[s]) if np.isfinite(cr[s]) else np.abs((a.phot_g_mean_mag - a.phot_rp_mean_mag)[v].values - (a.phot_g_mean_mag - a.phot_rp_mean_mag)[s]) * 2; r = np.where(np.isfinite(r), r, 9) + .02 * np.abs(g0[v].values - g0[s]); v = v[np.argsort(r)[:40]]
    f = F[ix[s]]; e = np.hypot(E[ix[s]], .01 * f); A = F[[ix[q] for q in v]].T; A = A / A[red].mean(0) * f[red].mean(); c, rn = nnls(A[red] / e[red][:, None], f[red] / e[red]); m = A @ c; d = f - m; o = dict(source_id=s, G=g0[s], plx=a.parallax[s], redchi=rn / np.sqrt(red.sum()), redrms=np.std(d[red]) / f[red].mean())
    for i, (p, q) in enumerate(BL): k = (w >= p) & (w < q); o[f'x{i}'] = d[k].mean() / m[k].mean(); o[f'e{i}'] = np.sqrt((E[ix[s]][k] ** 2).mean() / k.sum()) / m[k].mean()
    o['x'] = d[blue].mean() / m[blue].mean(); o['ex'] = np.sqrt((E[ix[s]][blue] ** 2).mean() / 6) / m[blue].mean(); o['mg'] = m[blue].mean(); return o                       # host flux at 487 nm, W m-2 nm-1
def table(ids): o = pd.DataFrame([one(s) for s in ids]).set_index('source_id'); o['Mhost'] = -2.5 * np.log10(o.mg * 1e2 * (4870 ** 2) / 2.998e18 * 1e0) - 48.6 + 5 * np.log10(o.plx / 100); return o      # W/m2/nm = 1e2 erg/s/cm2/A
def frac(M2, o, kind, ages):                                        # white dwarf light / host light at 487 nm for each age
    n = len(ages); g = W.wd(np.full(n, M2 if kind == 'wd' else M2 / 2), np.log10(ages * 1e9))['g'] - (0 if kind == 'wd' else .7526); return 10 ** (-.4 * (g - o.Mhost))
if __name__ == '__main__':
    n = table(S0); n['sig'] = np.hypot(n.ex, .0); rq = [np.quantile(n.redrms[abs(n.G - g) < 1], .95) for g in np.arange(13, 20)]; cut = lambda G: np.interp(G, np.arange(13, 20), rq); n['good'] = n.redrms < cut(n.G); n = n[n.good]; sc = [1.4826 * np.median(abs(n.x[abs(n.G - g) < 1] - n.x[abs(n.G - g) < 1].median())) for g in np.arange(13, 20)]; md = [n.x[abs(n.G - g) < 1].median() for g in np.arange(13, 20)]; up = [np.quantile(n.x[abs(n.G - g) < 1], .98) for g in np.arange(13, 20)]; q = lambda G, v: np.interp(G, np.arange(13, 20), v)
    print('single stars', len(n), 'scatter of the blue rest by G 13..19', np.round(sc, 3), '98% point', np.round(up, 3)); T = np.arange(.1, 10.01, .1)
    def show(ids, name, full=False):
        o = table([s for s in ids if s in ix]).join(S[['M2', 'M1', 'eccentricity', 'period', 'b']]); o['good'] = o.redrms < cut(o.G); k = o[o.good].copy(); k['up'] = q(k.G, up); k['hit'] = k.x > k.up; R = {}
        for kind in ('wd', '2wd'):
            for tm in (8, 10): k[f'{kind}{tm}'] = [np.mean([(n.x[abs(n.G - r.G) < 1].values + f > r.up).mean() for f in frac(r.M2, r, kind, T[T <= tm][::5])]) for r in k.itertuples()]
        print(f'{name}: {len(o)} spectra, {len(k)} clean, glowing {k.hit.sum()}, expected dark {.02 * len(k):.1f}, one white dwarf {k.wd8.sum():.1f} (birth over 8 Gyr) {k.wd10.sum():.1f} (10), two {k["2wd8"].sum():.1f} {k["2wd10"].sum():.1f}')
        if full: print(o[['G', 'M2', 'eccentricity', 'b', 'redrms', 'good', 'x0', 'x1', 'x2', 'x', 'Mhost']].join(k[['up', 'hit', 'wd10', '2wd10']]).sort_values('x', ascending=False).round(3).to_string())
        return o, k
    o, k = show(L[L.what == 'light'].source_id, 'LIGHT random'); k['Mex'] = k.Mhost - 2.5 * np.log10(k.x.clip(1e-3)); h = k[k.hit].sort_values('Mex'); print(h[['G', 'M2', 'x0', 'x1', 'x2', 'up', 'Mex', 'eccentricity', 'b']].round(2).to_string()); k.to_csv('programs/planets/out/rdblue_light.csv')
    if sys.argv[1] == 'heavy':
        H = S[~S.wdhost.astype(bool) & (S.period > 100)]; o, k = show(H.index[H.M2 > .95], 'M2 > 0.95', True); o.to_csv('programs/planets/out/rdblue_heavy.csv')
        for lo, hi in ((.85, .95), (.95, 1.17), (1.17, 1.6)): show(H.index[H.M2.between(lo, hi)], f'{lo}-{hi}')
