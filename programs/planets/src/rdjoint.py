"""Blue light and GALEX together, per star: one white dwarf of the orbit's mass, two of half the mass (or free split), or dark. Cooling age: constant birth rate over tmax Gyr. Light hosts are the control.
Blue: x = extra light / host light at 430 to 545 nm, compared with x of single red dwarfs of the same brightness shifted by the white dwarf (empirical noise). GALEX: smooth detection limit; a detection must have the right magnitude (0.3 mag scatter)."""
import sys; sys.argv = ['x', 'light', '.95']; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, pandas as pd; import rdblue as B, rdnuv as n, rdglow as W; D = n.D; R = pd.read_parquet(D + 'rdsel.parquet')
N0 = B.table(B.S0); g16 = np.arange(13, 20); rq = [np.quantile(N0.redrms[abs(N0.G - g) < 1], .95) for g in g16]; cut = lambda G: np.interp(G, g16, rq); N0 = N0[N0.redrms < cut(N0.G)]
g = pd.read_parquet(D + 'glow0.parquet').drop_duplicates('source_id').set_index('source_id')
def null():
    up = np.array([np.quantile(N0.x[abs(N0.G - q) < 1], .98) for q in g16]); k = N0.copy(); k['hit'] = k.x > np.interp(k.G, g16, up); c = [c for c in g.columns if 'pm' in c]; pm = np.hypot(g.pmra, g.pmdec).reindex(k.index); k['vt'] = 4.74 * pm / k.plx
    for a, b in ((0, 30), (30, 60), (60, 100), (100, 600)): q = k[k.vt.between(a, b)]; print('single red dwarfs %d to %d km/s: %d, blue hits %d' % (a, b, len(q), q.hit.sum()))
    return k
def kern(x0, sh, v):                                                 # density of x0 when light sh is added to the singles' distribution v
    h = np.maximum(1.06 * np.std(v) * len(v) ** -.2, .006); return .97 * np.exp(-.5 * ((x0 - v[None] - sh[:, None]) / h) ** 2).mean(1) / h / 2.5066 + .03 / 2.5
def wdm(m1, m2, t):                                                  # absolute g and NUV of a pair (m2 = 0: single)
    a = [W.wd(np.full(len(t), m), np.log10(t * 1e9))['g'] for m in (m1, m2) if m > 0]; b = [n.mnuv(m, t) for m in (m1, m2) if m > 0]; f = lambda q: -2.5 * np.log10(sum(10 ** (-.4 * z) for z in q)); return f(a), f(b)
def like(r, t):
    v = N0.x[abs(N0.G - r.G) < 1].values; S = {}
    def L(gm, nm):
        l = kern(r.x, 10 ** (-.4 * (gm - r.Mhost)), v)
        if np.isfinite(r.Mlim):
            pdet = 1 / (1 + np.exp((nm - (r.Mlim - .4)) / .2)); l = l * (pdet * np.exp(-.5 * ((r.MN - nm) / .35) ** 2) / .35 / 2.5066 + .003 / 6 if np.isfinite(r.MN) else 1 - .99 * pdet)
        return l
    m = r.M2; S['one'] = L(*wdm(min(m, 1.33), 0, t)).mean() if m < 1.36 else np.nan; S['pair'] = np.mean([L(*wdm(m * q, m * (1 - q), t)).mean() for q in (.5, .45, .4)]); S['dark'] = L(np.array([99.]), np.array([99.]))[0]; return S
if __name__ == '__main__':
    k = null(); u = n.stars(D + 'nuv.parquet', R[['parallax', 'M2']])[['Mlim', 'MN']]; pd.set_option('display.width', 250)
    for f in ('rdblue_light.csv', 'rdblue_heavy.csv'):
        o = pd.read_csv('programs/planets/out/' + f).set_index('source_id'); o = o[o.redrms < cut(o.G)].join(u); o = o[o.M2.between(.95, 1.33)] if 'heavy' in f else o
        for tm in (8, 10):
            t = np.linspace(.05, tm, 80); s = pd.DataFrame([like(r, t) for r in o.itertuples()], o.index); L = np.log(s); print(f, len(o), 'birth over', tm, 'Gyr | ln L all one %.1f, all pairs %.1f, all dark %.1f' % (L.one.sum(), L.pair.sum(), L.dark.sum()))
            G = np.array([(a, b, 1 - a - b) for a in np.arange(0, 1.001, .02) for b in np.arange(0, 1.001 - a, .02)]); l = np.log(G @ s[['one', 'pair', 'dark']].values.T).sum(1); p = np.exp(l - l.max()); q = lambda w: [round(float(np.sort(w)[np.searchsorted(np.cumsum(p[np.argsort(w)]) / p.sum(), z)]), 2) for z in (.5, .025, .975)]; print('    mix: one', q(G[:, 0]), 'pair', q(G[:, 1]), 'dark', q(G[:, 2]), 'best', G[l.argmax()].round(2), 'ln L', round(l.max(), 1), flush=True)
        if 'heavy' in f: s['dlnL_pair_one'] = L.pair - L.one; s['dlnL_dark_one'] = L.dark - L.one; vt = 4.74 * np.hypot(g.pmra, g.pmdec) / g.parallax; print(o[['G', 'M2', 'x', 'Mlim', 'eccentricity']].join(s[['dlnL_pair_one', 'dlnL_dark_one']]).join(vt.rename('vt')).sort_values('dlnL_dark_one').round(2).to_string())
