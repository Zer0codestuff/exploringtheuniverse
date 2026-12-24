"""1655320150095987968: mass and temperature of the hidden star from SDSS u, GALEX NUV and the orbit (host light share included)"""
import sys; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); import numpy as np, pandas as pd, light as L, joblib; i = 1655320150095987968
g = pd.read_csv('nodes/light-test-dark-companions-dr4/gams_light.csv.gz', low_memory=False).set_index('source_id').loc[i]; print(g.drop(['ra', 'dec']).to_string()); G0, P = joblib.load('data/planets/hwd/grid.joblib')
for M1 in (g.m1,):
    A = g.amrf * M1 ** (1 / 3); eA = g.sigma_amrf * M1 ** (1 / 3); D = 5 * np.log10(100 / g.parallax_corrected); mm = np.linspace(.45, 1.36, 92); T = np.linspace(3.8, 4.7, 181); R = []
    for m in mm:
        for l in T:
            for nm, k in (('Montreal', G0), ('ONe', P)):
                if nm == 'ONe' and m < 1.1 or nm == 'Montreal' and m > 1.3: continue
                w = {b: float(k[b]((m, l))) + D for b in ('u', 'g', 'G', 'NUV')}
                if not np.isfinite(w['NUV']): continue
                f = 10 ** (-.4 * (w['G'] - g.phot_g_mean_mag)); 
                if f > .8: continue
                gh = -2.5 * np.log10(max(10 ** (-.4 * 19.88) - 10 ** (-.4 * w['g']), 1e-12)); u = L.add(w['u'] + .06, gh + 2.65); x0 = (u - 21.29) / .1; x1 = (w['NUV'] + .12 - 21.93) / .32; x2 = ((m + M1) ** (1 / 3) * (m / (m + M1) - f) - A) / eA; R.append((nm, m, 10 ** l, f, u, w['NUV'], x0 ** 2 + x1 ** 2, x0 ** 2 + x1 ** 2 + x2 ** 2))
    R = pd.DataFrame(R, columns='model m T f u nuv light all'.split())
    for nm, r in R.groupby('model'): p = np.exp(-.5 * r['all']); p2 = np.exp(-.5 * r.light); q = lambda p: np.interp([.025, .16, .5, .84, .975], np.cumsum(p.groupby(r.m).sum() / p.sum()), np.sort(r.m.unique())).round(2); print(nm, 'best', r.loc[r['all'].idxmin()].to_dict(), 'mass with orbit', q(p), 'light only', q(p2))
