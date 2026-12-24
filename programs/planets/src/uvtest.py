"""Goal J test by the frozen rule. usage: uvtest.py quiet | light | heavy -> out/uvtest_<stage>.txt, out/uvhits_<stage>.csv"""
import sys; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); sys.path.insert(0, '.'); import numpy as np, pandas as pd, light as Lt, os, joblib; from scipy.stats import poisson; D = 'data/planets/uv/'; st = sys.argv[1]; out = open(f'programs/planets/out/uvtest_{st}.txt', 'w')
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
S = pd.read_parquet(D + 'list.parquet').set_index('source_id'); X = pd.read_parquet(D + 'galex.parquet'); X = X[X.RAJ2000.notna()]; n = X[X.NUVmag.notna()].groupby('source_id'); S['nf'] = n.size(); S['limN'] = n.NUVmag.quantile(.8); S['limF'] = X[X.FUVmag.notna()].groupby('source_id').FUVmag.quantile(.8); S['nF'] = X[X.FUVmag.notna()].groupby('source_id').size(); m = X[X.sep < 5].sort_values('sep').drop_duplicates('source_id').set_index('source_id'); S['nuv'], S['fuv'], S['sep'], S['eF'], S['eN'] = m.NUVmag, m.FUVmag, m.sep, m.e_FUVmag, m.e_NUVmag; S = S[S.nf >= 5]; S['c'] = S.phot_bp_mean_mag - S.phot_rp_mean_mag; S['G'] = S.phot_g_mean_mag
Q = S[S.grp == 'QUIET'].sample(frac=1, random_state=1); tr, te = Q[::2], Q[1::2]; B = np.arange(.5, 3.2, .1)
def env(d, k):
    """1% lower envelope of colour band - G against BP-RP: quadratic in colour through the median, minus the 1% quantile of the residuals; stars without a source count as fainter"""
    e = d[d[k].notna()]; y = e[k] - e.G; med = np.array([np.median(y[(e.c - x).abs() < .15]) if ((e.c - x).abs() < .15).sum() >= 8 else np.nan for x in B]); med = pd.Series(med).interpolate(limit_direction='both').values; med = np.zeros(len(B)) if np.isnan(med).all() else med; r = y - np.interp(e.c, B, med); s = np.sort(r); i = max(int(.01 * len(d)) - 0, 1); return med + s[i], len(e)
E = {k: env(tr, k) for k in ('nuv', 'fuv')}; ev = lambda k, c: np.interp(c, B, E[k][0]); S['xN'] = S.nuv - S.G - ev('nuv', S.c); S['xF'] = S.fuv - S.G - ev('fuv', S.c); S['glow'] = (S.xN < 0) | (S.xF < 0); te = S.loc[te.index]; fa = te.glow.sum(); far = (fa + .5) / (len(te) + 1); say('QUIET covered', len(Q), 'NUV', Q.nuv.notna().sum(), 'FUV', Q.fuv.notna().sum(), '; false alarms in the other half', fa, 'of', len(te), '; chance source within 5 arcsec %.3f' % ((X[X.sep.between(20, 180)].groupby('source_id').size().reindex(S.index).fillna(0).mean()) * 25 / (180 ** 2 - 400)))
f = 'data/planets/hwd/grid.joblib'
if not os.path.exists(f): G0 = Lt.grids()[0]; P = Lt.laplata(G0)['ONe']; joblib.dump((G0, P), f)
G0, P = joblib.load(f); T = np.linspace(np.log10(5200), np.log10(58000), 300)
def chance(r, n_=1, T0=8.):
    mm = np.clip(r.m2 / n_, .41, 1.36); g = P if mm > 1.05 else G0; o = {b: g[b](np.column_stack([np.full(300, mm), T])) for b in ('FUV', 'NUV', 'age')}; A = 0 if not np.isfinite(r.azero_gspphot) else r.azero_gspphot; dm = 5 * np.log10(100 / r.parallax) - 2.5 * np.log10(n_); age = 10 ** o['age'] / 1e9; k = np.isfinite(age); hN = o['NUV'] + dm + 2.4 * A < min(r.limN, r.G + ev('nuv', r.c)); hF = o['FUV'] + dm + 2.5 * A < min(r.limF if np.isfinite(r.limF) else 0, r.G + ev('fuv', r.c)); h = (hN | hF) & k; return min(age[h].max() / T0, 1) if h.any() else 0.
def show(d, nm):
    e1 = np.array([chance(r) for r in d.itertuples()]); e2 = np.array([chance(r, 2) for r in d.itertuples()]) if nm != 'LIGHT' else np.zeros(1); a = d.glow.sum(); say('%-22s covered %d, NUV %d, FUV %d, glowing %d; expected: false %.1f, one white dwarf each %.1f, two equal ones %.1f; chance of so few if all are single white dwarfs %.3f' % (nm, len(d), d.nuv.notna().sum(), d.fuv.notna().sum(), a, far * len(d), e1.sum(), e2.sum(), poisson.cdf(a, e1.sum() + far * len(d)))); return e1
if st == 'quiet': sys.exit()
d = S[S.grp == 'LIGHT']; show(d, 'LIGHT')
if st == 'heavy':
    d = S[S.grp == 'HEAVY'].drop(312030271703261440, errors='ignore'); [show(d[d.m2.between(a, b)], 'm2 %.2f to %.2f' % (a, b)) for a, b in ((.9, .95), (.95, 1.2), (1.2, 1.35), (.95, 1.35), (1.35, 1.45), (1.45, 99))]
h = S[S.glow & (S.grp == st.upper())].copy()
from gdr4 import tap; W = []
for i, r in h.iterrows():
    z = tap.tap(f"select source_id, ra, dec, phot_g_mean_mag as g, bp_rp from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({r.ra:.6f},{r.dec:.6f},{10/3600}))"); z = z[z.source_id != i]; z['d'] = 3600 * np.hypot((z.ra - r.ra) * np.cos(np.radians(r.dec)), z.dec - r.dec); b = z[(z.g < 20.5) & ~(z.bp_rp >= .8)]; W.append((len(z), len(b), '; '.join('%.1f" G%.1f c%.2f' % (a.d, a.g, a.bp_rp) for a in z.itertuples())))
h['nb'], h['blend'], h['who'] = zip(*W) if W else ([], [], []); h.to_csv(f'programs/planets/out/uvhits_{st}.csv'); say(h[['m1', 'm2', 'eccentricity', 'period', 'parallax', 'G', 'c', 'nuv', 'fuv', 'sep', 'xN', 'xF', 'p_dark_A', 'p_dark_B', 'blend', 'who']].sort_values('m2').round(2).to_string())
