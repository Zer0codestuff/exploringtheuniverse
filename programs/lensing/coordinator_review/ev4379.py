"""Coordinator check of lens event Gaia DR4 4379409552792501376, written from scratch (no code shared with the lensing programme except the loaders).
U(t) = A + B t - piE P(t) is the source minus lens position in Einstein radii on the sky (E, N); image centroid moves by thE U/(U^2+2); light by the point-lens law.
1. Gaia positions + G: is there a lens signal, and what do positions ALONE and light ALONE say about thE and the path?  2. Posterior of thE, piE, mass.
3. ASAS-SN V amplitude against the Gaia-only forecast with a time slide.  4. ZTF tail from raw nightly means against 30 neighbours.  5. Does a flux-only neighbour that brightens fit the positions?"""
import sys, json, glob, numpy as np, pandas as pd
sys.path.insert(0, '.')
from gdr4 import epochs
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.optimize import least_squares
import emcee
S = 4379409552792501376; D = f'data/lensing/auto/{S}/'; RA, DE = np.radians([253.64525501074914, -1.228385546889605])
def P(t):
    x = get_body_barycentric('earth', Time(2017.5 + np.asarray(t), format='jyear', scale='tcb')).xyz.to('au').value * 1.01
    return x[0] * np.sin(RA) - x[1] * np.cos(RA), x[0] * np.cos(RA) * np.sin(DE) + x[1] * np.sin(RA) * np.sin(DE) - x[2] * np.cos(DE)
a = epochs.load(S); p = epochs.load_phot(S); t = a.t.values; sn, cs = np.sin(a.th.values), np.cos(a.th.values); w = a.w.values; vis = np.cumsum(np.r_[0, np.diff(t) > .01]); X5 = np.column_stack([sn, cs, a.fw.values, t * sn, t * cs])
s = np.hypot(a.s.values, .06); nv = pd.Series(vis).map(pd.Series(vis).value_counts()).values; pe, pn = P(t); print('parallax factor check, max difference from the archive: %.3f' % abs(sn * pe + cs * pn - a.fw.values).max(), '| transits', len(t), 'visits', vis.max() + 1)
g = p[np.isfinite(p.m)]; tg = g.t.values; Pg = P(tg); mg = g.m.values; eg = np.hypot(g.e.values, .003)
path = lambda q, T, PP: (q[0] + q[2] * T - q[4] * PP[0], q[1] + q[3] * T - q[4] * PP[1])
def A(x, y): u2 = x * x + y * y; return (u2 + 2) / np.sqrt(u2 * (u2 + 4))
def rpos(q, full=False):
    x, y = path(q, t, (pe, pn)); M = np.column_stack([X5, (sn * x + cs * y) / (x * x + y * y + 2)]); c = np.linalg.lstsq(M / s[:, None], w / s, rcond=None)[0]; r = (w - M @ c) / s; return (r, c, M) if full else r
def rlight(q): dm = 2.5 * np.log10(A(*path(q, tg, Pg))); b = np.average(mg + dm, weights=eg ** -2); return (mg + dm - b) / eg
def starts(f, n=200, seed=0):
    r = np.random.default_rng(seed); best = None
    for i in range(n):
        h, te, u0, t0 = r.uniform(0, 2 * np.pi), np.exp(r.uniform(np.log(.05), np.log(1.))), r.uniform(-1.5, 1.5), r.uniform(-.1, .5) if i < n * .6 else r.uniform(-2.8, 2.5)
        B = np.array([np.cos(h), np.sin(h)]) / te; q0 = np.r_[u0 * np.array([-np.sin(h), np.cos(h)]) - B * t0, B, r.uniform(0, .4)]
        try: z = least_squares(f, q0, loss='soft_l1', x_scale=np.r_[.3, .3, 1, 1, .1], max_nfev=300)
        except Exception: continue
        if best is None or z.cost < best.cost: best = z
    return best
c0 = np.linalg.lstsq(X5 / s[:, None], w / s, rcond=None)[0]; r0 = (w - X5 @ c0) / s
print('positions, chi2 of 5-parameter model %.0f, light chi2 of constant %.0f' % ((r0 ** 2).sum(), (((mg - np.average(mg, weights=eg ** -2)) / eg) ** 2).sum()))
J = starts(lambda q: np.r_[rpos(q), rlight(q)], 200); q = J.x; r, c, M = rpos(q, True)
if c[5] < 0: q = -q; r, c, M = rpos(q, True)  # (U, piE, thE) and (-U, -piE, -thE) are the same model; keep thE > 0
def desc(q):
    n = np.hypot(q[2], q[3]); T = np.arange(-3, 2.6, .002); m = A(*path(q, T, P(T))); return 't0 %.3f tE %.0f d u0(peak) %.2f peak %.0f mmag piE %.2f direction of the source past the lens %.0f deg' % (2017.5 + T[m.argmax()], 365.25 / n, np.sqrt(2 * m.max() / np.sqrt(m.max() ** 2 - 1) - 2), 2500 * np.log10(m.max()), q[4], np.degrees(np.arctan2(q[2], q[3])) % 360)
cov = np.linalg.inv((M / s[:, None]).T @ (M / s[:, None])); print('JOINT  position chi2 %.0f, light chi2 %.0f; thE %.2f +- %.2f mas; source plx %.3f; ' % ((r ** 2).sum(), (rlight(q) ** 2).sum(), c[5], cov[5, 5] ** .5, c[2]) + desc(q))
Lo = starts(rlight, 200, 1); rl, cl, _ = rpos(Lo.x, True); Lo.x = Lo.x * np.sign(cl[5]); cl[5] = abs(cl[5]); print('LIGHT ONLY  light chi2 %.0f;' % (rlight(Lo.x) ** 2).sum(), desc(Lo.x))
Po = starts(rpos, 400, 2); rp, cp, _ = rpos(Po.x, True); Po.x = Po.x * np.sign(cp[5]); cp[5] = abs(cp[5]); print('POSITIONS ONLY  chi2 %.0f thE %.2f;' % ((rp ** 2).sum(), cp[5]), desc(Po.x))
# 5: a fixed neighbour whose brightening makes the whole light change: centroid moves by (1 - 1/A) d
f = 1 - 10 ** (.4 * (np.interp(t, tg, mg) - np.percentile(mg, 75))); XB = np.column_stack([X5, sn * f, cs * f]); cb = np.linalg.lstsq(XB / s[:, None], w / s, rcond=None)[0]; print('BRIGHTENING NEIGHBOUR  position chi2 %.0f, distance %.1f mas' % ((((w - XB @ cb) / s) ** 2).sum(), np.hypot(*cb[5:])))
# 2: posterior, flat in A, B, piE (positive), thE; positions weighted so that a visit counts once at most twice the noise
def lp(z):
    if not 0 <= z[4] < 1.5 or not 0 < z[5] < 20: return -np.inf
    x, y = path(z, t, (pe, pn)); d = w - z[5] * (sn * x + cs * y) / (x * x + y * y + 2); W = 1 / s ** 2 / np.sqrt(nv); N = X5.T @ (W[:, None] * X5); b = X5.T @ (W * d); chi = (W * d * d).sum() - b @ np.linalg.solve(N, b)
    return -.5 * chi - .5 * (np.minimum(rlight(z) ** 2, 25)).sum()
r_ = np.random.default_rng(3); z0 = np.r_[q, c[5]]; z0[4] = max(z0[4], .05); W0 = z0 + r_.normal(size=(48, 6)) * np.array([.02, .02, .05, .05, .02, .05]); W0[:, 4] = abs(W0[:, 4]); assert np.isfinite([lp(v) for v in W0]).all(); Sm = emcee.EnsembleSampler(48, 6, lp); Sm.run_mcmc(W0, 6000); C = Sm.get_chain(discard=2000, thin=10, flat=True); Ms = C[:, 5] / (8.144 * C[:, 4])
q_ = lambda v: '%.3f (%.3f to %.3f; 95%% %.3f to %.3f)' % tuple(np.percentile(v, [50, 16, 84, 2.5, 97.5])); print('acceptance %.2f, steps per autocorrelation time %.0f' % (Sm.acceptance_fraction.mean(), 4000 / np.nanmax(Sm.get_autocorr_time(tol=0)))); [print('  piE < %.2f: %.3f' % (v, (C[:, 4] < v).mean())) for v in (.03, .06, .1, .2, .3)]; [print('  P(M > %.1f) = %.3f' % (v, (Ms > v).mean())) for v in (1, 1.4, 2.2, 3, 5, 10)]; print('POSTERIOR Gaia only: thE', q_(C[:, 5]), '| piE', q_(C[:, 4]), '| mass', q_(Ms), '| mu_rel mas/yr', q_(C[:, 5] * np.hypot(C[:, 2], C[:, 3])))
# 3: ASAS-SN
z = pd.read_csv(D + f'asn_{S}.csv', comment='#'); print('asassn rows', len(z), z.band.value_counts().to_dict(), z.aperture.unique()); tb = lambda jd: 2000 + (np.asarray(jd) - 2451545.) / 365.25 - 2017.5
def ens(tab, fam):  # subtract the median of neighbour stars on the same image
    return tab
def amp(T, y, e, cam, m):
    k = np.isfinite(y); Cc = pd.get_dummies(pd.Series(cam)).values.astype(float); B = np.column_stack([m, Cc]); W = 1 / e
    for _ in range(6):
        b = np.linalg.lstsq(B[k] * W[k, None], y[k] * W[k], rcond=None)[0]; r = (y - B @ b) * W; sc = 1.4826 * np.median(abs(r[k])); k = np.isfinite(y) & (abs(r) < 5 * sc)
    V = np.linalg.pinv((B[k] * W[k, None]).T @ (B[k] * W[k, None])); return b[0], V[0, 0] ** .5 * sc, np.minimum((r / sc) ** 2, 25).sum()
model = lambda q, T, d=0.: 2.5 * np.log10(A(*path(q, np.asarray(T) - d, P(np.asarray(T) - d))))
comp = [x for x in pd.read_csv(D + 'stars.csv').source_id.iloc[1:] if glob.glob(D + f'asn_{x}.csv')]
def load(sid): y = pd.read_csv(D + f'asn_{sid}.csv', comment='#'); y = y[(y.quality == 0) & (y.detected == 1)].copy(); y['key'] = y.camera + y.image_num.astype(str); return y.drop_duplicates('key')
me = load(S); oth = pd.concat([load(x).assign(sid=x) for x in comp]); oth['d'] = oth.mag - oth.groupby(['sid', 'camera']).mag.transform('median'); corr = oth.groupby('key').d.agg(['median', 'size'])
for band in 'Vg':
    y = me[me.band == band].merge(corr[corr['size'] >= 4], left_on='key', right_index=True); T = tb(y.bjd.values); Y = -(y.mag - y['median']).values; night = pd.DataFrame(dict(n=np.round(T * 365.25 * 2), c=y.camera.values, T=T, Y=Y)).groupby(['c', 'n']).agg(T=('T', 'mean'), Y=('Y', 'median'), k=('Y', 'size')).reset_index()
    ok = night.groupby('c').T.transform('size') > 8 if False else night.c.map(night.c.value_counts()) > 8; night = night[ok]; e = .03 / np.sqrt(night.k.values.clip(1, 3)); m0 = model(q, night['T'].values); A0 = amp(night['T'].values, night.Y.values, e, night.c.values, m0)
    sl = [(d, *amp(night['T'].values, night.Y.values, e, night.c.values, model(q, night['T'].values, d))) for d in np.arange(-1.5, 1.51, .05)]; b = min((v for v in sl if v[1] > 0), key=lambda v: v[3])
    print('ASAS-SN %s nights %d, forecast range %.0f mmag, amplitude %.2f +- %.2f, best shift %+.2f yr' % (band, len(night), 1e3 * np.ptp(m0), A0[0], A0[1], b[0]))
    if band == 'V':
        for lo in np.arange(-.1, 1.3, .1):
            k = (night['T'] >= lo) & (night['T'] < lo + .1)
            if k.sum() > 2: base = night.Y - night.c.map(night[(night['T'] < -.6)].groupby('c').Y.median()); print('   %.2f n %2d observed %6.0f +- %3.0f mmag forecast %4.0f' % (2017.55 + lo, k.sum(), 1e3 * base[k].median(), 1e3 * 1.25 * base[k].std() / k.sum() ** .5, 1e3 * m0[k.values].mean()))
# 4: ZTF tail: each star's 2018 (or month) mean minus its 2019.5+ mean, raw archive magnitudes, neighbours as the control
def ztf(sid):
    o = []
    for k, v in json.load(open(D + f'ztf_{sid}.json')).items():
        d = pd.DataFrame(v['lc'])
        if len(d) > 20: d['s'] = k; d['f'] = v['meta']['filter']; d['T'] = tb(d.mjd + 2400000.5); o.append(d)
    return pd.concat(o) if o else None
R = []
st = pd.read_csv(D + 'stars.csv').set_index('source_id')
for fn in glob.glob(D + 'ztf_*.json'):
    sid = int(fn.split('_')[-1][:-5]); d = ztf(sid)
    if d is None: continue
    for (se, fi), h in d.groupby(['s', 'f']):
        base = h[h['T'] > 2.5].mag.median(); m = h[(h['T'] > .6) & (h['T'] < 1.4)]
        for lo, hi in ((.7, .85), (.85, 1.), (1., 1.2), (1.6, 1.9), (1.9, 2.4)):
            k = h[(h['T'] >= lo) & (h['T'] < hi)]
            if len(k) > 3: R.append((sid, fi, lo, 1e3 * (base - k.mag.median()), len(k), k['T'].mean()))
R = pd.DataFrame(R, columns='sid f lo d n T'.split()); R['col'] = R.sid.map(st.col); R['gm'] = R.sid.map(st.gm)
for (fi, lo), h in R.groupby(['f', 'lo']):
    o = h[h.sid != S]; m = h[h.sid == S]
    if len(m): cf = np.polyfit(o.col, o.d, 1) if len(o) > 5 else [0, 0]; print('ZTF %s from %.2f: star %+.1f (n %d) mmag, neighbours median %+.1f scatter %.1f; forecast %.1f; neighbour colours %.2f to %.2f, star %.2f, colour slope %.1f mmag/mag' % (fi, 2017.5 + lo, m.d.mean(), m.n.sum(), o.d.median(), 1.48 * (o.d - o.d.median()).abs().median(), 1e3 * (model(q, m['T'].values).mean() - model(q, np.arange(2.5, 7.5, .1)).mean()), o.col.min(), o.col.max(), st.col[S], cf[0]))
