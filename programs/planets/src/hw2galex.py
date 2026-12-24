"""How much of the GALEX source at 1655320150095987968 is the star, how much the neighbour 7.6 arcsec away? Two sources at known places in the raw count image (AIS_0_sg59, 158 s); sharpness and position offset from field stars. -> out/hw2galex.txt, data/planets/hwd/galex_like.csv"""
import sys; sys.path[:0] = ['.']; import numpy as np, pandas as pd, healpy as hp; from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import minimize; from scipy.special import gammaln; from gdr4 import tap; D = 'data/planets/hwd/gx/ais_'; out = open('programs/planets/out/hw2galex.txt', 'w')
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
h = fits.open(D + 'cnt.fits.gz')[0]; C = h.data.astype(float); E = fits.open(D + 'rrhr.fits.gz')[0].data.astype(float); B = fits.open(D + 'skybg.fits.gz')[0].data.astype(float) * E; W = WCS(h.header); PX = 1.5; ZP = 20.08; S = 1655320150095987968; NB = 1655320150095988224; cen = (260.1659, 73.9804); YR = 2004 - 2017.5
c = hp.query_disc(256, hp.ang2vec(*cen, lonlat=True), np.radians(.27), inclusive=True, nest=True); L_ = 2 * (12 - 8); G = pd.concat([tap.tap(f'select source_id, ra, dec, pmra, pmdec, phot_g_mean_mag as g, bp_rp as c from gaiadr4.gaia_source where source_id between {int(k) << (35 + L_)} and {((int(k) + 1) << (35 + L_)) - 1} and (phot_g_mean_mag < 17.5 or source_id in ({S},{NB}))') for k in c]).drop_duplicates('source_id').reset_index(drop=True)
G['x'], G['y'] = W.all_world2pix(G.ra + YR * G.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(G.dec)), G.dec + YR * G.pmdec.fillna(0) / 3.6e6, 0); G = G[G.x.between(60, 3780) & G.y.between(60, 3780)]; s, n = (G[G.source_id == k].iloc[0] for k in (S, NB)); say('exposure at the star %.0f s; neighbour at %.1f arcsec, G %.2f' % (E[int(round(s.y)), int(round(s.x))], PX * np.hypot(s.x - n.x, s.y - n.y), n.g))
def cut(a, x, y, r=20): i, j = int(round(x)), int(round(y)); return a[j - r:j + r + 1, i - r:i + r + 1], i - r, j - r
yy, xx = np.mgrid[:41, :41]
def psf(x, y, f, a, g): s1, s2 = f / 2.3548 / PX, g / 2.3548 / PX; r2 = (xx - x) ** 2 + (yy - y) ** 2; return (1 - a) * np.exp(-r2 / 2 / s1 ** 2) / (2 * np.pi * s1 ** 2) + a * np.exp(-r2 / 2 / s2 ** 2) / (2 * np.pi * s2 ** 2)
P = G[(G.g < 16.5) & (G.c < 1.) & (np.hypot(G.x - s.x, G.y - s.y) < 640)]; T = []; TT_ = []
for r in P.itertuples():
    k, x0, y0 = cut(C, r.x, r.y); b, _, _ = cut(B, r.x, r.y); near = G[(np.hypot(G.x - r.x, G.y - r.y) < 22) & (G.source_id != r.source_id) & (G.g < 17.4)]
    m = np.hypot(xx - (r.x - x0), yy - (r.y - y0)) < 6; nsig = (k - b)[m].sum()
    if len(near) or nsig < 40 or nsig > 3000: continue
    T.append((k, b, r.x - x0, r.y - y0)); TT_.append((r.x, r.y))
def lin(k, b, Q):
    """best counts and background factor of one source at a fixed place (Poisson, by iteration)"""
    F, z = max((k - b)[np.hypot(xx - 20, yy - 20) < 6].sum(), 5.), 1.
    for _ in range(12): M = b * z + F * Q + 1e-9; w = 1 / M; X = np.array([Q, b]); A = (X[:, None] * X[None] * w).sum((2, 3)); q_ = np.linalg.solve(A, (X * w * k).sum((1, 2))); F, z = max(q_[0], 1.), max(q_[1], .05)
    return F, z, (M - k * np.log(M)).sum()
def nl(p): f, a, g, dx, dy = p; return 1e9 if not (3 < f < 8 and 0 <= a < .5 and 8 < g < 25) else sum(lin(k, b, psf(x + dx, y + dy, f, a, g))[2] for k, b, x, y in T)
q = min((minimize(nl, p0, method='Nelder-Mead', options=dict(maxiter=1500, xatol=1e-3, fatol=1e-2)) for p0 in ((5, .15, 12, 0, 0), (6, .25, 16, .2, .2))), key=lambda z: z.fun); f, a, g, dx, dy = q.x; one = []
for k, b, x, y in T: F, z_, _ = lin(k, b, psf(x + dx, y + dy, f, a, g)); z = minimize(lambda v: (lambda M: (M - k * np.log(M)).sum())(b * z_ + F * psf(x + v[0], y + v[1], f, a, g) + 1e-9), [dx, dy], method='Nelder-Mead'); one.append([*z.x, F, z_])
one = np.array(one); sd = 1.4826 * np.median(abs(one[:, :2] - np.median(one[:, :2], 0)), 0); say('%d field stars: core FWHM %.1f arcsec, wings %.0f%% of %.0f arcsec; position offset %.2f, %.2f arcsec, scatter per star %.2f, %.2f arcsec; background factor %.2f' % (len(T), f, 100 * a, g, dx * PX, dy * PX, *(sd * PX), np.median(one[:, 3])))
import requests; t = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv', params={'-source': 'II/335/galex_ais', '-c': '%f %+f' % cen, '-c.rm': 18, '-out.max': 20000, '-out': 'RAJ2000,DEJ2000,NUVmag,e_NUVmag'}, timeout=100).text; l = [x.split('\t') for x in t.split('\n') if x and x[0] != '#']; K = pd.DataFrame(l[3:], columns=l[0]).apply(pd.to_numeric, errors='coerce'); K['x'], K['y'] = W.all_world2pix(K.RAJ2000, K.DEJ2000, 0); df = []
for r, o in zip(TT_, one): i_ = np.hypot(K.x - r[0], K.y - r[1]).idxmin(); df.append(ZP - 2.5 * np.log10(o[2] / E[int(round(r[1])), int(round(r[0]))]) - K.NUVmag[i_] if np.hypot(K.x[i_] - r[0], K.y[i_] - r[1]) < 3 else np.nan)
df = np.array(df); DM = np.nanmedian(df); say('CONTROL: my magnitude minus catalogue for %d field stars: median %.2f, scatter %.2f (the median is removed below)' % (np.isfinite(df).sum(), DM, 1.4826 * np.nanmedian(abs(df - DM))))
k, x0, y0 = cut(C, s.x, s.y); b, _, _ = cut(B, s.x, s.y); ex = E[int(round(s.y)), int(round(s.x))]; ok = np.ones_like(k, bool); ll = lambda M: (k * np.log(M) - M - gammaln(k + 1))[ok].sum(); mag = lambda c_: ZP - DM - 2.5 * np.log10(np.maximum(c_, 1e-9) / ex); SD = max(np.mean(sd), .2)
FA = np.arange(0, 80.1, 1.); SH = np.arange(-1.2, 1.21, .3); LK = np.full((len(FA), len(FA)), -np.inf)
for u in SH:
    for v in SH:
        p1, p2 = psf(s.x - x0 + dx + u, s.y - y0 + dy + v, f, a, g), psf(n.x - x0 + dx + u, n.y - y0 + dy + v, f, a, g); pr = -.5 * (u * u + v * v) / SD ** 2
        for bs in np.arange(.7, 1.61, .1):
            Z = np.array([[ll(bs * b + i * p1 + j * p2 + 1e-9) for j in FA[:51]] for i in FA[:61]]); LK[:61, :51] = np.logaddexp(LK[:61, :51], Z + pr)
LK -= LK.max(); i, j = np.unravel_index(LK.argmax(), LK.shape); say('best: star %.0f counts (NUV %.2f), neighbour %.0f counts (NUV %.2f); background %.2f counts per pixel' % (FA[i], mag(FA[i]), FA[j], mag(FA[j]), b.mean())); m1 = np.array([np.logaddexp.reduce(r) for r in LK]); m1 -= m1.max(); w = np.exp(m1); c_ = np.cumsum(w) / w.sum(); lo, md, hi = (np.interp(t, c_, FA) for t in (.025, .5, .975)); say('star, neighbour free: %.1f counts (95%% %.1f to %.1f), NUV %.2f (%.2f to %.2f); no light from the star: ln L %.1f' % (md, lo, hi, mag(md), mag(hi), mag(lo), m1[0])); pd.DataFrame(dict(counts=FA, nuv=mag(FA), lnl=m1)).to_csv('data/planets/hwd/galex_like.csv', index=False)
rg = np.random.default_rng(2)
for nm, mu, sg in (('one white dwarf', 21.78, .47), ('two equal ones', 23.58, .62)): z = 10 ** (-.4 * (rg.normal(mu, sg, 20000) - ZP + DM)) * ex; say('%-16s expected %.0f counts; mean likelihood ln %.2f' % (nm, np.median(z), np.log(np.exp(np.interp(z, FA, m1)).mean())))
