"""Coordinator check of the unknown near-Earth asteroid: own integration from the published elements (not from the state vector), own places for SkyMapper and ZTF,
closest approach in 2019 and 2035, and own photometry on the SkyMapper images at the computed place, with the Gaia stars around it."""
import sys, numpy as np, pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from jplephem.spk import SPK
from astropy.coordinates import EarthLocation
from astropy.time import Time
import astropy.units as u
sys.path.insert(0, '.')
K = SPK.open('data/solarsystem/eph/de440.bsp'); AU = 149597870.7; GMS = 0.01720209894846 ** 2 * 1.0000000000; C = 299792.458 * 86400 / AU
GM = {1: 1 / 6023600, 2: 1 / 408523.71, 4: 1 / 3098708, 5: 1 / 1047.3486, 6: 1 / 3497.898, 7: 1 / 22902.98, 8: 1 / 19412.24, 'E': 1 / 332946.0487, 'M': 1 / 27068703.}
def body(k, t):
    if k == 'E': return (K[0, 3].compute(t) + K[3, 399].compute(t)) / AU
    if k == 'M': return (K[0, 3].compute(t) + K[3, 301].compute(t)) / AU
    return K[0, k].compute(t) / AU
def acc(t, y):
    a = 0
    for k, m in [(10, 1.)] + list(GM.items()): d = body(k, t) - y[:3]; a = a + GMS * m * d / np.linalg.norm(d) ** 3
    s = body(10, t); d = y[:3] - s; r = np.linalg.norm(d); v = y[3:] - (body(10, t + .01) - body(10, t - .01)) / .02            # Sun's relativistic term
    return np.r_[y[3:], a + GMS / C ** 2 / r ** 3 * ((4 * GMS / r - v @ v) * d + 4 * (d @ v) * v)]
E = pd.read_csv('nodes/unknown-near-earth-asteroid-2019/elements.csv').set_index('element').value; a, e, i, O, w, M, T0 = E.a, E.e, *np.radians([E.i, E.node, E.w, E.M]), E.epoch_jd
Ea = brentq(lambda x: x - e * np.sin(x) - M, 0, 2 * np.pi); P = np.array([np.cos(O) * np.cos(w) - np.sin(O) * np.sin(w) * np.cos(i), np.sin(O) * np.cos(w) + np.cos(O) * np.sin(w) * np.cos(i), np.sin(w) * np.sin(i)]); Q = np.array([-np.cos(O) * np.sin(w) - np.sin(O) * np.cos(w) * np.cos(i), -np.sin(O) * np.sin(w) + np.cos(O) * np.cos(w) * np.cos(i), np.cos(w) * np.sin(i)])
n = np.sqrt(GMS / a ** 3); r = a * ((np.cos(Ea) - e) * P + np.sqrt(1 - e * e) * np.sin(Ea) * Q); v = a * n / (1 - e * np.cos(Ea)) * (-np.sin(Ea) * P + np.sqrt(1 - e * e) * np.cos(Ea) * Q); ob = np.radians(84381.448 / 3600); R = np.array([[1, 0, 0], [0, np.cos(ob), -np.sin(ob)], [0, np.sin(ob), np.cos(ob)]])
y0 = np.r_[R @ r + body(10, T0), R @ v + (body(10, T0 + .01) - body(10, T0 - .01)) / .02]
go = lambda t1: solve_ivp(acc, (T0, t1), y0, rtol=1e-11, atol=1e-13, dense_output=True, method='DOP853').sol
S = go(T0 + 60); site = {'Q55': EarthLocation(lat=-31.2734 * u.deg, lon=149.0612 * u.deg, height=1165 * u.m), 'I41': EarthLocation(lat=33.35636 * u.deg, lon=-116.86486 * u.deg, height=1712 * u.m)}
def place(t, s):
    td = t.tdb.jd; o = body('E', td) + site[s].get_gcrs(t).cartesian.xyz.to_value(u.au); lt = 0
    for _ in range(4): d = S(td - lt)[:3] - o; lt = np.linalg.norm(d) / C
    return np.degrees(np.arctan2(d[1], d[0])) % 360, np.degrees(np.arcsin(d[2] / np.linalg.norm(d))), lt * C
b = pd.read_csv('nodes/unknown-near-earth-asteroid-2019/observations_ades_style.csv')
for q in b[b.stn.isin(site)].itertuples(): ra, de, D = place(Time(q.obsTime.rstrip('Z')), q.stn); print(q.stn, q.obsTime, q.band, 'measured minus my orbit: %.2f %.2f arcsec, distance %.4f au' % ((q.ra - ra) * np.cos(np.radians(de)) * 3600, (q.dec - de) * 3600, D))
near = lambda sol, x, y: min(((np.linalg.norm(sol(t)[:3] - body('E', t)), t) for t in np.arange(x, y, .02)))
d, t = near(S, T0 + 1, T0 + 59); print('closest approach %.5f au on %s' % (d, Time(t, format='jd').iso))
L = go(2464500.); d, t = near(L, 2464380, 2464500); print('spring 2035: %.5f au on %s' % (d, Time(t, format='jd').iso))
from astropy.io import fits; from astropy.wcs import WCS; from gdr4 import tap
for bnd in 'gri':
    q = b[(b.stn == 'Q55') & (b.band == bnd)].iloc[0]; ra, de, _ = place(Time(q.obsTime.rstrip('Z')), 'Q55'); h = fits.open(f'nodes/unknown-near-earth-asteroid-2019/cache/sm_{bnd}.fits'); h = [x for x in h if x.data is not None][0]; W = WCS(h.header).celestial; X, Y = W.all_world2pix([[ra, de]], 0)[0]; I = h.data.astype(float); px = np.sqrt(abs(np.linalg.det(W.pixel_scale_matrix))) * 3600
    yy, xx = np.indices(I.shape); ap = lambda x, y: (I - np.nanmedian(I))[np.hypot(xx - x, yy - y) < 2 / px].sum(); rng = np.random.default_rng(1); Z = np.array([ap(*rng.uniform(12, np.array(I.shape[::-1]) - 12)) for _ in range(500)])
    g = tap.tap(f"select ra, dec, phot_g_mean_mag as gmag from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({ra},{de},0.0025))"); g['sep'] = np.hypot((g.ra - ra) * np.cos(np.radians(de)), g.dec - de) * 3600
    med, sd = np.median(Z), 1.4826 * np.median(abs(Z - np.median(Z))); print(bnd, h.header.get('EXPTIME'), 'aperture of 2 arcsec at my place: %.1f times the scatter of blank places; Gaia stars [arcsec, G]:' % ((ap(X, Y) - med) / sd), [(round(z.sep, 1), round(z.gmag, 1)) for z in g.sort_values('sep').itertuples()][:4])
