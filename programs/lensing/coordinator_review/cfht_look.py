"""Coordinator check with own code: subtract one real star from the quasar in each CFHT exposure, then turn the rest by 180 deg about the galaxy. What stays?"""
import warnings; warnings.simplefilter('ignore')
import sys, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import shift as sh, map_coordinates as mc
from scipy.optimize import least_squares
N = 'nodes/gaia-dr4-hidden-quad-lens-j1528/cache/'
import pandas as pd
sys.path.insert(0, 'nodes/gaia-dr4-hidden-quad-lens-j1528')
from ground_images import tap
ra, de = 232.19471, 36.63097
st = tap(f"select ra, dec, phot_g_mean_mag as gmag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.09)) and phot_g_mean_mag > 17.3 and phot_g_mean_mag < 19.5")
q0 = tap("select ra, dec from gaiadr4.gaia_source where source_id=1375260416649354240").iloc[0]; ra, de = q0.ra, q0.dec
R = 14
for f in ('2159332p', '2159191p'):
    for h in fits.open(N + f + '.fits'):
        if h.data is None or h.data.ndim != 2: continue
        w = WCS(h.header); x, y = map(float, w.all_world2pix(ra, de, 0))
        if 30 < x < h.data.shape[1] - 30 and 30 < y < h.data.shape[0] - 30: break
    d = h.data.astype(float); d -= np.median(d[int(y) - 90:int(y) + 91, int(x) - 90:int(x) + 91]); pix = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    sx, sy = w.all_world2pix(st.ra, st.dec, 0); c = np.cos(np.radians(de)); J = np.array([np.subtract(w.all_world2pix(ra + 1 / 3600 / c, de, 0), (x, y)), np.subtract(w.all_world2pix(ra, de + 1 / 3600, 0), (x, y))]).T.reshape(2, 2)
    a, b = int(round(x)), int(round(y)); D = d[b - R:b + R + 1, a - R:a + R + 1]; sky = 1.4826 * np.median(np.abs(d[b - 90:b + 91, a - 90:a + 91])); yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    res = []
    for X, Y in zip(sx, sy):
        i, j = int(round(X)), int(round(Y))
        if min(i, j) < 20 or i > d.shape[1] - 20 or j > d.shape[0] - 20 or np.hypot(X - x, Y - y) > 1300: continue
        S = d[j - R:j + R + 1, i - R:i + R + 1]
        if S.max() > 40000 or S.max() < 3000 * 0: continue
        # fit star shift and scale on the side of the quasar away from the galaxy
        e, n = np.linalg.solve(J, np.array([(xx - (x - a)).ravel(), (yy - (y - b)).ravel()])).reshape(2, *xx.shape); m = (np.hypot(e, n) < 1.6) & (e * .906 - n * .42 > 0.0)
        def r(p): return ((D - p[2] * sh(S, (p[1], p[0]), order=3))[m]) / np.hypot(sky, .02 * np.maximum(D[m], 0))
        o = least_squares(r, [x - a - (X - i), y - b - (Y - j), D.max() / S.max()], x_scale=[.05, .05, .01]); res.append((o.cost, D - o.x[2] * sh(S, (o.x[1], o.x[0]), order=3), o.x))
    res.sort(key=lambda t: t[0]); Q = np.median([t[1] for t in res[:7]], 0)
    g = np.array([x - a, y - b]) + J @ [-0.821, 0.382]; rot = mc(Q, [2 * g[1] - yy + R, 2 * g[0] - xx + R], order=1, cval=0) if 1 else 0; T = Q - rot
    def ap(I, E, Nn, rad=.35): p = np.array([x - a, y - b]) + J @ [E, Nn]; k = np.hypot(xx - p[0], yy - p[1]) < rad / pix; return I[k].sum() / (sky * np.sqrt(k.sum()))
    print(f, 'scale %.3f"' % pix, 'stars', len(res), '| star removed, signal: image 3 %.1f, image 4 %.1f, galaxy %.1f' % (ap(Q, -1.387, -.42), ap(Q, -1.109, 1.15), ap(Q, -.821, .382)), '| galaxy turned and removed: image 3 %.1f, image 4 %.1f' % (ap(T, -1.387, -.42), ap(T, -1.109, 1.15)), '| other points on the same circle round the galaxy:', [round(ap(T, -.821 + .95 * np.sin(t), .382 + .95 * np.cos(t)), 1) for t in np.radians([250, 275, 300])], '| blank', [round(ap(Q, 1.6 * np.sin(t), 1.6 * np.cos(t)), 1) for t in np.radians([30, 90, 150])])
    print('   star removed only, light on a circle of 0.90 arcsec round the galaxy, by direction (image 3 lies at 215, image 4 at 339 deg):', {int(t): round(float(ap(Q, -.821 + .90 * np.sin(np.radians(t)), .382 + .90 * np.cos(np.radians(t)), .25)), 1) for t in range(200, 361, 15)})
