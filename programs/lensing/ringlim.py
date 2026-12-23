"""Limits on a further point or a galaxy near a quasar pair in a ground image, signed forced fluxes on rings, compared with the same on field stars.
usage: ringlim.py <ra> <dec> <pairE> <pairN> <share> <files already on a mag 30 or 27.5 scale...>"""
import sys; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, warnings; warnings.simplefilter("ignore"); import cfhtfit as C; from scipy.optimize import least_squares; from gdr4 import tap
ra, de = map(float, sys.argv[1:3]); pair = (float(sys.argv[3]) / 1000, float(sys.argv[4]) / 1000, float(sys.argv[5])); st = tap.tap(f"select source_id, ra, dec, phot_g_mean_mag as gmag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.13)) and phot_g_mean_mag < 20.9")
RR = (.5, .8, 1.2, 1.8); TH = np.arange(0, 6.28, .4)
def rings(f, a, d, pr, gal):
    fr = C.Frame(f, a, d, st); w = (1 / fr.e * fr.m).ravel(); y = fr.D.ravel() * w; one = np.ones(fr.D.size) * w; E, N, s = pr
    q = lambda p: ((1 - s) * fr.pt(p[0] - s * E, p[1] - s * N) + s * fr.pt(p[0] + (1 - s) * E, p[1] + (1 - s) * N)).ravel() * w
    def r(p): A = np.c_[q(p), one]; return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    z = least_squares(r, fr.dast, x_scale=.03); Q = q(z.x); O = []
    for R in RR:
        for t in TH:
            e, n = z.x[0] + R * np.sin(t), z.x[1] + R * np.cos(t); X = (fr.gal(e, n, .5, .8, 0, 4.) if gal else fr.pt(e, n)).ravel() * w; c = np.linalg.lstsq(np.c_[Q, X, one], y, rcond=None)[0]; O.append(c[1] / c[0])
    c = np.linalg.lstsq(np.c_[Q, one], y, rcond=None)[0]; return np.array(O).reshape(len(RR), -1), fr.zp - 2.5 * np.log10(c[0]), (z.fun ** 2).mean(), fr
for f in sys.argv[6:]:
    for gal in (0, 1):
        O, m, c2, fr = rings(f, ra, de, pair, gal); S = []
        k = st[(st.gmag > 17.5) & (st.gmag < 19.8) & (np.hypot((st.ra - ra) * np.cos(np.radians(de)), st.dec - de) > 1e-3)]
        for s in k.itertuples():
            if np.hypot((st.ra - s.ra) * np.cos(np.radians(de)), st.dec - s.dec).nsmallest(2).iloc[1] < 6 / 3600: continue
            try: o = rings(f, s.ra, s.dec, (0, 0, 0.), gal); S.append(o[0]) if o[2] < 30 else 0
            except Exception: pass
        S = np.array(S); print(f.split("/")[-1], "galaxy (0.5 arcsec, de Vaucouleurs)" if gal else "point", f"quasar {m:.2f} chi2/n {c2:.2f}, field stars {len(S)}")
        for i, R in enumerate(RR): lim = np.percentile(S[:, i].max(1), 90); print(f"   {R} arcsec: quasar max {O[i].max():+.4f} min {O[i].min():+.4f}; field stars' maxima: median {np.median(S[:, i].max(1)):+.4f}, 90% {lim:+.4f} = mag {m - 2.5 * np.log10(max(lim, 1e-5)):.1f}")
