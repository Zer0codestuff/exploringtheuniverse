"""Re-derive the headline numbers about HD 15249 from public data (Gaia DR4 epoch astrometry, epoch velocities, epoch images, Hipparcos, old ground-based catalogues). About 6 minutes.
The host mass samples (host_mass.npz) come from host.py, which downloads two isochrone grids.
Needs numpy, scipy, pandas, pyarrow, numba, requests, astropy. Downloads are cached in ./cache."""
import os, sys, numpy as np, pandas as pd, requests
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "lib")); K = os.path.join(H, "cache"); os.makedirs(K + "/img", exist_ok=True)
import gdr4.epochs as ep; ep.CACHE = K + "/epoch"
from gdr4 import fit
import orbit as O, epimg_fit as F, epimg_get as G
F.O = G.O = K + "/img"; F.LSF = H + "/epimg_lsf.npz"; S = 4633684295458208128; ZM = np.load(H + '/host_mass.npz'); M1 = (.87, .03); show = lambda x, f="%.2f": (f + " [" + f + ", " + f + "]") % tuple(np.percentile(x, [50, 2.5, 97.5]))
raw = ep.fetch([S])[S]; b = ep.load(S); rv = O.rvget(ep.fetch([S], "EPOCH_PARAMETERS_RVS_SINGLE")[S]); ra0, de0 = float(raw.ra0.iloc[0]), float(raw.dec0.iloc[0])
f5, f9 = fit.linear(b, 1), fit.linear(b, 3); print("1. %d transits, %d velocities; curvature of the path: delta lnL %.0f over a single star" % (len(b), len(rv[0]), f9["lnL"] - f5["lnL"]))
# Hipparcos 2 position and the proper motion of Brandt (2021, ApJS 254, 42), both at 1991.25
try:
    v = lambda cat, cols: [l for l in requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": cat, "HIP": "10978", "-out": cols}, timeout=60).text.split("\n") if l and l[0] != "#"][3].split("\t"); ra, de = map(float, v("I/311/hip2", "RArad DErad")); pr, pd_ = map(float, v("J/ApJS/254/42", "pmRAhip pmDEhip")); src = "VizieR"
except Exception: ra, de, pr, pd_, src = 35.35472441, -77.64551595, 81.897, 67.842, "stored copy (VizieR not reachable)"
T = 1991.25 - 2017.5; h = np.array([[0, T, 0, (ra - ra0) * np.cos(np.radians(de0)) * 3.6e6, 1.], [0, T, 1, (de - de0) * 3.6e6, 1.], [1, T, 0, pr, .84], [1, T, 1, pd_, .922]]); print("   Hipparcos values from", src)
# old positions on the Gaia frame, none used by Gaia: UCAC5 (from its proper motion and the DR1 position of 2015.0), SPM4 (its two mean epochs), Tycho-2 star mapper; source, epoch, RA, Dec, error [mas]
OLD = [("SPM4 plates", 1972.83, 35.3554917, -77.6453521, 85.75, 60.39, 2000., 35.), ("UCAC5", 1998.591, 35.3570428, -77.6451269, 73.5, 54.7, 2015., 22.), ("SPM4 CCD", 2007., 35.3554917, -77.6453521, 85.75, 60.39, 2000., 20.), ("Tycho-2", 1991.715, 35.35476028, -77.64550778, 0, 0, 1991.715, 9.)]
old = np.array([[0, y - 2017.5, k, ((a - ra0) * np.cos(np.radians(de0)) * 3.6e6 + p * (y - y0), (d - de0) * 3.6e6 + q_ * (y - y0))[k], s] for _, y, a, d, p, q_, y0, s in OLD for k in (0, 1)])
# 2. orbits
seed = np.load(H + "/start.npy"); g = np.random.default_rng(1); R = {}
for lab, hh, vv in (("Gaia astrometry + velocities", O.NOH, rv), ("Gaia + ground positions, no Hipparcos/Tycho", old[:6], rv), ("Gaia + Hipparcos", h, rv), ("everything", np.vstack([old, h]), rv), ("Gaia astrometry + Hipparcos, no velocities", h, tuple(x[:0] for x in rv))):
    o, C = O.fit(S, 13.29, M1[0], vv, H_=hh, ns=3000, extra=list(seed)); R[lab] = C; A = C[:, 3] / C[:, 11] / np.exp(C[:, 0]) ** (2 / 3); print("2. %s: lnL %.1f, P %s yr, e %s, parallax %s, light test f = %s, mass function %s" % (lab, o["lnL"], show(np.exp(C[:, 0])), show(C[:, 1]), show(C[:, 11], "%.3f"), show(C[:, 8]), show(A ** 3, "%.3f")))
    for nm, k in (("photometry and spectra", "base"), ("with space motion", "kin")): i = g.integers(len(A), size=3000); m = np.array([O.m2dark(a, x) for a, x in zip(A[i], g.choice(ZM[k], 3000))]); print("     host %s %s: dark companion %s, P(> 1.35) %.2f, P(> 1.37) %.2f, P(> 1.38) %.2f" % (nm, show(ZM[k]), show(m), *[(m > x).mean() for x in (1.35, 1.37, 1.38)]), flush=True)
A = np.median((lambda C: C[:, 3] / C[:, 11] / np.exp(C[:, 0]) ** (2 / 3))(R["everything"])); print("   dark companion for host masses 0.82, 0.87, 0.94, 0.98, 1.05:", [round(float(O.m2dark(A, x)), 2) for x in (.82, .87, .94, .98, 1.05)])
# 2b. the old positions against the orbit fitted WITHOUT them (Gaia + velocities + Hipparcos)
def sky(q, y): P, e = np.exp(q[0]), q[1]; cw, sw, cO, sO = np.cos(q[5]), np.sin(q[5]), np.cos(q[6]), np.sin(q[6]); E = np.array([O.ecc_anom(2 * np.pi * t / P + q[2], e) for t in np.atleast_1d(y)]); x, z = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); return q[3] * ((cw * sO + sw * cO * q[4]) * x + (-sw * sO + cw * cO * q[4]) * z), q[3] * ((cw * cO - sw * sO * q[4]) * x + (-sw * cO - cw * sO * q[4]) * z)
def where(q, y): t, sn, cs = b.t.values, np.sin(b.th.values), np.cos(b.th.values); W = 1 / np.hypot(b.s.values, np.exp(q[10])); D = fit.design(b, 1); u, v_ = sky(q, t); p = np.linalg.lstsq(D[:, [0, 1, 3, 4]] * W[:, None], (b.w.values - q[11] * D[:, 2] - sn * u - cs * v_) * W, rcond=None)[0]; u, v_ = sky(q, y); return np.array([p[0] + p[2] * y + u[0], p[1] + p[3] * y + v_[0]])
C = R["Gaia + Hipparcos"]; ln = lambda T: h[:2, 3] + (where(C[0], 0.) - h[:2, 3]) * (T + 26.25) / 26.25
for k, r in enumerate(OLD): T = r[1] - 2017.5; m = np.median([where(q, T) for q in C[:: len(C) // 200]], 0); ob = old[2 * k:2 * k + 2, 3]; print("2b. %-11s %.1f: observed %.0f %.0f, orbit %.0f %.0f (chi2 %.1f for 2 numbers), straight line Hipparcos to Gaia %.0f %.0f (chi2 %.0f)" % (r[0], r[1], *ob, *m, (((ob - m) / r[7]) ** 2).sum(), *ln(T), (((ob - ln(T)) / r[7]) ** 2).sum()))
# 3. light along the predicted track of the companion
C = R["everything"]; q = C[C[:, 12].argmax(), :12]
def track(t):
    P, e, a, ci = np.exp(q[0]), q[1], q[3], q[4]; cw, sw, cO, sO = np.cos(q[5]), np.sin(q[5]), np.cos(q[6]), np.sin(q[6]); E = np.array([O.ecc_anom(2 * np.pi * x / P + q[2], e) for x in np.atleast_1d(t)]); x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); m2 = O.m2dark(a / q[11] / P ** (2 / 3), M1[0]); k = -(M1[0] + m2) / m2
    return k * a * ((cw * sO + sw * cO * ci) * x + (-sw * sO + cw * cO * ci) * y), k * a * ((cw * cO - sw * sO * ci) * x + (-sw * cO - cw * sO * ci) * y)
G.get(S); z = np.load(F.LSF); st = F.Star(S, z["C"], lambda x: np.interp(np.abs(x), np.arange(12) * 50 + 25., z["sp"])); X, Y = track(st.t)
def flux(r): D = (X * np.cos(r) + Y * np.sin(r)) * np.sin(st.th) + (Y * np.cos(r) - X * np.sin(r)) * np.cos(st.th); k = st.comp(D)[st.good]; return (k * st.r[st.good]).sum() / (k * k).sum()
n = np.array([flux(r) for r in np.radians(np.arange(20, 341, 10))]); f0 = flux(0); print("3. %d windows, companion %.0f to %.0f mas away: flux ratio on its track %.4f; same track rotated about the star %.4f +- %.4f, largest %.4f; limit G contrast > %.1f mag" % (st.good.sum(), np.hypot(X, Y).min(), np.hypot(X, Y).max(), f0, n.mean(), n.std(), n.max(), -2.5 * np.log10(max(n.max(), f0) + .0004)))
X, Y = track(2027.0 - 2017.5); print("4. prediction for 2027.0: separation %.0f mas, position angle %.0f deg" % (np.hypot(X, Y)[0], np.degrees(np.arctan2(X, Y))[0] % 360))
