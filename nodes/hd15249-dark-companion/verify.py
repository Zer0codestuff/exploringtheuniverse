"""Re-derive the headline numbers about HD 15249 from public data (Gaia DR4 epoch astrometry, epoch velocities, epoch images, Hipparcos). About 5 minutes.
Needs numpy, scipy, pandas, pyarrow, numba, requests, astropy. Downloads are cached in ./cache."""
import os, sys, numpy as np, pandas as pd, requests
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "lib")); K = os.path.join(H, "cache"); os.makedirs(K + "/img", exist_ok=True)
import gdr4.epochs as ep; ep.CACHE = K + "/epoch"
from gdr4 import fit
import orbit as O, epimg_fit as F, epimg_get as G
F.O = G.O = K + "/img"; F.LSF = H + "/epimg_lsf.npz"; S = 4633684295458208128; M1 = (.98, .07); show = lambda x, f="%.2f": (f + " [" + f + ", " + f + "]") % tuple(np.percentile(x, [50, 2.5, 97.5]))
raw = ep.fetch([S])[S]; b = ep.load(S); rv = O.rvget(ep.fetch([S], "EPOCH_PARAMETERS_RVS_SINGLE")[S]); ra0, de0 = float(raw.ra0.iloc[0]), float(raw.dec0.iloc[0])
f5, f9 = fit.linear(b, 1), fit.linear(b, 3); print("1. %d transits, %d velocities; curvature of the path: delta lnL %.0f over a single star" % (len(b), len(rv[0]), f9["lnL"] - f5["lnL"]))
# Hipparcos 2 position and the proper motion of Brandt (2021, ApJS 254, 42), both at 1991.25
try:
    v = lambda cat, cols: [l for l in requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": cat, "HIP": "10978", "-out": cols}, timeout=60).text.split("\n") if l and l[0] != "#"][3].split("\t"); ra, de = map(float, v("I/311/hip2", "RArad DErad")); pr, pd_ = map(float, v("J/ApJS/254/42", "pmRAhip pmDEhip")); src = "VizieR"
except Exception: ra, de, pr, pd_, src = 35.35472441, -77.64551595, 81.897, 67.842, "stored copy (VizieR not reachable)"
T = 1991.25 - 2017.5; h = np.array([[0, T, 0, (ra - ra0) * np.cos(np.radians(de0)) * 3.6e6, 1.], [0, T, 1, (de - de0) * 3.6e6, 1.], [1, T, 0, pr, .84], [1, T, 1, pd_, .922]]); print("   Hipparcos values from", src)
# 2. orbits
seed = np.load(H + "/start.npy"); g = np.random.default_rng(1); R = {}
for lab, hh, vv in (("Gaia astrometry + velocities", O.NOH, rv), ("Gaia + Hipparcos", h, rv), ("Gaia astrometry + Hipparcos, no velocities", h, tuple(x[:0] for x in rv))):
    o, C = O.fit(S, 13.29, M1[0], vv, H_=hh, ns=3000, extra=list(seed)); R[lab] = C; A = C[:, 3] / C[:, 11] / np.exp(C[:, 0]) ** (2 / 3); i = g.integers(len(A), size=3000); m1 = g.normal(*M1, 3000); m = np.array([O.m2dark(a, x) for a, x in zip(A[i], m1)])
    print("2. %-42s lnL %.1f, P %s yr, e %s, parallax %s, light test f = %s, mass function %s, dark companion %s Msun for a host of %.2f +- %.2f, P(> 1.38) = %.3f" % (lab, o["lnL"], show(np.exp(C[:, 0])), show(C[:, 1]), show(C[:, 11], "%.3f"), show(C[:, 8]), show(A ** 3, "%.3f"), show(m), *M1, (m > 1.38).mean()), flush=True)
A = np.median((lambda C: C[:, 3] / C[:, 11] / np.exp(C[:, 0]) ** (2 / 3))(R["Gaia + Hipparcos"])); print("   dark companion for host masses 0.85, 0.91, 0.98, 1.05, 1.08:", [round(float(O.m2dark(A, x)), 2) for x in (.85, .91, .98, 1.05, 1.08)])
# 3. light along the predicted track of the companion
C = R["Gaia + Hipparcos"]; q = C[C[:, 12].argmax(), :12]
def track(t):
    P, e, a, ci = np.exp(q[0]), q[1], q[3], q[4]; cw, sw, cO, sO = np.cos(q[5]), np.sin(q[5]), np.cos(q[6]), np.sin(q[6]); E = np.array([O.ecc_anom(2 * np.pi * x / P + q[2], e) for x in np.atleast_1d(t)]); x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); m2 = O.m2dark(a / q[11] / P ** (2 / 3), M1[0]); k = -(M1[0] + m2) / m2
    return k * a * ((cw * sO + sw * cO * ci) * x + (-sw * sO + cw * cO * ci) * y), k * a * ((cw * cO - sw * sO * ci) * x + (-sw * cO - cw * sO * ci) * y)
G.get(S); z = np.load(F.LSF); st = F.Star(S, z["C"], lambda x: np.interp(np.abs(x), np.arange(12) * 50 + 25., z["sp"])); X, Y = track(st.t)
def flux(r): D = (X * np.cos(r) + Y * np.sin(r)) * np.sin(st.th) + (Y * np.cos(r) - X * np.sin(r)) * np.cos(st.th); k = st.comp(D)[st.good]; return (k * st.r[st.good]).sum() / (k * k).sum()
n = np.array([flux(r) for r in np.radians(np.arange(20, 341, 10))]); f0 = flux(0); print("3. %d windows, companion %.0f to %.0f mas away: flux ratio on its track %.4f; same track rotated about the star %.4f +- %.4f, largest %.4f; limit G contrast > %.1f mag" % (st.good.sum(), np.hypot(X, Y).min(), np.hypot(X, Y).max(), f0, n.mean(), n.std(), n.max(), -2.5 * np.log10(max(n.max(), f0) + .0004)))
X, Y = track(2027.0 - 2017.5); print("4. prediction for 2027.0: separation %.0f mas, position angle %.0f deg" % (np.hypot(X, Y)[0], np.degrees(np.arctan2(X, Y))[0] % 360))
