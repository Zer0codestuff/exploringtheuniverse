"""Is there the light of a star in a DESI quasar spectrum? Model: smooth cubic spline (knots every <step> A, takes the quasar) + b x star template (F, G, K; DESI redrock, first component plus others projected on a normal star), scaled so that b = 1 is a star of magnitude r. The same fit at 400 wrong velocities (redshift 0.004 to 0.3 and blueshifts) gives the noise.
usage: starin.py <spectrum.csv> <r magnitude of B> [step] [first and last wavelength]"""
import sys, numpy as np, pandas as pd; from astropy.io import fits; from scipy.interpolate import BSpline
d = pd.read_csv(sys.argv[1]); rB = float(sys.argv[2]); st = float(sys.argv[3]) if len(sys.argv) > 3 else 80.; lo, hi = (float(sys.argv[4]), float(sys.argv[5])) if len(sys.argv) > 5 else (3750, 9200); d = d[(d.ivar > 0) & d.wave.between(lo, hi)]; tel = [(5570, 5585), (5885, 5900), (6295, 6305), (6860, 6930), (7160, 7340), (7590, 7700), (8130, 8370), (8940, 9200)]
for a, b in tel: d = d[~d.wave.between(a, b)]
x, y, w = d.wave.values, d.flux.values, d.ivar.values; k = np.arange(3700 - 3 * st, 9260 + 3 * st, st); B = BSpline.design_matrix(x, k, 3).toarray(); B = B[:, B.sum(0) > 0]
for _ in range(3):      # clip bad pixels against the smooth fit
    c = np.linalg.solve((B * w[:, None]).T @ B + 1e-9 * np.eye(B.shape[1]), B.T @ (w * y)); r = (y - B @ c) * np.sqrt(w); s = 1.48 * np.median(abs(r)); w = np.where(abs(r) > 5 * max(s, 1), 0, w)
rw = (x > 0); print("pixels", (w > 0).sum(), "chi2 of the smooth fit", round((r[w > 0] ** 2).mean(), 3), "flux r", np.average(y[rw], weights=w[rw]).round(2))
fr = 10 ** (-.4 * (rB + 48.6)) * 2.998e18 / 6300 ** 2 * 1e17; W = w[:, None]; Mi = np.linalg.inv((B * W).T @ B + 1e-9 * np.eye(B.shape[1]))
def amp(T): p = T - B @ (Mi @ (B.T @ (w * T))); v = (p * w * p).sum(); return (p * w * y).sum() / v, v ** -.5
for t in "AFGKM":
    h = fits.open(f"data/lensing/qso/spec/star/rr_{t}.fits")[0]; T = h.data[0] if h.data.ndim > 1 else h.data; T = T * np.sign(np.median(T)); l = h.header["CRVAL1"] + h.header["CDELT1"] * np.arange(len(T)); l = 10 ** l if h.header["CRVAL1"] < 10 else l; T = T / np.mean(T[(l > 5600) & (l < 7000)]) * fr
    f = lambda z: amp(np.interp(x / (1 + z), l, T)); V = [(f(z), z) for z in np.arange(-.0015, .00151, .0001)]; b = max(V, key=lambda q: q[0][0] / q[0][1]); nul = np.array([max((f(z0 + z) for z in np.arange(-.0015, .00151, .0003)), key=lambda q: q[0] / q[1]) for z0 in np.r_[np.arange(-.05, -.004, .0008), np.arange(.004, .2, .0006)]]); a0 = f(0.)
    print(t, "at rest: b = %.2f +- %.2f" % a0, "| best within 450 km/s: b = %.2f +- %.2f at %.0f km/s, S/N %.1f" % (*b[0], b[1] * 299792, b[0][0] / b[0][1]), "| wrong velocities: b scatter %.2f, best S/N 50%%, 95%%, max: %s" % (nul[:, 0].std(), np.percentile(nul[:, 0] / nul[:, 1], [50, 95, 100]).round(1)))
if "profile" in sys.argv:
    for t in "GK":
        h = fits.open(f"data/lensing/qso/spec/star/rr_{t}.fits")[0]; T = h.data[0]; T = T * np.sign(np.median(T)); l = h.header["CRVAL1"] + h.header["CDELT1"] * np.arange(len(T)); l = 10 ** l if h.header["CRVAL1"] < 10 else l; T = T / np.mean(T[(l > 5600) & (l < 7000)]) * fr; V = np.arange(-600, 601, 50); print(t, "velocity: b", {int(v): round(float(amp(np.interp(x / (1 + v / 299792), l, T))[0]), 2) for v in V}, "error", round(float(amp(np.interp(x, l, T))[1]), 2))
        y0 = y.copy(); O = []
        for v in (-300, -200, -100, 0, 100, 200): y = y0 + np.interp(x / (1 + v / 299792), l, T); O.append((v, round(float(amp(np.interp(x / (1 + v / 299792), l, T))[0]), 2)))
        y = y0; print("   with a star of b = 1 added at v: b found", O)
