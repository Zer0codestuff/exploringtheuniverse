"""Limit on stars from ONE point (black hole anywhere within 4 deg of the LMC centre) on top of disc runaways with a free amplitude in every speed bin, SMC runaways and the mirror background. Then the ratio to the HVS Survey prediction."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcmodel as M, lmcnear as N
import astropy.units as u; from astropy.coordinates import SkyCoord
from scipy.optimize import nnls, minimize
q = pd.read_parquet("data/dynamics/lmc/find.parquet"); q["fld"] = q.field; c = SkyCoord(l=q.gl.values * u.deg, b=q.gb.values * u.deg, frame="galactic").icrs; q["ra"], q["dec"], q["G"] = c.ra.deg, c.dec.deg, q.phot_g_mean_mag; q = q[["fld", "source_id", "ra", "dec", "gl", "gb", "ml", "mb", "G", "bp_rp"]]
P0 = SkyCoord(81.28, -69.78, unit="deg"); E = [[4, 9, 14, 30], [240, 300, 400, 600, 1000, 2000], [0, 5, 10, 20, 40, 80, 180]]
def setc(ra, dec):
    s = SkyCoord(ra, dec, unit="deg").galactic; n, _, _ = N.vec(np.array([s.l.deg]), np.array([s.b.deg])); N.n0 = n; M.N.n0 = n
def hist(d): d = d[(d.ds > 7) & (d.bp_rp < .03)]; return np.histogramdd(np.c_[d.th, d.v, np.abs(d.phi)], E)[0]
def em(h, T, n=1500):
    w = np.full(len(T), h.sum() / len(T)); A = T / T.sum(1, keepdims=True).clip(1e-9)
    for _ in range(n): w = w * (A @ (h / (w @ A).clip(1e-12)))
    m = w @ A; return w, 2 * (m - h * np.log(m.clip(1e-12))).sum()
run = {}; EFF = .92
for nm, law in (("500 to 1200", (500, 1200, -1)), ("v^-3 from 400", (400, 1500, -3)), ("v^-5 from 400", (400, 1500, -5)), ("700 to 1500", (700, 1500, 0))): d = M.run("hvs", 300000, law); run[nm] = (d, 9.5 / M.NSV * EFF)
disc, smc = M.run("disc", 600000), M.run("smc", 300000)
def fit(ra, dec, show=False):
    setc(ra, dec); o = M.obs(q.copy()); hL, hB = hist(o[o.fld == "lmc"]), hist(o[o.fld == "mir"]); D = hist(M.obs(disc.copy())); S = hist(M.obs(smc.copy())); T = [S.ravel()]
    for j in range(5): x = np.zeros_like(D); x[:, j] = D[:, j] + .02 * D[:, max(j - 1, 0)]; T.append(x.ravel())
    b = hB + .25 * hB.mean(0, keepdims=True) + .02
    for j in ((0, 1), (2, 3), (4, 4)): x = np.zeros_like(b); x[:, j[0]:j[1] + 1] = b[:, j[0]:j[1] + 1]; T.append(x.ravel())
    return hL.ravel(), np.array(T)
def limit(h, T, s):
    f0 = em(h, T)[1]; w, f1 = em(h, np.vstack([s, T])); t = s / s.sum(); up = np.nan; pr = []
    for n in np.arange(1, 90, 1.5):
        k = T / T.sum(1, keepdims=True).clip(1e-9); w_ = np.full(len(T), h.sum() / len(T))
        for _ in range(500): w_ = w_ * (k @ (h / (w_ @ k + n * t).clip(1e-12)))
        m = w_ @ k + n * t; f = 2 * (m - h * np.log(m.clip(1e-12))).sum(); pr.append((n, f))
        if n > w[0] and f - f1 > 2.71: up = n; break
    return w[0], f0 - f1, up
if __name__ == "__main__":
    h, T = fit(81.28, -69.78); g = np.random.default_rng(2)
    for nm, (d, k) in run.items():
        s = hist(d).ravel(); n, gain, up = limit(h, T, s); pr = s.sum() * k; sv = g.gamma(9.5, 1, 20000) / 9.5; print("speeds %-14s central stars %.1f (gain %.1f), 95%% < %.1f; predicted %.0f; chance that the prediction, with the Poisson error of the survey, is below the limit: %.3f" % (nm, n, gain, up, pr, (pr * sv < up).mean()), flush=True)
    d, k = run["500 to 1200"]; s = hist(d).ravel(); print("scan of the source position (offsets in deg east, north): stars, gain, 95% limit"); R = []
    for y in (-3, -1.5, 0, 1.5, 3):
        for x in (-3, -1.5, 0, 1.5, 3): h, T = fit(81.28 + x / np.cos(np.radians(-69.78 + y)), -69.78 + y); R.append((x, y, *limit(h, T, s))); print("  %+.1f %+.1f: %.1f, %.1f, < %.1f" % R[-1], flush=True)
