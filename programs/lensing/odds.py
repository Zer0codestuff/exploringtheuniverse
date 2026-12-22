"""Relative odds of the lens classes for one event: odds.py source_id mode ra dec pmra pmdec plx eplx. Prior rate density n(D) D^2 theta_E mu p(M) f(velocity) over the joint_ground.py posterior (flat in theta_E, piE vector, ln tE), densities and velocities of galmodel.py.
Light: normal stars must fit in the light left by the fit (blend mode). Pairs: close pairs of white dwarfs (6% of white dwarfs, total mass of two draws) and of normal stars (20% of stars)."""
import os, sys, numpy as np, pandas as pd; sys.path[:0] = [".", "programs/allsky", "programs/lensing"]
from astropy.coordinates import SkyCoord; import galmodel as G
s, mode = sys.argv[1:3]; ra, de, pa, pd_, plx, eplx = map(float, sys.argv[3:9]); WF = [float(v) for v in os.environ["WF"].split(",")] if "WF" in os.environ else None; d = pd.read_parquet(f"data/lensing/auto/{s}/joint_{mode}.parquet"); g = np.random.default_rng(1); ps = np.clip(g.normal(plx, eplx, len(d)), .02, None); D = 1000 / (d.pi_rel + ps); M, th, mu, pi = d.M.values, d.thE.values, d.mu.values, d.piE.values
c = SkyCoord(ra, de, unit="deg").galactic.cartesian.xyz.value; e = 1e-5; p2 = SkyCoord(ra, de + e, unit="deg").galactic.cartesian.xyz.value; no = (p2 - c) / np.linalg.norm(p2 - c); ea = np.cross(no, c)
P = D.values[:, None] * c; X, Y = P[:, 0] - 8200, P[:, 1]; Rg = np.hypot(X, Y); z = np.abs(P[:, 2] + 20); me = pa - mu * d.piE_E / pi; mn = pd_ - mu * d.piE_N / pi; k = 4.74 * D / 1000; rot = np.stack([Y / Rg, -X / Rg, 0 * X], 1)
def pdf(kind, n=200000):
    if kind == "WD+WD": m = G.mass("WD", n, g) + G.mass("WD", n, g)
    elif kind == "MS+MS": m = G.mass("MS", n, g); m = m + m * g.uniform(.3, 1, n)
    elif kind == "WD": m = np.r_[np.clip(g.normal(.60, .07, int(.8 * n)), .4, 1.38), np.clip(g.normal(.80, .17, n - int(.8 * n)), .5, 1.38)]      # field white dwarfs with a high-mass tail
    else: m = G.mass(kind, n, g)
    h, b = np.histogram(np.log(m), 80, density=True); return np.interp(np.log(M), .5 * (b[1:] + b[:-1]), h, 0, 0) / M
f = 1 - d.fs.values if "fs" in d else np.zeros(len(d)); m_ = np.array([.08, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1., 1.1, 1.2, 1.4, 1.6, 2., 3.]); MG = np.array([16., 14.3, 11.7, 10.6, 9.8, 8.9, 7.9, 6.9, 6.1, 5.4, 4.7, 4.3, 3.9, 3.2, 2.8, 2., .5]); st = pd.read_csv(f"data/lensing/auto/{s}/stars.csv").gm[0]
lum = lambda n: 10 ** (-.4 * (np.interp(M / n, m_, MG) - 2.5 * np.log10(n) + 5 * np.log10(D) - 5 + .5 - st)); R = {}; W_ = {}
for kind, dens, sg, base in (("MS", .081, 33, "MS"), ("MS+MS", .016, 33, "MS"), ("WD", 4.7e-3, 38, "WD"), ("WD+WD", 2.8e-4, 38, "WD"), ("NS", 1e-3, 200, "NS"), ("BH", 1.7e-4, 60, "BH")):
    rho = dens * np.exp(-(Rg - 8200) / 2600) * (.9 * np.exp(-z / G.H[base]) + .1 * np.exp(-z / 900)); V = 236. * (.7 if kind == "NS" else 1.) * rot - np.array([12.9, 245.6, 7.8]); q = (k * me - V @ ea) ** 2 + (k * mn - V @ no) ** 2; fv = np.exp(-.5 * q / sg ** 2) / (2 * np.pi * sg ** 2) * k ** 2
    w = pdf(kind) * rho * D ** 2 * D ** 2 / 1000 * th * mu * fv * mu * 2 * M * mu / (1. if '_sc' in mode else pi); fl = 0 * M if kind[:2] != "MS" else np.asarray(lum(1 if kind == "MS" else 2)); fl = fl / (1 + fl)
    ok = np.exp(-.5 * ((np.minimum(fl, .7) - f) / .03) ** 2) if mode.startswith("blend") else np.exp(-.5 * (fl / .08) ** 2)                # blend: light share of the class must equal that of the posterior draw (flat prior on it)
    if WF: ok = ok * np.exp(-.5 * ((.82 * fl * (1 - fl) - WF[0]) / WF[1]) ** 2)                                                      # raw Gaia windows: f(1-f) measured with error, recovery .82 from injections
    w = np.asarray(w * ok); W_[kind] = w; R[kind] = w.mean(); i = np.argsort(M); cw = np.cumsum(w[i]) / max(w.sum(), 1e-300); R[kind + "_M"] = [round(float(np.interp(x, cw, M[i])), 2) for x in (.16, .5, .84)]; R[kind + "_n"] = w.sum() ** 2 / max((w ** 2).sum(), 1e-300)
T = sum(R[k_] for k_ in ("MS", "MS+MS", "WD", "WD+WD", "NS", "BH")); print(s, mode, "D pc", np.quantile(D, [.16, .5, .84]).round(0)); [print("  %-6s %.4f  mass if this class %s  (effective samples %.0f)" % (k_, R[k_] / T, R[k_ + "_M"], R[k_ + "_n"])) for k_ in ("MS", "MS+MS", "WD", "WD+WD", "NS", "BH")]

if "NOSTARS" in os.environ:                                                                                    # normal stars excluded by the SED (sed_fit.py): odds and mass over the compact classes only
    k = ("WD", "WD+WD", "NS", "BH"); w = sum(W_[a] for a in k); i = np.argsort(M); cw = np.cumsum(w[i]) / w.sum(); print("  compact only:", " ".join("%s %.3f" % (a, W_[a].sum() / w.sum()) for a in k), "| Galactic-prior mass", [round(float(np.interp(x, cw, M[i])), 2) for x in (.025, .16, .5, .84, .975)], "P(M<1.4) %.3f" % (w[M < 1.4].sum() / w.sum()), "distance", [round(float(x)) for x in np.interp((.16, .5, .84), np.cumsum(w[np.argsort(D.values)]) / w.sum(), np.sort(D.values))])
