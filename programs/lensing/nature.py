"""Nature of the lens with population priors: nature.py source_id G_source A_G. Reweights the lens posterior (flat in the piE vector, theta_E, ln tE, u0, t0) to
rate prior  n(M) rho DL^2 theta_E mu f(mu)  for main-sequence stars, white dwarfs, neutron stars and black holes; stars also carry the raw-window likelihood of their light.
Assumed local densities per pc^3: stars Kroupa-like (0.06 per Msun at 0.5 Msun), WD 0.0045, NS 0.0005, BH 0.0003. Velocity dispersion per axis 35 km/s (NS 200, BH 60) about the mean motion of the disc field."""
import sys, numpy as np, pandas as pd
sys.argv = sys.argv + ([] if len(sys.argv) > 4 else ["1.0"]); exec(open("programs/lensing/dark.py").read().split('print(sid, "visits"')[0])
d2 = pd.read_parquet(f"data/ogle/nest/A{sid}_1.parquet"); d = d2; pi = d.piE.values; M = d.M.values; th = d.thE.values; plxL = d.pirel.values + plxS; DL = 1000 / plxL; ph = np.arctan2(d.pE.values, d.pN.values); mu = -np.c_[np.sin(ph), np.cos(ph)] * d.mu.values[:, None]; ab = np.hypot(*mu.T); lens = mu + np.array([-6.35, .85])
def f2(sv, m0=np.array([-6., 0.])): s_ = np.hypot(sv / 4.74 / DL * 1000, 1.); return np.exp(-.5 * ((lens - m0) ** 2).sum(1) / s_ ** 2) / s_ ** 2
base = M * DL ** 4 * th * ab ** 2 / pi; ga = lambda x, m, s: np.exp(-.5 * ((x - m) / s) ** 2) / s / 2.5066
nMS = np.where(M < .5, .06 * (M / .5) ** -1.3, np.where(M < 1, .06 * (M / .5) ** -2.3, .06 * 2 ** -2.3 * M ** -4.7)) * (M > .08); nWD = .0045 * (.8 * ga(M, .6, .08) + .2 * ga(M, .82, .13)); nNS = .0005 * ga(M, 1.35, .15); nBH = .0003 * ga(np.log(M), np.log(8.), .5) / M
def fms(dm, ag): g = np.interp(np.log(M), np.log(MM), MG) + dm + ag - 5 * np.log10(plxL / 100); f = 10 ** (-.4 * (g - G)); return np.minimum(f / (1 + f), .5)
for infl_ in (1., 1.4):
    s = r0.std(ddof=3) * infl_; W = dict(MS=base * nMS * f2(35.) * np.exp(np.concatenate([lnr(q) for q in [fms(0, AG)]])), WD=base * nWD * f2(35.), NS=base * nNS * f2(200.), BH=base * nBH * f2(60.)); W0 = base * nMS * f2(35.); T = sum(w.sum() for w in W.values())
    print("noise x %.1f:" % infl_, {k: "%.4f" % (w.sum() / T) for k, w in W.items()}, "| without the window test: MS %.3f" % (W0.sum() / (W0.sum() + T - W["MS"].sum())), "eff. samples", {k: int(w.sum() ** 2 / (w * w).sum()) for k, w in W.items()})
q = lambda a, w: np.round([np.sort(a)[np.searchsorted(np.cumsum(w[np.argsort(a)]) / w.sum(), p)] for p in (.16, .5, .84)], 3)
w = W["WD"]; print("if white dwarf: M", q(M, w), "DL pc", q(DL, w), "theta_E", q(th, w), "mu", q(ab, w), "lens pm E, N", q(lens[:, 0], w), q(lens[:, 1], w))
