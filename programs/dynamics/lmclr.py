"""The statistic fixed before looking (lmcfind.py likelihood ratio, 500 to 1500 km/s from the centre) applied to mock stars of every origin, and the rate near the LMC relative to the HVS Survey."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcmodel as M, lmcnear as N
from sklearn.mixture import GaussianMixture; from scipy.stats import gamma, poisson
q = pd.read_parquet("data/dynamics/lmc/find.parquet"); m = q[q.field == "mir"]; C = lambda x: np.c_[x.ml, x.mb, (x.phot_g_mean_mag - 18) * .7, x.bp_rp * 8]; g = GaussianMixture(8, random_state=1, reg_covar=.02).fit(C(m)); g2 = GaussianMixture(8, random_state=1); g2.weights_, g2.means_, g2.covariances_ = g.weights_, g.means_[:, 2:], g.covariances_[:, 2:, 2:]; g2.precisions_cholesky_ = np.linalg.cholesky(np.linalg.inv(g2.covariances_))
def lr(d):
    n, el, eb = N.vec(d.gl.values, d.gb.values); n0 = N.n0[0]; w = -(n0 - (n @ n0)[:, None] * n); w /= np.linalg.norm(w, axis=1)[:, None]; p = np.cross(n, w); pm = d.ml.values[:, None] * el + d.mb.values[:, None] * eb; d = d.assign(rr=(pm * w).sum(1), rt=(pm * p).sum(1), sr=N.VL @ w.T / N.K / N.DL, st=N.VL @ p.T / N.K / N.DL, ep=.04 * 10 ** (.25 * np.maximum(d.G - 17, -2)), phot_g_mean_mag=d.G)
    return N.like(d) / (np.exp(g.score_samples(C(d)) - g2.score_samples(C(d)[:, 2:])) + 1e-4)
A = lambda d: d[d.th.between(4, 31) & (d.ds > 7) & (d.vr > 1)]; q["vr"] = np.hypot(q.rr - q.sr, q.rt - q.st); D = A(q); TH = [1, 3, 10, 30]; cnt = lambda F: [int(((D.LR > t) & (D.field == F)).sum()) for t in TH]; o, b = cnt("lmc"), cnt("mir"); print("LR above", TH, "| LMC", o, "| mirror", b); E = .92; rng = np.random.default_rng(0)
for ran in ((4, 10), (10, 17), (17, 31)): z = D[D.th.between(*ran)]; print("   distance", ran, "LMC", [int(((z.LR > t) & (z.field == "lmc")).sum()) for t in TH], "mirror", [int(((z.LR > t) & (z.field == "mir")).sum()) for t in TH])
P = {}
for nm, kind, law in (("bh 500-1200 log", "hvs", (500, 1200, -1)), ("bh v^-3", "hvs", (400, 1500, -3)), ("bh v^-5", "hvs", (400, 1500, -5)), ("bh 700-1500", "hvs", (700, 1500, 0)), ("disc", "disc", None), ("smc", "smc", None)):
    d = M.run(kind, 200000, law); k = 9.5 / M.NSV * E; f = 1 / np.cos(np.radians(d.th)); d["vr"] = d.v / N.K / N.DL * f; a = A(d); s = a.sample(min(2500, len(a)), random_state=1); L = lr(s); fr = np.array([(L > t).mean() for t in TH])
    if kind == "hvs":
        pr = fr * len(a) * k; out = []
        for i, t in enumerate(TH):
            sv = rng.gamma(9.5, 1, 40000) / 9.5; bg = rng.gamma(b[i] + 1, 1, 40000); S = np.linspace(0, 3, 301); post = np.array([poisson.pmf(o[i], x * pr[i] * sv + bg).mean() for x in S]); cu = np.cumsum(post) / post.sum(); out.append("%.2f" % S[np.searchsorted(cu, .95)])
        print("%-16s predicted" % nm, pr.round(1), "| excess", np.subtract(o, b), "| 95%% limit on rate/prediction if ALL excess is black hole:" , out, flush=True)
    else: print("%-16s share above threshold" % nm, fr.round(3), "share faster than 400 km/s", (s.v > 400).mean().round(3), flush=True)
