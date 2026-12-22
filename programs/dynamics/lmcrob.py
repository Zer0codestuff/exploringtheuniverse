"""Robustness of lmcloop.py: stars supplied to the HVS Survey by disc runaways, and central stars fitted together with free disc speed classes, for other disc sizes, LMC masses and cuts. Also the magnitudes of the excess."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics"]
import lmcmix as X, lmcmodel as M
g = np.random.default_rng(7); h0, T0 = X.fit(81.28, -69.78); src = M.g; V = [(100, 200), (200, 300), (300, 400), (400, 500), (500, 700)]
def disc(lo, hi, n=200000):
    class R:
        def __getattr__(s, a): return getattr(src, a)
        def uniform(s, a, b, *z): return src.uniform(lo, hi, *z) if (a, b) == (100, 450) else src.uniform(a, b, *z)
    M.g = R(); o = M.run("disc", n); M.g = src; return o, M.NSV
def go(nm, keep, G=None):
    A, NS, D = [], [], []
    for v in V: o, ns = disc(*v); A.append(X.hist(o).ravel()); NS.append(ns); D.append(o)
    d = M.run("hvs", 200000, (500, 1200, -1)); s = X.hist(d).ravel(); pr = 9.5 / M.NSV * X.EFF; k = np.broadcast_to(keep, (3, 5, 6)).ravel()
    TT = np.vstack([A, T0[0], T0[6:]]) * k; h = h0 * k; j = h + TT.sum(0) + s > 0; TT, h, s_ = TT[:, j], h[j], (s * k)[j]; TT = TT[TT.sum(1) > 0]; S = TT.sum(1); w, f = X.em(h, TT, 3000); w1, f1 = X.em(h, np.vstack([s_, TT]), 3000); c = lambda w, S: w[:5] / S[:5] * np.array(NS) / X.EFF
    R = [];
    for _ in range(60): b = g.poisson(h).astype(float); wb = X.em(b, np.vstack([s_, TT]), 800)[0]; R.append((c(X.em(b, TT, 800)[0], S).sum(), wb[0]))
    R = np.array(R); print("%-34s disc supplies %.1f (%.1f to %.1f) survey stars; central stars with free disc classes %.1f (68%% up to %.1f, 95%% up to %.1f), predicted %.0f; classes %s" % (nm, c(w, S).sum(), *np.percentile(R[:, 0], [16, 84]), w1[0], *np.percentile(R[:, 1], [84, 95]), s_.sum() * pr, w[:5].round(0)), flush=True); return D, w
one = np.ones((3, 1, 1)); D, w = go("reference", one)
q = pd.read_parquet("data/dynamics/lmc/find.parquet"); z = q[(q.th > 5) & (q.ds > 7) & (q.v > 240) & (q.v < 600) & (np.abs(q.phi) < 20)]; b = [13, 15, 16, 17, 17.5, 18, 18.5, 19, 19.5]; f = lambda x: np.histogram(x, b)[0]; print("magnitudes", b, "LMC", f(z[z.field == "lmc"].phot_g_mean_mag), "mirror", f(z[z.field == "mir"].phot_g_mean_mag)); m = pd.concat([d.assign(w=w[i] / len(d)) for i, d in enumerate(D)]); m = m[(m.th > 5) & (m.ds > 7) & (m.v > 240) & (m.v < 600) & (np.abs(m.phi) < 20)]; y = np.histogram(m.G, b, weights=m.w)[0]; print("   disc model shape", (y / y.sum()).round(3), "share of 2.5 to 4 Msun %.2f" % (m.w[m.m.between(2.5, 4)].sum() / m.w.sum()))
go("outside 9 deg only", np.array([0, 1, 1])[:, None, None])
for r in (1., 2.2): M.RD = r; go("disc scale %.1f kpc" % r, one)
M.RD = 1.5
for m in (1e11, 2e11): M.ML = m; go("LMC mass %.0e" % m, one)
