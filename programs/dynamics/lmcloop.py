"""(1) Injection test of the limit in lmcmix.py. (2) Ejection speeds of the disc runaways fitted near the LMC, carried to the footprint of the HVS Survey: how many of its ~9.5 LMC stars do they supply?"""
import sys, numpy as np; sys.path[:0] = ["programs/dynamics"]
import lmcmix as X, lmcmodel as M
g = np.random.default_rng(5); h, T = X.fit(81.28, -69.78); d, k = X.run["500 to 1200"]; s = X.hist(d).ravel(); w, _ = X.em(h, T); m0 = w @ (T / T.sum(1, keepdims=True).clip(1e-9)); pr = s.sum() * k
for n in (0, 16, pr): r = [X.limit(g.poisson(m0 + n * s / s.sum()).astype(float), T, s) for _ in range(12)]; print("injected %4.1f central stars: found median %.1f (%.1f to %.1f); limit median %.1f, limit below the truth in %d of 12" % (n, np.median([x[0] for x in r]), min(x[0] for x in r), max(x[0] for x in r), np.nanmedian([x[2] for x in r]), sum(x[2] < n for x in r)), flush=True)
V = [(100, 200), (200, 300), (300, 400), (400, 500), (500, 700)]; A, NS = [], []
import types; src = M.g
def disc(lo, hi, n=400000):
    U = M.g.uniform
    class R:                                                     # same generator, only the ejection speed range changes
        def __getattr__(s, a): return getattr(src, a)
        def uniform(s, a, b, *z): return src.uniform(lo, hi, *z) if (a, b) == (100, 450) else src.uniform(a, b, *z)
    M.g = R(); o = M.run("disc", n); M.g = src; return o, M.NSV
for v in V: o, ns = disc(*v); A.append(X.hist(o)); NS.append(ns); print("disc", v, "near", int(A[-1].sum()), "in survey", ns, flush=True)
smc = T[0]; bg = T[6:]; TT = np.vstack([[a.ravel() for a in A], smc, bg]); S = TT.sum(1); w, f = X.em(h, TT, 4000); print("ejection speed classes", V, "stars near the LMC:", w[:5].round(1)); R = []
for _ in range(200): b = X.em(g.poisson(h).astype(float), TT, 1200)[0]; R.append(b[:5] / S[:5] * np.array(NS) / X.EFF)
R = np.array(R); c = w[:5] / S[:5] * np.array(NS) / X.EFF; print("survey stars supplied by disc runaways, by speed class", c.round(2), "total %.1f (68%%: %.1f to %.1f; 95%%: %.1f to %.1f), HVS Survey has 9 to 10" % (c.sum(), *np.percentile(R.sum(1), [16, 84, 2.5, 97.5])))
