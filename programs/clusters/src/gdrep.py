"""Round 9b: true velocity spread of the thin stream from repeated DESI DR1 measurements: what stays the same between programmes (stream) and what does not (errors, close pairs)."""
import sys, itertools, numpy as np, pandas as pd; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import gdfit as F
m = F.stars(); D = F.data(m); D["bin"] = np.zeros(len(m), int); S = F.run(D, 1, 12000); t = np.median(S, 0); x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); T = t[10:22].reshape(4, 3)
pt, pc = F.lnL(t, dict(D, v=T[1] @ P, ev=D["ev"] * 0 + 1e4), each=True); c = 1e4 * 2.50663 / (2 * F.W["v"]); Z = (1 - pt - pc) + c * (pt + pc); pt = c * pt / Z; print("thin, chosen without velocity:", (pt > .7).sum())
m["base"] = m.V_LOS - (D["v"] - T[1] @ P); d = pd.read_parquet("data/clusters/r10/desi/dr1.parquet"); d["pp"] = d.SURVEY + "/" + d.PROGRAM; q = m[pt > .7][["SOURCE_ID", "base", "phi1"]].merge(d, left_on="SOURCE_ID", right_on="REF_ID"); q["r"] = q.VRAD - q.base; q = q[(q.r.abs() < 60) & (q.VRAD_ERR < 10)]
c = q.pp.value_counts(); q["pp"] = q.pp.where(q.pp.map(c) >= 8, "other"); names = sorted(q.pp.unique()); q["ip"] = q.pp.map(names.index); G = [(g.r.values, g.VRAD_ERR.values, g.ip.values) for _, g in q.groupby("SOURCE_ID")]; print("stars %d, with two or more programmes %d, rows %d" % (len(G), sum(len(g[0]) > 1 for g in G), len(q)), dict(q.pp.value_counts()))
def lnL(p, G, mode):
    s, f, fb, sb = np.exp(p[0]), np.exp(p[1]), 1 / (1 + np.exp(-p[2])), np.exp(p[3]); mu = p[4:]; L = -.5 * (((p[1] - np.log(1.5)) / .4)**2 + ((p[2] + 2.7) / .5)**2 + ((p[3] - 2.4) / .3)**2 + ((mu / 3)**2).sum()) + p[0] - s / 5
    for r, e, i in G:
        z = r - mu[i]; n = len(z); a = 0.
        for o in itertools.product((0, 1), repeat=n) if n < 4 else [(0,) * n] + [tuple(int(k == j) for k in range(n)) for j in range(n)] + [(1,) * n]:
            o = np.array(o); v = e**2 + f * f + o * sb * sb; w = 1 / v; A = w.sum() + 1 / s**2; B = (w * z).sum(); a += np.exp(np.log(np.where(o, fb, 1 - fb)).sum() - .5 * np.log(v).sum() - np.log(s) - .5 * np.log(A) - .5 * ((w * z * z).sum() - B * B / A) - .919 * n)
        L += np.log(.97 * a + .03 * 100.**-n)
    return L
def mc(G, n=9000, seed=0):
    rng = np.random.default_rng(seed); x = np.r_[.3, .4, -2.7, 2.4, np.zeros(len(names))]; C = np.diag(np.r_[.3, .2, .3, .2, np.full(len(names), .4)]**2); f = lambda y: lnL(y, G, 0); L = f(x); out = []; sc = .5; acc = 0; c = np.linalg.cholesky(C)
    for i in range(n):
        y = x + sc * c @ rng.normal(size=len(x)); l = f(y)
        if np.log(rng.random()) < l - L: x, L = y, l; acc += 1
        out.append(x)
        if i % 300 == 299:
            sc *= np.exp(acc / 300 - .25); acc = 0
            if i in range(1199, n // 3, 600): c = np.linalg.cholesky(np.cov(np.array(out[i // 2:]).T) * 5.8 / len(x) + 1e-8 * np.eye(len(x))); sc = 1.
    return np.array(out[n // 3:])
q5 = lambda s: "%.2f (%.2f %.2f; %.2f %.2f)" % tuple(np.exp(np.percentile(s, [50, 16, 84, 2.5, 97.5])))
R = [g for g in G if len(g[0]) > 1]; X = mc(R); print("repeated stars: true spread", q5(X[:, 0]), "| floor", q5(X[:, 1]), "| zero points", dict(zip(names, np.median(X[:, 4:], 0).round(2))), flush=True)
X = mc(G, seed=1); print("all stars     : true spread", q5(X[:, 0]), "| floor", q5(X[:, 1]), "| pairs %.3f" % np.median(1 / (1 + np.exp(-X[:, 2]))), flush=True)
rng = np.random.default_rng(5)
for s0 in (.5, 1., 2., 3., 4.):
    g = [(rng.normal(0, s0) + rng.normal(0, 1, len(e)) * np.sqrt(e**2 + 1.65**2 + 144 * (rng.random(len(e)) < .06)), e, i) for r, e, i in G]; print("artificial, true %.1f:" % s0, q5(mc(g, 5000, 2)[:, 0]), flush=True)
