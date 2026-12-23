"""Round 6 forecast 2: as ocbhfore.py, with the share of binaries in the fit free and free to rise towards the centre: w(R) = b0 + b1 / (1 + R^2)^1.5; b0, b1 common to all clusters. ocbhfore2.py"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocbhfore as F
from scipy.optimize import minimize
G = F.G; MQ = np.geomspace(.3, 6, 14); FG = np.array([0, .005, .01, .02, .04, .07, .11]); W2 = (.15, .5, 1.6, 5.)      # km/s, extra width of four binary parts
def parts(s, w, v):
    A, B = F.prep(w); v2 = (v ** 2).sum(1)[:, None]; base = (G * s.M / s.a).values[:, None]; e2 = (s.e.values ** 2)[:, None]; P = np.empty((len(FG), len(MQ), len(s), 1 + len(W2)), "f4")
    for i, f in enumerate(FG):
        for j, q in enumerate(MQ):
            S = q * base * ((1 - f) * A + f * B) + e2
            for k, x in enumerate((0.,) + W2): H = S + x * x; P[i, j, :, k] = (np.exp(-.5 * v2 / H) / H).mean(1)
    return P
def fitf(P, w, gi, ng, extra=None):
    X = (1 + w * w) ** -1.5; X = X - X.mean()                              # mean subtracted so that b0 and b1 are nearly independent
    def nl(p, Pi, full=False):
        b = np.clip(p[0] + p[1] * X, 0., .97); h = np.exp(np.r_[0, p[2:5]]); h /= h.sum(); T = Pi[:, :, 0] * (1 - b) + (Pi[:, :, 1:] @ h.astype("f4")) * b; l = np.log(np.maximum(T, 1e-30)); C = np.add.reduceat(l, st, axis=1); m = C.max(0); c = m + np.log(np.exp(C - m).mean(0)); return c if full else -c.sum()
    st = np.r_[0, np.flatnonzero(np.diff(gi)) + 1]; p = np.array([.2, .0, .5, .0, -1.]); O = []
    for Pi in P: z = minimize(nl, p, args=(Pi,), method="Powell", bounds=[(.01, .9), (-1, 1.5), (-4, 4), (-4, 4), (-5, 4)], options=dict(xtol=1e-2, ftol=1e-7, maxiter=8)); p = z.x; O.append((-z.fun, *z.x))
    return np.array(O)
def best(O):
    k = O[:, 0].argmax(); a, b = max(k - 1, 0), min(k + 2, len(FG)); f = FG[k]
    if 0 < k < len(FG) - 1: c = np.polyfit(FG[a:b], O[a:b, 0], 2); f = -c[1] / 2 / c[0] if c[0] < 0 else f
    return f, O[k, 0] - O[0, 0], O[k, 2]
if __name__ == "__main__":
    c, m = F.sample(); s = F.setup(c, m); s = s[(s.e < .1) & (s.groupby("ID").G.transform("size") > 60)].sort_values("ID", kind="stable").reset_index(drop=True); gi = s.groupby("ID").ngroup().values; print("stars", len(s), "clusters", gi.max() + 1, flush=True)
    for f, bn, seg in ((0, .2, .8), (0, .35, .5), (.01, .35, .5), (.02, .35, .5), (.04, .35, .5), (.02, .2, .8), (0, .5, .6)):
        o = []
        for j in range(4): w, v = F.fake(s, f, bn, seg, np.random.default_rng(100 * j + int(1000 * f) + int(10 * bn))); o.append(best(fitf(parts(s, w, v), w, gi, gi.max() + 1)))
        o = np.array(o); print(f"true f {f:.3f} binaries {bn} size {seg}: best f {o[:, 0].mean():.4f} +- {o[:, 0].std():.4f}, gain {np.round(o[:, 1], 1)}, slope of binary share {o[:, 2].mean():.2f}", flush=True)
