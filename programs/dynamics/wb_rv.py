"""POST HOC: is the RV excess of low-acceleration pairs gravity or RV noise/hidden companions? Tests: error scale k, tighter errors, dependence on noise, and the same noise-level pairs at high acceleration."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import wbfit as F; from wb_posthoc import load, vz
c = load(); p = c[c.C2].copy(); e = np.hypot(p.radial_velocity_error1, p.radial_velocity_error2); p["e0"] = e; p["dv"] = p.radial_velocity2 - p.radial_velocity1; p = p[np.isfinite(p.dv) & (e < 1)]
rng = np.random.default_rng(4); u = rng.uniform(0, 1, (400000, 5)); u[:, 0] = np.where(rng.random(len(u)) < .15, .7 * u[:, 4], u[:, 0] ** (1 / 3.2) * .9999); o = vz(u); y0 = [np.abs(o[rng.random(len(o)) < (o[:, 2] / 2) ** b, 0])[:1000] for b in F.BETA]
X = lambda d: np.c_[np.ones(len(d)), d.M1 - d.M2, d.M1 - .9, (d.M1 - .9) ** 2]
def zero(q):
    k = q.lg > -8.5; cc = np.zeros(4); A = X(q[k]); s2 = (q.e0[k] ** 2 + .01 + (.45 * q.vc[k]) ** 2).values
    for _ in range(40): r = q.dv[k].values - A @ cc; w = 1 / s2 / (1 + r ** 2 / s2 / 6); cc = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * q.dv[k].values))
    return cc
G = np.arange(0, 4.01, .1); Q = np.linspace(0, .5, 26); KE = np.arange(.8, 1.81, .05)
def L(d, g, k, qf, wid=8):
    r, ee, vc = d.r.values[:, None], np.hypot(k * d.e0.values, .1)[:, None], d.vc.values[:, None]; b = int(np.clip(np.digitize(d.lg.median(), F.GB) - 1, 0, 4)); v = np.r_[y0[b], -y0[b]][None] * np.sqrt(g) * vc; pb = (np.exp(-.5 * ((r - v) / ee) ** 2) / ee).mean(1); out = np.exp(-.5 * (r[:, 0] / wid) ** 2) / wid; return np.log((1 - qf) * pb + qf * out).sum()
q = p[p.e0 < .6].copy(); q["r"] = q.dv - X(q) @ zero(q)
low, mid, hi = (q[(q.lg >= a) & (q.lg < b)] for a, b in ((-11.6, -9.5), (-9.5, -8.5), (-8.5, -6)))
def post(d, axis_vals, f): P = np.array([max(f(v, qf) for qf in (0, .02, .05, .1, .15, .2, .3)) for v in axis_vals]); P = np.exp(P - P.max()); P /= P.sum(); cd = np.cumsum(P) - P / 2; return np.interp([.5, .16, .84], cd, axis_vals).round(2)
for nm, d in (("low", low), ("mid", mid), ("high", hi)): print(nm, "n", len(d), "median e %.2f vc %.2f | gamma (k=1)" % (d.e0.median(), d.vc.median()), post(d, G, lambda g, qf: L(d, g, 1, qf)), "k=1.1", post(d, G, lambda g, qf: L(d, g, 1.1, qf)), "k=1.25", post(d, G, lambda g, qf: L(d, g, 1.25, qf)), "| error scale k at gamma=1", post(d, KE, lambda k, qf: L(d, 1, k, qf)), "outliers of 2 km/s width: gamma", post(d, G, lambda g, qf: L(d, g, 1, qf, 1.5)), flush=True)
for a, b in ((0, .3), (.3, .45), (.45, .6), (.6, 1)):
    z = p.copy(); z["r"] = z.dv - X(z) @ zero(q); d = z[(z.e0 >= a) & (z.e0 < b) & (z.lg < -9)]
    if len(d) > 15: print("lg < -9, e %.2f-%.2f n %d gamma" % (a, b, len(d)), post(d, G, lambda g, qf: L(d, g, 1, qf)), "k at gamma=1", post(d, KE, lambda k, qf: L(d, 1, k, qf)))
