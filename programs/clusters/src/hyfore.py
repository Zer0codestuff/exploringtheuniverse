"""Round 5 goal 1: forecast. Uses star counts, brightness and transit numbers only, no velocity spread and no acceleration is read."""
import numpy as np, pandas as pd; r_ = np.random.default_rng(1); G = 4.30092e-3; G2 = 4 * np.pi ** 2
d = pd.read_parquet("data/clusters/r5/hy.parquet"); m = d[(d.r < 10) & (d.dv < 3)].copy(); m["one"] = (m.c5 / m.nt < 2) & (m.c5 - m.c7 < 25)
# (b) extra dispersion of a central mass M in a core of flat density (Jeans, isotropic, tracer Plummer a = 3 pc)
a = 3.; rr = np.geomspace(.05, 60, 4000); nu = (1 + (rr / a) ** 2) ** -2.5
def jeans(M): Mr = M * rr ** 3 / (rr ** 2 + a ** 2) ** 1.5 if np.ndim(M) == 0 else M; f = nu * G * Mr / rr ** 2; c = np.r_[np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(rr))[::-1][:1] - np.r_[0, np.cumsum((f[1:] + f[:-1]) / 2 * np.diff(rr))]]; return c / nu
s0 = jeans(300.); print("(b) no black hole: 1D dispersion at 0.5, 1, 2, 4 pc", np.sqrt(np.interp([.5, 1, 2, 4], rr, s0)).round(3))
for nb in (1, 2, 3):
    s1 = s0 + jeans(np.full(len(rr), 10. * nb)); x = m[m.one & (m.r < 8)].r.values; dl = .5 * np.log(np.interp(x, rr, s1) / np.interp(x, rr, s0)); w = 4 * np.ones(len(x)); A = np.c_[dl, np.ones(len(x))]; F = (A * w[:, None]).T @ A; print(nb, "black holes: dispersion at 0.5, 1, 2, 4 pc", np.sqrt(np.interp([.5, 1, 2, 4], rr, s1)).round(3), "| single stars", len(x), "| significance with known stellar mass %.1f, with free mass %.1f sigma" % (np.sqrt((w * dl ** 2).sum()), 1 / np.sqrt(np.linalg.inv(F)[0, 0])))
# (a) star bound to a black hole: smallest acceleration that can be claimed 0.05 mas/yr2 (systematics) or 4 sigma; velocity offset above 1.5 km/s
sig = np.maximum(m.eplx.median() * 1.2 / 2., .005); lim = max(4 * sig, .05); print("(a) stars G < 16 within 10 pc:", len(m), " typical acceleration error %.3f, limit used %.2f mas/yr2" % (sig, lim))
for M in (5., 10., 20.):
    o = {}
    for a_ in (30, 100, 300, 600, 1000, 3000, 10000):
        n = 20000; e = np.sqrt(r_.uniform(0, 1, n)) * .95; MA = r_.uniform(0, 2 * np.pi, n); E = MA.copy()
        for _ in range(30): E -= (E - e * np.sin(E) - MA) / (1 - e * np.cos(E))
        R = a_ * (1 - e * np.cos(E)); u = r_.uniform(-1, 1, n); acc = G2 * M / R ** 2 * np.sqrt(1 - u * u) * 1000 / 47.5; v = 4.74047 * np.sqrt(G2 * (M + .6) * (2 / R - 1 / a_)) * np.sqrt(1 - r_.uniform(-1, 1, n) ** 2) * M / (M + .6); o[a_] = ((acc > lim).mean().round(2), ((acc > lim) | (v > 1.5)).mean().round(2))
    print(" M %2.0f: AU -> (share seen as acceleration, or also as velocity)" % M, o)
