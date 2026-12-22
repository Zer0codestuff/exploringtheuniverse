"""Goal 1, physics: survival of pairs predicted by encounters in a cluster born with the radius of Marks & Kroupa 2012 (0.10 pc M^0.13, times s) that expands by relaxation (Henon, zeta 0.1), three-body results of b1mc.py; compared with the data."""
import sys, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import ocstep as S, ocfit as Q, b1read as B1, compare as C; from scipy.stats import poisson
X = np.geomspace(1e11, 1e16, 101); XM = 1e15
def surv(run): f = glob.glob(f"data/clusters/b1/{run}*.parquet")[0]; x = X[X <= XM]; O, _ = B1.read(f, x); k = 1 / O[:, 0]; return x, k / k[0]
def expo(M, t, s, zeta=.1): r = .10 * M ** .13 * s; n0 = .5 * M / .5 / (4 / 3 * np.pi * r ** 3); tau = Q.trelax(M, r) / (1.5 * zeta) * 1e6; return n0 * tau * (1 - 1 / (1 + t / tau)), r, n0
if __name__ == "__main__":
    o, g, rf = S.tables(); to = o.age.fillna(1).values * 1e9
    for run in ("s10_young_22", "s20_young_23", "s40_young_24"):
        x, k = surv(run); B = []
        K = lambda M, t, s: np.exp(np.interp(np.log(expo(M, t, s)[0]), np.log(x), np.log(np.maximum(k, 1e-3))))
        for fl in (False, True):
            best = None
            for s in np.geomspace(.2, 8, 60):
                a, b = K(o.mini.values, to, s), K(g.mini.values, 12e9, s)
                for A in np.arange(1.0, 1.4, .04):
                    for f0 in (np.arange(0, .3, .01) if fl else [0.]):
                        l = -Q.lnl(A * (f0 + (1 - f0) * a), o) - Q.lng(A * (f0 + (1 - f0) * b), g, rf)
                        if best is None or l < best[0]: best = (l, s, A, f0)
            print(run, "with untouched share" if fl else "encounters only", "-lnL %.1f radius factor %.2f level %.2f share %.2f" % best); s = best[1]
        for M in (1e4, 1e5, 1.74e5, 3e5, 1e6, 5e6): e, r, n = expo(M, 12e9, 1.); print(f"   M {M:.2g} r0 {r:.2f} pc n0 {n:.1e} X {e:.1e} survive {K(M, 12e9, 1.):.2f}")
    h = g[g.mini > 2e5]; e = h.ec * rf; R = h.kc.sum() / e.sum(); r = np.random.default_rng(1); D = lambda k: -2 * (poisson.logpmf(k, e * R) - poisson.logpmf(k, np.maximum(k, 1e-9))).sum(-1); sim = np.array([D(r.poisson(e * R)) for _ in range(20000)]); print("homogeneous above 2e5? deviance", D(h.kc.values).round(1), "expected", sim.mean().round(1), "p", (sim >= D(h.kc.values)).mean())
    sp = pd.read_parquet("data/clusters/b3spec.parquet").sort_values("cat").drop_duplicates("source_id", keep="last").set_index("source_id"); c, _ = C.load(); c["g"] = c.source_id.map(sp.g1)
    for nm, m in (("M71", c.cluster == "NGC_6838"), ("NGC 3201 + NGC 6362", c.cluster.isin(["NGC_3201", "NGC_6362"])), ("other", ~c.cluster.isin(["NGC_6838", "NGC_3201", "NGC_6362"]))):
        for G in (True, False): z = c[m & (c.g == G)]; q = C.rate(z) if (z.kind == "data").any() else (0, 0, 0, 0); print(nm, "first" if G else "second", "stars", q[1], "found", q[0], "expected at the field rate %.1f" % (q[2] * rf))
