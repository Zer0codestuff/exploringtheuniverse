"""Goal 1 final comparison: which single property separates field-like clusters from clusters without wide pairs? One frozen form (step) and one smooth form (logistic in log x), all searched globular giants with colour > 0.8."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import ocrate as R, ocfit as Q, wideana as W, compare as C, gctab as gt; from scipy.optimize import minimize; from scipy.stats import poisson
def tables():
    o = pd.read_parquet(R.O + "ocfit.parquet"); o = o[(o.ec > 0) & (o.ef > 0)].copy(); t = o.age.fillna(1) * 1e3; mu = 1 - 10 ** (np.maximum(np.log10(t * 1e6) - 7, 0) ** .255 - 1.805); o["mini"] = ((o.mass ** .62 + .62 * t / 3.3) / mu ** .62) ** (1 / .62)
    d = W.load(); d = d[d.pmok & ~d.rvbad & (d.bp_rp > .8) & (d.cluster != "2MASS-GC01")]; _, rf = Q.gc(); c = gt.load().set_index("name"); O = []
    for n, g in d.groupby("cluster"):
        k, N, e, b = C.rate(g); q = c.loc[n]; O.append(dict(name=n, n=N, kc=k, bc=b, ec=e, age=12., mini=10 ** q.lMini, dist=q.D * 1e3, **Q.props(q.M, q.rhm)))
    g = pd.DataFrame(O); g = g[g.ec > 0]
    for z in (o, g): z["rhob"] = 10 ** (.61 * np.log10(z.mini) + 2.08)
    return o, g, rf
if __name__ == "__main__":
    o, g, rf = tables(); g.to_parquet(R.O + "gcall.parquet"); o.to_parquet(R.O + "ocall.parquet"); g["exp"] = g.ec * rf; print("globulars", len(g), "stars", g.n.sum(), "found", g.kc.sum(), "expected", g.exp.sum().round(1), "field rate %.4f" % rf)
    print(g[g.exp > 2].sort_values("mini")[["name", "n", "kc", "exp", "rho", "vesc", "mass", "mini"]].round(1).to_string())
    for v in ("rho", "vesc", "trh", "mass", "mini", "age"):
        x, y = np.log10(o[v].fillna(1)), np.log10(g[v]); a = np.r_[x, y]; cut = np.unique(np.r_[y[g.exp > .3], np.quantile(x, np.linspace(.05, 1, 25))]); B = []
        for s in cut:
            f = lambda p: -Q.lnl(np.where(x >= s, np.exp(p[1]), np.exp(p[0])), o) - Q.lng(np.where(y >= s, np.exp(p[1]), np.exp(p[0])), g, rf); r = minimize(f, [.2, -2], method="Nelder-Mead"); B.append((r.fun, s, *np.exp(r.x)))
        b = min(B); f = lambda p: -Q.lnl(np.exp(p[1]) + (np.exp(p[0]) - np.exp(p[1])) / (1 + np.exp((x - p[2]) / np.exp(p[3]))), o) - Q.lng(np.exp(p[1]) + (np.exp(p[0]) - np.exp(p[1])) / (1 + np.exp((y - p[2]) / np.exp(p[3]))), g, rf)
        r = min((minimize(f, [.2, -2, b[1], w], method="Nelder-Mead", options=dict(maxiter=4000)) for w in (-3, -1)), key=lambda z: z.fun); w = [10 ** q[1] for q in B if q[0] < b[0] + 2]
        print(f"{v:5s} step at >= {10**b[1]:9.4g} (within 2 lnL: {min(w):.4g} to {max(w):.4g}) {b[2]:.2f} -> {b[3]:.2f}  -lnL {b[0]:.1f} | logistic at {10**r.x[2]:.4g} width {np.exp(r.x[3]):.2f} dex {np.exp(r.x[0]):.2f} -> {np.exp(r.x[1]):.2f} -lnL {r.fun:.1f}")
    print("globular mean only (M71 like the others):", poisson.sf(9, .13 * g.exp[g.name == "NGC_6838"].values + 0))
    z = g[g.mini.between(2e5, 3.5e5)]; print("2.0e5 to 3.5e5:", list(z.name), z.kc.sum(), "of", z.exp.sum().round(1), "p at field rate", poisson.cdf(z.kc.sum(), z.exp.sum())); z = g[g.mini > 2e5]; print("above 2e5:", z.kc.sum(), z.bc.sum(), z.exp.sum())
    d = W.load(); d = d[(d.kind == "data") & (d.cluster == "NGC_6838") & d.pmok & ~d.rvbad & (d.bp_rp > .8)]; h = np.histogram(d.rrh, [0, .5, 1, 2, 3, 4, 5, 8])[0]; a = np.diff(np.array([0, .5, 1, 2, 3, 4, 5, 8]) ** 2); print("M71 radial counts", h, "per area", (h / a).round(2)); 
