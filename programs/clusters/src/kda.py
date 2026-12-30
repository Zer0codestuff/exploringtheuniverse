"""Round 12, check a: my spreads of speeds and sky motions against published profiles at the same radii (rules in LOG.md 12-29). Also the published tables against each other."""
import numpy as np, pandas as pd, sys; sys.path.insert(0, "programs/clusters/src"); import kdist as K
L = [l for l in open("data/clusters/r13/kin/rv.dat") if len(l.split()) >= 6]; T = pd.DataFrame([dict(cl="_".join(l.split()[:-5]), r=float(l.split()[-5]), s=float(l.split()[-4]), e=(float(l.split()[-3]) + float(l.split()[-2])) / 2, src=l.split()[-1]) for l in L]); T["e"] = T.e.clip(lower=.01)
def prof(cl, src):
    """ln spread as a polynomial of ln r, weighted; order 1 below 5 points, 2 above, 3 above 12"""
    d = T[(T.cl == cl) & T.src.isin(src)]
    if len(d) < 3: return None
    o = 1 if len(d) < 6 else 2 if len(d) < 13 else 3; X = np.log(d.r.values); c, V = np.polyfit(X, np.log(d.s.values), o, w=d.s.values / d.e.values, cov="unscaled"); A = lambda r: np.vander(np.log(r), o + 1); return d.r.min() * .9, d.r.max() * 1.1, lambda r: A(r) @ c, lambda r: A(r), V
def against(r, S, eS, p):
    """ln(S / published) at radii r; error: mine and that of the published curve"""
    y = np.exp(2 * p[2](r)); m = np.sqrt(y.mean()); g = (y[:, None] * p[3](r)).mean(0) / y.mean(); return np.log(S / m), np.hypot(eS, np.sqrt(g @ p[4] @ g))
def wm(d, e, tag):
    d, e = np.array(d), np.array(e); w = 1 / e**2; m = (w * d).sum() / w.sum(); print("%-52s %+.3f +- %.3f  clusters %d  chi2/n %.2f  median %+.3f" % (tag, m, w.sum()**-.5, len(d), (w * (d - m)**2).sum() / max(len(d) - 1, 1), np.median(d)), flush=True); return m
if __name__ == "__main__":
    for a, b, na, nb in ((["RV"], ["LI22"], "RV", "Hubble LI22"), (["RV"], ["W15"], "RV", "Hubble W15"), (["RV"], ["VB21"], "RV", "Gaia EDR3 VB21"), (["VB21"], ["LI22"], "Gaia EDR3", "Hubble LI22")):
        R = []
        for cl in T.cl.unique():
            p, q = prof(cl, a), prof(cl, b)
            if p is None or q is None: continue
            lo, hi = max(p[0], q[0]), min(p[1], q[1])
            if hi < 1.3 * lo: continue
            r = np.exp(np.linspace(np.log(lo), np.log(hi), 9)); G = p[3](r).mean(0), q[3](r).mean(0); R.append((cl, (p[2](r) - q[2](r)).mean(), np.sqrt(G[0] @ p[4] @ G[0] + G[1] @ q[4] @ G[1])))
        wm([x[1] for x in R], [x[2] for x in R], f"published ln({na} / {nb})"); pd.DataFrame(R, columns=["cl", "d", "e"]).to_csv(f"data/clusters/r13/kda_{a[0]}_{b[0]}.csv", index=False)
    print("(spread between two published curves, both with the same distance)")
    D, US = [], 60.
    for n, g in K.s.groupby("cluster"):
        u = K.one(g)
        if u is None: continue
        for nm, src, col in (("los", ["RV"], 0), ("sky", ["LI22"], 1), ("sky", ["VB21"], 1), ("sky", ["LI22", "VB21"], 1)):
            p = prof(n, src)
            if p is None: continue
            rs = g.r.values * US; h = g[(rs > p[0]) & (rs < p[1])]; u = K.one(h, n0=30) if len(h) >= 30 else None
            if u is None: continue
            S = u["slos"] if col == 0 else 4.74047 * u["D0"] * u["ssky"]; d, e = against(u["rr"] * US, S, u["elos"] if col == 0 else u["esky"], p); D.append(dict(cl=n, side=nm, src="+".join(src), n=u["n"], d=d, e=e))
    D = pd.DataFrame(D); D.to_csv("data/clusters/r13/kda.csv", index=False)
    for (a, b), g in D.groupby(["side", "src"]): wm(g.d, g.e, f"mine / published, {a} against {b}, {g.n.sum()} stars")
