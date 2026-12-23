"""Round 8, goal 2: excess of dark companions over the matched young clusters, by cluster age and dark mass (rule in LOG.md)."""
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
from scipy.optimize import minimize_scalar
R = "data/clusters/r8/"; x = pd.read_parquet(R + "wdcand2.parquet"); x = x[(x.semi_major_axis_error < .1 * x.semi_major_axis) & x.dK.notna() & x.M1.between(.5, 2.5)].copy(); qq = np.linspace(.01, 8, 8000); Aq = qq / (1 + qq)**(2 / 3); x["M2"] = np.interp(x.A, Aq, qq) * x.M1
x["ag"] = np.digitize(x.logAge50, [7.6, 8, 8.5, 9]); x["cand"] = x.A - 2 * x.eA > .337; x["dark"] = x.cand & (x.dK < x.pred / 2); F = np.c_[x.M1 / .1, x.Gm / 1., np.log10(x.period) / .15]; N = ["< 40", "40-100", "100-300", "300-1000", "> 1000"]; rng = np.random.default_rng(5); bins = [(.3, .55), (.55, .75), (.75, 1.1), (1.1, 3)]
for lab, cg in (("control < 40 Myr (rule)", [0]), ("control < 100 Myr (more stars)", [0, 1])):
    print(lab); C = x[x.ag.isin(cg)]
    for sel in ("dark", "cand"):
        for a in range(max(cg) + 1, 5):
            O = x[x.ag == a]; _, j = cKDTree(F[x.ag.isin(cg)]).query(F[x.ag == a], 40); w = np.bincount(j.ravel(), minlength=len(C)) / 40; B = []
            cl = {k: v for k, v in O.groupby("ID").indices.items()}; ck = {k: v for k, v in C.groupby("ID").indices.items()}; co, cc = list(cl), list(ck); nb = len(bins); h = lambda d, s, ww=None: np.array([(s & (d.M2 >= u) & (d.M2 < v)).values * (1. if ww is None else ww) for u, v in bins]); ho, hc = h(O, O[sel]), h(C, C[sel], w)
            for _ in range(400): i = np.concatenate([cl[co[k]] for k in rng.integers(len(co), size=len(co))]); k2 = np.concatenate([ck[cc[k]] for k in rng.integers(len(cc), size=len(cc))]); B.append(np.r_[ho[:, i].sum(1) * len(O) / len(i) - hc[:, k2].sum(1) * w.sum() / w[k2].sum()])
            e = ho.sum(1) - hc.sum(1); s = np.std(B, 0); print("  %-5s %-9s orbits %5d |" % (sel, N[a], len(O)), " ".join("%.2f-%.2f: %3d - %5.1f = %5.1f +- %4.1f |" % (*bins[b], ho[b].sum(), hc[b].sum(), e[b], s[b]) for b in range(nb)), "all %.1f +- %.1f" % (e.sum(), np.std(np.sum(B, 1))))
print("two-part fit of the K excess: dark share of the candidates")
base = x[(x.A < .337)]; 
for a in range(5):
    c = x[(x.ag == a) & x.cand]; b0 = np.sort(base[base.ag == a].dK.values); h = .03; f = lambda v: np.mean(np.exp(-.5 * ((v[:, None] - b0) / h)**2), 1) + 1e-3
    fd, ft = f(c.dK.values), f(c.dK.values - c.pred.values); L = lambda p: -np.log(p * fd + (1 - p) * ft).sum(); g = np.linspace(0, 1, 201); l = np.array([L(p) for p in g]); ok = g[l < l.min() + .5]; print("  %-9s n %3d dark share %.2f (%.2f to %.2f)" % (N[a], len(c), g[l.argmin()], ok[0], ok[-1]))
print("birth masses at the ages: about 8+, 5.4 to 8, 3.3 to 5.4, 2.1 to 3.3, below 2.1")
x.to_parquet(R + "wdopen.parquet")
