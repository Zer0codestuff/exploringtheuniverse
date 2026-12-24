"""Round 9, post hoc: does the side ratio follow age, mass, distance, place around the Sun or motion? Permutation of clusters, largest of all tests. Scatter with a wider prior and without the outlier."""
import sys, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import taileval as E, tail
from scipy.stats import spearmanr, norm
r = E.load("real"); u = r[r.okc & (r.sg > 4)].copy(); a = (u.Nl - u.Bl + 1).clip(.5) / u.compl; b = (u.Nt - u.Bt + 1).clip(.5) / u.compt; y = np.log(a / b).values; C = tail.C.loc[u.id]
l, bb = np.radians(C.GLON.values), np.radians(C.GLAT.values); d = u.dist.values; v = pd.read_parquet(E.R + "vel.parquet"); print(v.columns.tolist(), v.index.name)
if "ID" in v: v = v.set_index("ID")
X = dict(age=u.age, mass=u.mass, dist=d, x_to_centre=d * np.cos(bb) * np.cos(l), y_rotation=d * np.cos(bb) * np.sin(l), z=d * np.sin(bb), depth=np.log(u.compl / u.compt), bgratio=np.log((u.Bl + 1) / (u.Bt + 1)))
for k in [k for k in v.columns if v[k].dtype.kind == "f"][:10]: X["v_" + k] = v[k].reindex(u.id).values
X = {k: np.asarray(x, float) for k, x in X.items() if np.isfinite(np.asarray(x, float)).all()}; rho = {k: spearmanr(x, y)[0] for k, x in X.items()}; rng = np.random.default_rng(1)
mx = [max(abs(spearmanr(x, p)[0]) for x in X.values()) for p in (rng.permutation(y) for _ in range(1000))]
for k, x in sorted(rho.items(), key=lambda t: -abs(t[1])): print("%-14s rho %+.2f  chance of a larger one among %d tests %.3f" % (k, x, len(X), np.mean(np.array(mx) >= abs(x))))
P = E.like(u); mu = np.linspace(-1.5, 1.5, 151); ta = np.linspace(.01, 2.5, 120)
for n, w in (("all", np.ones(len(u), bool)), ("without CWNU_1084", (u.name != "CWNU_1084").values if False else (u["name"] != "CWNU_1084").values), ("sum above 40 stars", (u.S > 40).values), ("sum above 8 sigma", (u.sg > 8).values)):
    LL = np.array([[np.log((P[w] * norm.pdf(E.g, m, t)).sum(1) * .025 + 1e-300).sum() for m in mu] for t in ta]); W = np.exp(LL - LL.max()); W /= W.sum(); m = (W.sum(0) * mu).sum(); s = (W.sum(0) * (mu - m)**2).sum()**.5; t = (W.sum(1) * ta).sum(); e = np.hypot(s, .04)
    print("%-20s n %d ln q %+.3f +- %.3f scatter %.2f | " % (n, w.sum(), m, s, t) + " ".join("q %.2f: %.1f sigma" % (q, (np.log(q) - m) / e) for q in (1.25, 1.5, 1.75, 2.)))
