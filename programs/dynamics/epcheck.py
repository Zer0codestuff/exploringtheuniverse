"""Detection efficiency of the epoch veto and calibration of its thresholds: real sample versus null trials versus injections."""
import pandas as pd, numpy as np
D = "data/dynamics/"; d = pd.read_parquet(D + "epstats.parquet"); d = d[d.n >= 20]; i = pd.read_parquet(D + "epinj.parquet"); z = i[i.q == 0]; c = i[i.q > 0]
for n, x in (("real", d), ("null", z)): print(n, len(x), x[["T7", "TO", "R"]].quantile([.5, .9, .99]).round(2).values.tolist())
det = lambda x, a, b, r: (x.T7 > a) | (x.TO > b) | (x.R > r); Q = z[["T7", "TO", "R"]].quantile([.9, .99, .999]).values; vc = 29.78 * np.sqrt((c.m + c.mo) / c.s); dx = 4.74 / c.plx * np.hypot(c.dpa, c.dpd) / vc
for q in Q: print("cut", q.round(2), "real %.3f null %.3f inj %.3f inj dx>.3 %.3f dx>1 %.3f" % tuple(det(*a, *q).mean() for a in ((d,), (z,), (c,), (c[dx > .3],), (c[dx > 1],))))
k = det(c, *Q[1]); b = c.lp.round(); print(pd.DataFrame(dict(det=k, big=dx > .3, miss=(dx > .3) & ~k)).groupby(b).mean().round(3).assign(n=b.value_counts()).to_string())
