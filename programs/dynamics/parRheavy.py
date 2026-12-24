"""Goal G: R and the expected partner share for hosts of 1.3 to 2 Msun with the same weighted draws as parR.py. -> R_heavy.csv"""
import sys; sys.path[:0] = ["programs/dynamics", "."]; import numpy as np, pandas as pd, parratio as Q; D = "data/dynamics/par/"; r = pd.read_csv(D + "R.csv"); r = r[r.w > .0005].reset_index(drop=True); o = []
for i, k in r.iterrows(): kw = {c: k[c] for c in ("T", "tc", "slope", "qp", "fexp", "close", "Smax")}; a = Q.run(host=(1.3, 2.), N=600000, seed=i, **kw); b = Q.run(host=(.95, 1.25), N=600000, seed=i, **kw); o.append((k.w, a[0], b[0], a[2] / b[2]))
o = pd.DataFrame(o, columns=["w", "R_heavy", "R_sun", "share_ratio"]); o.to_csv(D + "R_heavy.csv", index=False)
for c in o.columns[1:]: z = o.sort_values(c); print(c, np.interp([.025, .16, .5, .84, .975], np.cumsum(z.w) / z.w.sum(), z[c]).round(2))
