"""Round 8: stars with two orbit solutions counted as a pair with themselves?"""
import sys; sys.path.insert(0, "programs/clusters/src"); import numpy as np, pandas as pd, align as Q
s = Q.S(); z = np.load(Q.R + "align.npz"); u = (s.mem - s.mu) / s.sd; g = pd.DataFrame(dict(sid=z["sid"], c=s.c, k=np.arange(s.N))); d = g[g.duplicated("sid", keep=False)].sort_values("sid"); print("rows", len(g), "stars", g.sid.nunique())
a = c = 0
for _, x in d.groupby("sid"): i, j = x.k.values[:2]; a += (u[i, :3] * u[j, :3]).sum(); c += u[i, 3] * u[j, 3]
print("self pairs contribute A %.0f of %.0f, C %.0f of %.0f" % (a, s.stat(s.mem)[0] * s.pairs, c, s.stat(s.mem)[2] * s.pairs))
o = pd.read_parquet(Q.R + "orb.parquet", columns=["source_id", "solution_type", "period"]); q = o[o.duplicated("source_id", keep=False)]; print("whole table: stars with two orbits", q.source_id.nunique(), q.solution_type.value_counts().to_dict(), "period ratio within 5 percent", (q.groupby("source_id").period.agg(lambda x: x.max() / x.min()) < 1.05).mean().round(2))
