"""Round 8: the members, opened once by the rule of LOG.md 12-23 11:30."""
import sys; sys.path.insert(0, "programs/clusters/src"); import numpy as np, pandas as pd, align as Q
T = np.load("data/clusters/r8/align_null.npy"); s = Q.S(); A, B, C, z = s.stat(s.mem); p = [((T[:, k] >= v).sum() + 1) / (len(T) + 1) for k, v in enumerate((A, B, C))]; print("A %.4f p %.4f (%.1f sigma) | B %.2f p %.4f | C %.4f p %.4f (%.1f sigma)" % (A, p[0], A / T[:, 0].std(), B, p[1], C, p[2], C / T[:, 2].std()))
n = pd.read_parquet("data/clusters/oc/clusters.parquet").set_index("ID"); r = np.flatnonzero(s.n >= 10); o = np.argsort(-z)[:6]; Z = np.array([s.stat(s.fake())[3] for _ in range(4000)])
for k in o: print("  %-16s orbits %d z %.2f own p %.4f" % (n.Name[s.ID[r[k]]], s.n[r[k]], z[k], ((Z[:, k] >= z[k]).sum() + 1) / 4001))
u = (s.mem - s.mu) / s.sd; print("mean of the members against their field orbits, in standard errors (cos2, two node terms, cos i):", (u.mean(0) * s.N**.5).round(2), "size", u.mean(0).round(3), "scatter", u.std(0).round(3))
for f in np.arange(.02, .2, .02):
    J = np.array([s.stat(s.inject(f))[:3] for _ in range(300)]); print("share %.2f: trials above the real A %.3f, C %.3f" % (f, (J[:, 0] > A).mean(), (J[:, 2] > C).mean()), flush=True)
