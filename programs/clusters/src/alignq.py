"""Round 8: quality half, NGC 6819 and NGC 6791, member probability."""
import sys; sys.path.insert(0, "programs/clusters/src"); import numpy as np, pandas as pd, align as Q
d = pd.read_parquet(Q.R + "orb.parquet"); d = Q.one(d[(d.inclination_error < 20) & (d.pos_ascending_node_error < 20) & (d.significance > 0)]).set_index("source_id").loc[np.load(Q.R + "align.npz")["sid"]]; n = pd.read_parquet(Q.O + "clusters.parquet").set_index("ID"); m = pd.read_parquet(Q.O + "members.parquet").set_index(["ID", "GaiaDR3"]).Prob; z0 = np.load(Q.R + "align.npz")
print("mean member probability", np.mean(m.loc[list(zip(z0["ID"], z0["sid"]))].values).round(3))
e = np.maximum(d.inclination_error, d.pos_ascending_node_error).values
for l, w in (("significance above the median %.0f" % d.significance.median(), (d.significance > d.significance.median()).values), ("both errors < 5 deg", e < 5), ("with velocities", d.solution_type.str.startswith("Astro").values)):
    s = Q.S(sel=lambda z: w); A, B, C, _ = s.stat(s.mem); T = np.array([s.stat(s.fake())[:3] for _ in range(1000)]); J = {f: np.mean([s.stat(s.inject(f))[0] > A for _ in range(200)]) for f in (.05, .1, .15, .2)}; print(l, "orbits", s.N, "pairs", s.pairs, "A %.4f (%.1f s) C %.4f (%.1f s)" % (A, A / T[:, 0].std(), C, C / T[:, 2].std()), "above the real A", J, flush=True)
for c in ("NGC_6819", "NGC_6791"):
    s = Q.S(sel=lambda z: z["ID"] == n.index[n.Name == c][0]); A = s.stat(s.mem)[0]; print(c, "orbits", s.N, "A %.3f" % A, "fakes above", np.mean([s.stat(s.fake())[0] >= A for _ in range(2000)]), "share 0.7, trials at or below the real value", np.mean([s.stat(s.inject(.7))[0] <= A for _ in range(2000)]))
