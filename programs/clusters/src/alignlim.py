"""Round 8: what the null excludes. Per cluster: 70 percent share. All clusters: share of clusters that can be aligned."""
import sys; sys.path.insert(0, "programs/clusters/src"); import numpy as np, pandas as pd, align as Q
s = Q.S(); n = pd.read_parquet(Q.O + "clusters.parquet").set_index("ID"); r = np.flatnonzero(s.n >= 10); rng = np.random.default_rng(3); A, B, C, z = s.stat(s.mem)
def pc(q): u = (q - s.mu) / s.sd; M = np.stack([np.bincount(s.c, u[:, k]) for k in range(4)], 1); V = np.stack([np.bincount(s.c, u[:, k]**2) for k in range(4)], 1); return (M**2 - V) / 2
for f in (.7, .5, .3):
    J = np.array([s.stat(s.inject(f))[3] for _ in range(500)]); p = ((J <= z).sum(0) + 1) / 501; w = p < .01; print("share %.1f excluded at 99 percent in %d of %d clusters with 10+ orbits; expected without alignment %.0f" % (f, w.sum(), len(r), np.mean([(((J <= s.stat(s.fake())[3]).sum(0) + 1) / 501 < .01).sum() for _ in range(50)])))
    if f == .7: print(pd.DataFrame(dict(name=n.Name[s.ID[r]].values, orbits=s.n[r], z=z.round(2), p=p.round(3))).query("name in ['NGC_6819','NGC_7789','NGC_2632','Melotte_25','Melotte_22','NGC_2682','NGC_6791','NGC_188','NGC_2516','NGC_3532','NGC_752']").to_string())
    # mixture: a share x of the clusters is aligned (f of the orbits), the rest is random
    I = [pc(s.inject(f)) for _ in range(150)]; F = [pc(s.fake()) for _ in range(150)]; out = []
    for x in (.002, .005, .01, .02, .03, .05, .08, .12, .2, .3):
        t = np.array([np.where((rng.random(len(s.n)) < x)[:, None], I[k % 150], F[rng.integers(150)]).sum(0) for k in range(3000)]) / s.pairs; ta = t[:, :3].sum(1); out.append((x, (ta > A).mean().round(3)))
    print("   share of clusters aligned, trials above the real A:", [(x, float(y)) for x, y in out], flush=True)
