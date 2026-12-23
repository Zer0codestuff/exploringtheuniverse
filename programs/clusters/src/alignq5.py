"""Round 8: both angle errors < 5 (10) deg for members AND field orbits (the cut on members alone favours edge-on orbits)."""
import sys; sys.path.insert(0, "programs/clusters/src"); import numpy as np, align as Q
for c in (5, 10):
    Q.prep(c, "align%d.npz" % c); s = Q.S(name="align%d.npz" % c); A, B, C, _ = s.stat(s.mem); T = np.array([s.stat(s.fake())[:3] for _ in range(1000)]); print("errors <", c, "orbits", s.N, "pairs", s.pairs, "A %.4f (%.1f s) C %.4f (%.1f s)" % (A, A / T[:, 0].std(), C, C / T[:, 2].std()), "above the real A", {f: float(np.mean([s.stat(s.inject(f))[0] > A for _ in range(200)])) for f in (.05, .1, .15)}, "offset", ((s.mem - s.mu) / s.sd).mean(0).round(3), flush=True)
