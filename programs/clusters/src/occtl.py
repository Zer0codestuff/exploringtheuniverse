"""Round 11: positive control of the N-body models: ratio leading/trailing against time in the set-up of 2411.13675 (published: Milgrom 1.5 to 2 at 50 to 200 pc, asymmetry of the whole tails 0.2 to 0.3; Newton 1 and below 0.1)"""
import glob, sys, numpy as np
n = sys.argv[1]
for law in ("newton", "mond"):
    Q = []
    for f in sorted(glob.glob("data/clusters/r12/nb/%s_%s_*.npz" % (n, law))):
        z = np.load(f); S = z["snap"]; o = []
        for s in S: x, c, vc = s[:, :3], s[0, 6:9], s[0, 9:12]; e = vc / np.linalg.norm(vc); y = x @ e; R = np.linalg.norm(x, axis=1); k = (R > 50) & (R < 200); q = R > 10; o.append(((k & (y > 0)).sum(), (k & (y < 0)).sum(), (q & (y > 0)).sum(), (q & (y < 0)).sum(), (R < 10).sum()))
        Q.append(o)
    if not Q: continue
    Q = np.array(Q, float); M = Q.sum(0); t = float(z["dt"]) * np.arange(1, len(M) + 1); print(law, len(Q), "runs"); j = slice(3, None, 3)
    print("  t       ", t[j].round(0)); print("  q 50-200", (M[:, 0] / M[:, 1])[j].round(2)); print("  stars   ", (M[:, 0] + M[:, 1])[j] / len(Q)); print("  eps all ", ((M[:, 2] - M[:, 3]) / (M[:, 2] + M[:, 3]))[j].round(2)); print("  bound   ", (M[:, 4] / len(Q))[j].round(0))
