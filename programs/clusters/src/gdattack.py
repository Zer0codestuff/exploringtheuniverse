"""Round 9b attacks. gdattack.py k n : runs every n-th variant. Same fit as gdfit.py; only the named thing changes."""
import sys, json, numpy as np, pandas as pd; A = sys.argv[1:]; sys.argv = sys.argv[:1]; sys.path.insert(0, "programs/clusters/src"); import gdfit as F
V = [("error factor 1.00", dict(fa=1.00), None), ("error factor 1.05", dict(fa=1.05), None), ("error factor 1.12", dict(fa=1.12), None), ("factor 1.083 and 0.009 mas/yr", dict(fa=1.083, add=.009), None), ("G < 18.5", {}, lambda m: m.g < 18.5), ("G > 18.5", {}, lambda m: m.g > 18.5), ("without the motion along", dict(noa=1), None), ("velocity error below 2.8", {}, lambda m: m.V_ERR < 2.8), ("velocity error above 2.8", {}, lambda m: m.V_ERR >= 2.8), ("velocity errors x 1.3", dict(fv=1.3), None), ("velocity not used at all", dict(nov=1), None), ("giants (log g side, bp_rp > 0.75 and G < 18)", {}, lambda m: (m.g < 18)), ("ruwe < 1.1", {}, lambda m: m.ruwe < 1.1), ("only [Fe/H] below -2.2", {}, lambda m: m.FEH < -2.2), ("only |phi2 - track| < 1", {}, lambda m: m.DELTA_PHI2.abs() < 1)]
for i, (n, o, c) in enumerate(V):
    if i % int(A[1]) != int(A[0]): continue
    m = F.stars(); m = m[c(m)] if c else m; D = F.data(m); D["bin"] = np.zeros(len(m), int); D["eu"] = D["eu"] / F.FA * o.get("fa", F.FA)
    if "add" in o: D["eu"] = np.hypot(D["eu"], o["add"] * 4.74 * m.d.values)
    if "fv" in o: D["ev"] = D["ev"] * o["fv"]
    if "noa" in o: D["a"] = D["a"] * 0; D["ea"] = D["ea"] * 0 + 1e3
    if "nov" in o: D["v"] = D["v"] * 0; D["ev"] = D["ev"] * 0 + 1e3
    s = F.summ(F.run(D, 1, 14000)); f = lambda x: "%.2f (%.2f to %.2f)" % (x[0], x[3], x[4]); print("%-46s n %3d | thin: across %s, line of sight %s | wide: across %s, line of sight %s" % (n, len(m), f(s["thin_across0"]), f(s["thin_V"]), f(s["wide_across"]), f(s["wide_V"])), flush=True)
print("DONE")
