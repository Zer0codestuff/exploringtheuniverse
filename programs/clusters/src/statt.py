"""Round 10: C-19 (or another stream) under other choices. statt.py <stream>"""
import sys; n = sys.argv[1]; sys.argv = ["x"]; sys.path.insert(0, "programs/clusters/src"); import stfit as F, numpy as np
V = [("standard, other seed", {}), ("members p > 0.9", dict(pmin=.9)), ("members p > 0.001", dict(pmin=.001)), ("errors < 5", dict(emax=5.)), ("errors < 14", dict(emax=14.)), ("error factor 1.00", dict(fac=1 / 1.065)), ("error factor 1.12", dict(fac=1.12 / 1.065)), ("distance 16.2", dict(dscale=.9)), ("distance 19.8", dict(dscale=1.1)), ("6 percent pairs", {})]
for l, o in V:
    D = F.data(n, **o); X, p = F.fit(D, n, 14000, 7, fb=.06 if "pairs" in l else 0.); r = F.result(X, D, p); f = lambda q: "%.1f (%.1f %.1f)" % (q[0], q[3], q[4]); print("%-22s n %2d sight %s along %s across %s free %s" % (l, len(D["x"]), *(f(r[k]) for k in ("sight", "along", "across", "free"))), flush=True)
z = np.load(F.S.O + "open_%s.npz" % n); D = F.data(n); t = np.median(z["X"], 0); x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); 
for j in np.argsort(x): print("phi1 %5.1f G %.1f V %+5.1f+-%.1f along %+5.1f+-%.1f across %+5.1f+-%.1f fe %.2f" % (x[j] * 25 + 10, D["G"][j], D["V"][j] - t[1:4] @ P[:, j], D["eV"][j], D["al"][j] - t[4:7] @ P[:, j], D["ea"][j], D["ac"][j] - t[7:10] @ P[:, j], D["eb"][j], D["fe"][j]))
