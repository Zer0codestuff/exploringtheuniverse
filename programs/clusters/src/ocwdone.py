"""Goal D: refit of one pair with the cluster parallax and with a free one. ocwdone.py source_id ..."""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocwdfit as F, ocwd as O, store
s, _ = O.table(); s = s.set_index("source_id")
for i in map(int, sys.argv[1:]):
    q = s.loc[i]; d, _ = store.load(q.file); j = slice(d["o"][int(q.row)], d["o"][int(q.row) + 1]); f = d["q"][j]; k = ((f & 96) == 0) & np.isfinite(d["w"][j]) & np.isfinite(d["s"][j]); t, th, fw, w, se = (np.asarray(d[x][j], float)[k] for x in ("t", "th", "fw", "w", "s")); u = np.argsort(t); a = [x[u] for x in (t, th, fw, w)] + [np.hypot(se[u], .02)]
    print(i, q["name"], "cluster parallax %.3f, single star fit %.3f" % (1 / q.Dcl, q.plx), "span %.2f yr" % np.ptp(t), len(t))
    for p in [1 / q.Dcl] + [1 / q.Dcl * x for x in (1.25, 1.5, 2., 3.)]:
        r = F.kep(*a, p + F.ZP, .02 * p, 1); print("  parallax fixed near %.2f: fit improvement over no orbit %.1f, jitter %.3f, P %.2f +- %.0f%%, e %.2f, A %.3f +- %.3f, absolute G %.2f" % (p, r["d8"], r["jit"], r["P"], 100 * r["eP"], r["e"], r["A"], r["eA"], q.g - 5 * np.log10(100 / p) - O.AG * q.AV))
    r = F.kep(*a, 1 / q.Dcl, 5., 1); print("  free parallax: jitter %.3f P %.2f e %.2f A %.3f +- %.3f (A scales with 1 / fitted parallax)" % (r["jit"], r["P"], r["e"], r["A"], r["eA"]))
