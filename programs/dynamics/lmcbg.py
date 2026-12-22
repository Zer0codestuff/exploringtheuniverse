"""Does the background treatment drive the limit on the centre? Mirror amplitude per group of speed bins against one per bin"""
import os, sys; os.environ["NUMBA_NUM_THREADS"] = "3"; H = "nodes/lmc-hypervelocity-stars-from-disc"; sys.path.insert(0, H + "/lib"); import numpy as np, lmcsim as L, model as M
st = M.sample(); runs = M.Runs(st, M.dust())
for nm, kw in {"Gaia": {}, "HST+v": dict(cen=(80.05, -69.30), pm=(1.891, .328)), "HST": dict(cen=(78.76, -69.19), pm=(1.910, .229)), "HST RD1": dict(cen=(78.76, -69.19), pm=(1.910, .229), RD=1.), "Gaia RD1": dict(RD=1.)}.items():
    s = L.Sim(**kw)
    for bn, bg in (("3 groups", ((0, 1), (2, 3), (4, 4))), ("5 bins", tuple((i, i) for i in range(5)))):
        M.BG = bg; f = M.Fit(s, st, runs); w, l = f.fit(); wc, lc = M.em(f.h.ravel(), np.vstack([f.C, f.S, f.B])); r = [f.limit(f.C[0])]
        for law in ((400, 1500, -3), (437, 537, 0), (300, 700, 0)): o, sv = runs(s, "centre", *law[:2], 300000, np.random.default_rng(3), pw=law[2]); t = M.hist(o).ravel(); r.append((*f.limit(t), 9.5 / len(sv) * t.sum() * M.EFF, 9.5 / len(sv) * M.hist(o[o.m.between(2.5, 4.2)]).sum() * M.EFF))
        print(nm, bn, "-2lnL %.1f" % l, "classes", w[:5].round(0), "SMC %.0f" % w[5], "background", (w[6:] / f.B.sum(1)).round(2), "supply %.1f" % (w[:5] * f.rate).sum(), "| centre found/limit (needed %.0f)" % f.need, [np.round(x, 1).tolist() for x in r], "above 300 dropped: +%.1f" % (f.fit(classes=[0, 1])[1] - l), flush=True)
