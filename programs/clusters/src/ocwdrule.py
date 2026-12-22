"""Goal D: classify fitted orbits by the fixed rules. cls(d) adds usable, dark mass m2 (+- em), dark1 (beats any single companion), dark2 (beats twins too)"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocwd as O, ocwdfit as F
mg = np.linspace(.01, 5, 1500)
def m2(A, M1): f = mg[None] / (M1[:, None] + mg[None]) ** (2 / 3); return np.array([np.interp(a, x, mg) for a, x in zip(A, f)])
def cls(d, la, sys_=.0):
    d = d.copy(); d["la"] = la; key = d.la.round(2); c = {}
    mx = np.empty((len(d), 2))
    for i, (M1, k) in enumerate(zip(d.M1.values, key)):
        q = (round(M1, 2), k)
        if q not in c: c[q] = F.amax(M1, F.lum(O.I0, k))
        mx[i] = c[q]
    d["a1"], d["a2"] = mx.T; d["eA"] = np.hypot(d.eA, sys_ * d.A); d["use"] = (d.d8 > 100) & (d.eA / d.A < .12) & (d.e < .93) & (d.P < 9); lo = d.A - 2 * d.eA; d["dark1"] = d.use & (lo > d.a1); d["dark2"] = d.use & (lo > d.a2); d["m2"] = m2(d.A.values, d.M1.values); d["em"] = (m2((d.A + d.eA).values, d.M1.values) - m2((d.A - d.eA).values, d.M1.values)) / 2; return d
if __name__ == "__main__":
    s, st = O.table(); la = s.set_index("source_id").la; d = pd.read_parquet("data/clusters/oc/wdfit_inj.parquet"); d = cls(d[d.A.notna()], d[d.A.notna()].source_id.map(la)); print("limits: largest A of single companion %.3f, twin %.3f (medians); as dark mass %.2f and %.2f" % (d.a1.median(), d.a2.median(), np.median(m2(d.a1.values, d.M1.values)), np.median(m2(d.a2.values, d.M1.values))))
    print(d.groupby("kind")[["use", "dark1", "dark2"]].mean().round(3)); q = d[d.kind == "dark"]; print(q.groupby(pd.cut(q.im2, [.5, .6, .7, .8, .95, 1.2, 1.4]))[["use", "dark1", "dark2"]].mean().round(2)); z = q[q.dark1]; print("mass error: scatter %.3f, quoted %.3f" % ((z.m2 / z.im2 - 1).std(), (z.em / z.m2).median()), "M1 median", d.M1.median())
