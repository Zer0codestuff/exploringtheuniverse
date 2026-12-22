"""Goal D: real open cluster pairs, rules as fixed in LOG.md. ocwdreal.py list | phot | final"""
import sys, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src", "programs/dynamics"]; import ocwd as O, ocwdfit as F, ocwdrule as R, ocwdheavy as H
B = "data/clusters/oc/"
def load():
    s, st = O.table(); s = s.set_index("source_id"); d = pd.concat([pd.read_parquet(B + f) for f in ("wdfit_real.parquet", "wdfit_add.parquet") if os.path.exists(B + f)]); d["M1"] = d.source_id.map(s.M1); d = d[d.A.notna() & d.source_id.isin(pd.read_parquet(B + "realsel_fixed.parquet").source_id)].drop_duplicates("source_id"); d = R.cls(d, d.source_id.map(s.la)); lo = lambda x: d.source_id.map(s[x])
    for c in ("name", "age", "Dcl", "AV", "g", "MGi", "mto", "ra0", "dec0", "pmra", "pmdec", "plx", "nueff", "sep", "file", "row"):
        if c in s: d[c] = lo(c)
    d["dm"] = np.sqrt(d.em ** 2 + (.67 * .05 * d.m2) ** 2 + (.0 * d.m2) ** 2)          # 5 percent host mass
    y = np.interp(d.la - .2, O.MTO.index, O.MTO.values); d["mw"] = H.mmax(y); d["heavyage"] = d.dark2 & (d.m2 - 2 * d.dm > d.mw); return d, s
SHOW = ["source_id", "name", "age", "mto", "Dcl", "g", "M1", "P", "e", "A", "eA", "a1", "a2", "m2", "dm", "mw", "d8", "n", "nout", "jit"]
if __name__ == "__main__":
    d, s = load(); pd.set_option("display.width", 260); m = sys.argv[1]
    if m == "list":
        print("fitted", len(d), "usable", d.use.sum(), "beats single", d.dark1.sum(), "beats twins", d.dark2.sum(), "heavy for the age", d.heavyage.sum()); q = d[d.dark1 & ~d.dark2]; print("dark by single limit only:", len(q), "by age", q.groupby(pd.cut(q.age, [0, .1, .3, 1, 3, 14])).size().tolist())
        hide = (d.mto > 8) | (d.m2 > 1.38); q = d[d.dark2]; print("hidden until the end (turn-off above 8 or mass above 1.38):", (hide & d.dark2).sum()); print(q[~hide[d.dark2]].sort_values("m2")[SHOW].round(3).to_string())
