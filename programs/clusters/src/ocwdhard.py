"""Goal D: hardened rule (LOG.md, Dec 23): companion limits and photometric test must hold at the cluster age and at all older ages. ocwdhard.py [prize]"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import ocwdphot as P, ocwd as O, ocwdreal as W
B = "data/clusters/oc/"; z = pd.read_parquet(B + "robust.parquet").reset_index(drop=True); pd.set_option("display.width", 250); o = []
for q in z.itertuples():
    c = [P.test(q.MGi, la, q.A - 2 * q.eA, q.dN, q.sN, q.dK, q.sK)[0] for la in [q.la] + [x for x in (8., 8.5, 9., 9.4, 9.7) if x > q.la and q.MGi > np.interp(x, *P.F.TO)]]; o.append(np.nanmin(c) if np.isfinite(c).any() or np.isinf(c).any() else np.nan)
z["crob"] = o; z["hard"] = z.r1 & (z.r2 | ((z.crob > 9) & (z.cdark < 6))); s, _ = O.table(); m = s[~s.source_id.isin(z.source_id)]
for c, e in (("pmra", None), ("pmdec", None), ("plx", None)):
    g = m.groupby("ID")[c]; z["d" + c] = z[c] - z.ID.map(g.median()); z["s" + c] = z.ID.map(g.agg(lambda x: 1.4826 * (x - x.median()).abs().median()))
z.to_parquet(B + "hard.parquet"); C = ["source_id", "name", "age", "mto", "Dcl", "g", "M1", "P", "e", "A", "eA", "b1", "b2", "m2", "dm", "mw", "crob", "cdark", "dpmra", "spmra", "dpmdec", "spmdec", "dplx", "splx", "d8", "n", "r2"]
print("beat single limit", len(z), "at all ages", z.r1.sum(), "hard", z.hard.sum(), "of these hidden", (z.hard & z.hide).sum()); k = z.hard & ~z.hide if len(sys.argv) < 2 else z.hide; print(z[k][C].round(2).T.to_string())
