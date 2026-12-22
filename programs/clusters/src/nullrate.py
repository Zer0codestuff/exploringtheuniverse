"""Pair counts and ratios with the stars lost by the null trap added, same frozen rule."""
import sys, glob, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import compare as C, wideana as W
w = pd.concat([pd.read_parquet(f) for f in glob.glob("data/clusters/wide_null.parquet.part*")]).drop_duplicates(["source_id", "kind", "T7"]); w.to_parquet("data/clusters/wide_null_all.parquet"); al = ((w.P - 1).abs() < .04) | ((w.P - .5).abs() < .015); w["det"] = ((w.T7 > W.T7) | ((w.To > W.TO) & ~al)) & (w.s2 < 2.5) & (w.A < 1.3); x = w[w.kind == "data"]
cl, fd, c1 = (pd.read_parquet(f"data/clusters/null_{k}.parquet") for k in ("cl", "fd", "c1"))
def look(n, s): q = x[x.source_id.isin(s.source_id)]; print(f"{n}: {len(s)} added, tested {len(q)}, pairs {q.det.sum()}; fail A {(q.A >= 1.3).sum()}, s2 {(q.s2 >= 2.5).sum()}"); return q
look("cluster", cl); print(x[x.source_id.isin(cl.source_id)].merge(cl[["source_id", "cluster", "dv", "edv", "zplx", "drv", "bp_rp", "phot_g_mean_mag"]], on="source_id")[["source_id", "cluster", "T7", "To", "P", "A", "s2", "det", "dv", "edv", "zplx", "drv", "bp_rp"]].round(2).to_string())
re, ma = look("retrograde field", fd[fd.vphi < 0]), look("matched field", fd[fd.matched]); look("all fast field", fd); look("nitrogen normal", c1[c1.norm]); look("nitrogen rich", c1[c1.rich]); print(x[x.source_id.isin(c1[c1.rich].source_id)][["source_id", "T7", "To", "P", "A", "s2", "det"]].round(2).to_string())
c, f = C.load(); F = pd.read_parquet("data/clusters/fieldall.parquet"); F = F[F.vphi < 0]; a, m, b = C.rate(F), C.rate(f), C.rate(c)
def add(r, q): return r[0] + int(q.det.sum()), r[1] + len(q), r[2] * (r[1] + len(q)) / r[1], r[3]
k = x[x.source_id.isin(cl[cl.D.between(2.2, 9) & cl.bp_rp.between(.8, 2)].source_id)]; k = k[k.source_id.isin(cl[cl.dv < 3 * np.sqrt(2) * np.sqrt(cl.sig0 ** 2 / np.sqrt(1 + cl.rrh ** 2) + cl.edv ** 2 / 2 + 9)].source_id)]
for n, r, q in (("retrograde", a, re), ("matched", m, ma)):
    r2, b2 = add(r, q), add(b, k); C.show(n + " old", r); C.show(n + " new", r2); C.show("clusters old", b); C.show("clusters new", b2); print("   ratio field/cluster old %.2f (%.2f to %.2f) new %.2f (%.2f to %.2f)" % (*C.ratio(r, b), *C.ratio(r2, b2)), "| cluster/field old %.3f new %.3f" % (1 / C.ratio(r, b)[0], 1 / C.ratio(r2, b2)[0]))
