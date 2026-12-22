"""Independent test of the step in initial mass: searched members outside the round 1 cuts (colour > 2 or distance < 2.2 kpc or > 9 kpc)."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import wideana as W, compare as C, ocfit as Q, gctab as gt; from scipy.stats import poisson
d = W.load(); d = d[d.pmok & ~d.rvbad & (d.bp_rp > .8)]; d = d[(d.D < 2.2) | (d.bp_rp > 2) | (d.D > 9)]; _, rf = Q.gc(); t = gt.load().set_index("name"); O = []
for n, g in d.groupby("cluster"):
    k, N, e, b = C.rate(g); O.append((n, N, k, b, e * rf, 10 ** t.lMini[n], t.M[n], t.D[n]))
o = pd.DataFrame(O, columns="name n k b exp mini M D".split()).sort_values("mini"); print(o[o.exp > .3].round(2).to_string())
for lo, hi in ((0, 2e5), (2e5, 3e5), (3e5, 5e5), (5e5, 1e6), (1e6, 1e8)):
    z = o[o.mini.between(lo, hi)]; print(f"{lo:g} {hi:g} stars {z.n.sum()} found {z.k.sum()} false {z.b.sum():.2f} expected at the field rate {z.exp.sum():.1f}, ratio {(z.k.sum()-z.b.sum())/max(z.exp.sum(),1e-9):.2f}")
o.to_parquet("data/clusters/oc/newgc.parquet"); x = d[(d.kind == "data") & d.det]; print(x[["cluster", "source_id", "phot_g_mean_mag", "bp_rp", "rrh", "drv", "zplx", "P", "A", "T7", "To"]].round(2).to_string())
