"""Does a hidden RUWE cut change the globular result? DR3 RUWE for all searched cluster and field giants, rates with and without RUWE(DR3) < 1.4, and with the null-RUWE rows of DR4 dropped."""
import sys, os, time, numpy as np, pandas as pd
sys.path[:0] = [".", "programs/clusters/src"]; from gdr4.tap import tap; import compare as C; from concurrent.futures import ThreadPoolExecutor
c, f = C.load(); F = pd.read_parquet("data/clusters/fieldall.parquet"); F = F[F.vphi < 0]; o = "data/clusters/dr3ruwe.parquet"; ids = np.unique(np.r_[c.source_id.unique(), F.source_id.unique()])
if not os.path.exists(o):
    q = lambda k: tap("select source_id, ruwe, parallax, pmra, pmdec, astrometric_params_solved from gaiadr3.gaia_source where source_id in (" + ",".join(map(str, k)) + ")", timeout=200)
    with ThreadPoolExecutor(2) as ex: r = pd.concat(ex.map(q, np.array_split(ids, len(ids) // 1500 + 1)))
    r.to_parquet(o)
r = pd.read_parquet(o).drop_duplicates("source_id").set_index("source_id"); s = pd.read_parquet("data/clusters/stars.parquet").drop_duplicates("source_id").set_index("source_id"); fr = pd.concat([pd.read_parquet("data/clusters/field_sel.parquet"), pd.read_parquet("data/clusters/retro.parquet")]).drop_duplicates("source_id").set_index("source_id")
print("DR3 ids found", len(r), "of", len(ids)); R4 = pd.concat([s.ruwe, fr.ruwe]); R4 = R4[~R4.index.duplicated()]
for d in (c, F): d["r3"] = d.source_id.map(r.ruwe); d["r4"] = d.source_id.map(R4)
for nm, m in (("all, as in the node", lambda d: d.D > 0), ("DR3 RUWE < 1.4", lambda d: d.r3 < 1.4), ("DR3 RUWE < 1.4 or unknown", lambda d: ~(d.r3 >= 1.4)), ("DR4 RUWE not null", lambda d: d.r4.notna()), ("DR4 RUWE < 1.4, nulls kept", lambda d: ~(d.r4 >= 1.4)), ("DR3 id missing", lambda d: ~d.source_id.isin(r.index))):
    a, b = C.rate(F[m(F)]), C.rate(c[m(c)]); print("--", nm); C.show("retrograde field", a); C.show("clusters", b); print("   ratio %.1f (%.1f to %.1f)" % C.ratio(a, b) if b[0] else "")
for nm, d in (("cluster", c), ("field", F)): x = d[d.kind == "data"]; b = x[x.det]; print(nm, "binaries: DR3 RUWE quantiles", b.r3.quantile([.1, .5, .9]).round(2).tolist(), "share >= 1.4", (b.r3 >= 1.4).mean().round(3), "DR4 null", b.r4.isna().mean().round(3), "| all stars: DR3 >= 1.4", (x.r3 >= 1.4).mean().round(4), "DR4 null", x.r4.isna().mean().round(4))
