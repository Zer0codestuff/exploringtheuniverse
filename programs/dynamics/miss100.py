"""Within 100 pc: stars with a DR4 orbit (P > 4 yr, A > 0.3) that the first census did not fit: why, and which are dark"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import dcan200 as A; D = A.D
m = pd.read_parquet(D + "miss100.parquet"); d = A.census(-99, (10, 1000), "final100b.parquet"); d = d[d.source_id.isin(m.source_id)]; s = pd.read_parquet(D + "sum.parquet").drop_duplicates("source_id").set_index("source_id"); d["sum_sg"] = d.source_id.map(s.sg); d["insum"] = d.source_id.isin(s.index); d = d.merge(m[["source_id", "ruwe"]], on="source_id")
print("stars", len(m), "fitted and FGK beyond 10 mas", len(d), "| not in the parent list", (~d.insum).sum(), "of these null ruwe", (d.ruwe.isna() & ~d.insum).sum(), "| in the list, curvature below 15 then and now", (d.insum & (d.sg < 15)).sum(), "above 15 now", (d.insum & (d.sg >= 15)).sum())
print("dark, 5 to 20 yr, curvature > 15:"); z = d[d.dark & d.P.between(4, 30) & (d.sg > 15)].sort_values("m2"); print(z[["source_id", "G", "MG", "bp_rp", "plxo", "plx_gs", "ruwe", "sg", "sum_sg", "insum", "P", "e", "A", "M1", "m2", "pd", "how"]].round(2).to_string())
