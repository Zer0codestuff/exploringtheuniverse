"""Round 8: join of the per-file G tables with exact 64-bit ids (the first join passed through floats and lost digits)."""
import glob, numpy as np, pyarrow.parquet as pq
import pandas as pd
R = "data/clusters/r8/"; L = [t.to_pandas() for t in (pq.read_table(x) for x in sorted(glob.glob(R + "gs2/*.parquet"))) if t.num_rows]; assert all(t.source_id.dtype == "int64" for t in L)
g = pd.concat(L).drop_duplicates("source_id"); ids = pd.read_parquet(R + "orb.parquet", columns=["source_id"]).source_id; print("G for", ids.isin(g.source_id).sum(), "of", len(ids), "NULL G", g.phot_g_mean_mag.isna().sum())
r = pd.read_parquet(R + "gmag/rv.parquet").merge(g, on="source_id"); print("same as velocity catalogue: largest difference", (r.phot_g_mean_mag_x - r.phot_g_mean_mag_y).abs().max()); g.to_parquet(R + "gmag/all.parquet")
