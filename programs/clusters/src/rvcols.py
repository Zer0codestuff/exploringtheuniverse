"""Radial-velocity variability columns of the member stars (G < 16.05) from bulk GaiaSource -> data/clusters/rvcols.parquet"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); src = open("programs/clusters/src/nbbulk.py").read().split("def rows")[0]; exec(src)
import time
s = pd.read_parquet("data/clusters/stars.parquet", columns=["source_id", "mem", "phot_g_mean_mag"]); I = np.sort(s[s.mem & (s.phot_g_mean_mag < 16.05)].source_id.values)
F["k"] = [np.searchsorted(I, h, "right") - np.searchsorted(I, l, "left") for l, h in zip(F.lo, F.hi)]; X = F[F.k > 0]; print(len(I), "files", len(X))
with fs.open(H + X.f.iloc[0]) as h: names = pq.ParquetFile(h).schema_arrow.names
W = [n for n in names if n.startswith("rv_") or "radial_vel" in n or n in ("source_id", "grvs_mag", "rvs_spec_sig_to_noise", "vbroad")]; print(W)
def go(x):
    for a in range(6):
        try:
            with fs.open(H + x, cache_type="readahead") as h:
                p = pq.ParquetFile(h); j = p.schema_arrow.names.index("source_id"); O = []
                for r in range(p.metadata.num_row_groups):
                    q = p.metadata.row_group(r).column(j).statistics
                    if np.searchsorted(I, q.max, "right") > np.searchsorted(I, q.min, "left"): d = p.read_row_group(r, W).to_pandas(); O.append(d[d.source_id.isin(I)])
                return pd.concat(O) if O else None
        except Exception as e: err = e; time.sleep(3 * 2 ** a)
    print("ERR", x, err)
with ThreadPoolExecutor(6) as ex: d = pd.concat([y for y in ex.map(go, X.f) if y is not None]).drop_duplicates("source_id")
d.to_parquet("data/clusters/rvcols.parquet"); print(len(d)); print(d.describe().T.round(3).to_string())
