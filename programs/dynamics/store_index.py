"""Index of the all-sky store: source_id -> file, row. Output data/dynamics/store_index.parquet"""
import os, sys, glob, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
D = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../data")); fs = sorted(glob.glob(D + "/allsky/src/*.parquet"))
def one(i): d = pd.read_parquet(fs[i]); return pd.DataFrame(dict(source_id=d["source_id" if "source_id" in d else d.columns[0]].astype("int64"), f=np.int16(i), row=np.arange(len(d), dtype="int32"), n=d.n))
with ThreadPoolExecutor(4) as p: d = pd.concat(p.map(one, range(len(fs))), ignore_index=True)
d = d.sort_values("source_id"); d.to_parquet(D + "/dynamics/store_index.parquet"); pd.Series([os.path.basename(x)[:-8] for x in fs]).to_csv(D + "/dynamics/store_files.txt", index=False, header=False); print(len(d), d.source_id.duplicated().sum()); b = d.source_id.values >> 55
print("level-2 regions covered", len(np.unique(b)), "of 192", {int(k): int(v) for k, v in zip(*np.unique(b, return_counts=True))})
