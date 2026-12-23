"""2MASS + AllWISE for the quiet stars in chunks with four threads -> data/dynamics/light/quiet.parquet"""
import sys, os, time, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor; sys.path[:0] = ["programs/dynamics", "."]; import wise
O = "data/dynamics/light/qp/"; os.makedirs(O, exist_ok=True); d = pd.read_parquet("data/dynamics/light/quiet0.parquet"); d = d.sample(40000, random_state=3).sort_values("source_id").reset_index(drop=True); C = 1000
def one(i):
    f = O + f"{i:03d}.parquet"
    if not os.path.exists(f): t = time.time(); wise.both(d.iloc[i * C:(i + 1) * C]).to_parquet(f); print(i, round(time.time() - t), "s", flush=True)
with ThreadPoolExecutor(5) as x: list(x.map(one, range(len(d) // C)))
p = pd.concat([pd.read_parquet(O + f) for f in sorted(os.listdir(O))]); d = d.merge(p, on="source_id", how="left"); d.to_parquet("data/dynamics/light/quiet.parquet"); print("DONE", len(d), d.k_m.notna().sum(), d.w1mpro.notna().sum())
