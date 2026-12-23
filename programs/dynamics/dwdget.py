"""Goal F: DataLink epochs of the white dwarfs within 100 pc fainter than G = 16, one star per request (the service needs 30 to 60 s whatever the size), in random order so that a part of the list is a fair sample. dwdget.py Gmin Gmax threads"""
import os, sys, time, numpy as np, pandas as pd; sys.path.insert(0, ".")
from concurrent.futures import ThreadPoolExecutor; from gdr4 import epochs as ep
lo, hi, n = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]); mid = "MID" in os.environ; d = pd.read_parquet("data/dynamics/dwd/" + ("sample3" if mid else "sample") + ".parquet"); d = d[(d.parallax > (6 if mid else 10)) & (d.g > lo) & (d.g <= hi) & ((d.parallax_error < .5) | (not mid))].sample(frac=1, random_state=5); F = lambda i: f"{ep.CACHE}/EPOCH_ASTROMETRY/{i}.parquet"; I = [i for i in d.source_id if not os.path.exists(F(i))]; print(len(d), "stars,", len(I), "to get", flush=True); t0 = time.time(); K = [0, 0]
def one(i):
    try: ep.fetch([i], retries=4); K[0] += 1
    except Exception as e: K[1] += 1; print(i, repr(e)[:120], flush=True)
    if sum(K) % 50 == 0: print(K, f"{time.time() - t0:.0f}s", flush=True)
with ThreadPoolExecutor(n) as p: list(p.map(one, I))
print("done", K)
