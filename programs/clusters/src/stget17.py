"""Goal B: DataLink epochs of atlas stars with 16 <= G0 < 17 (all groups), few requests. Saves only which ids arrived."""
import sys, numpy as np, pandas as pd; sys.path[:0] = [".", "programs/clusters/src"]; import stsel as A, time; from gdr4 import epochs as E
w = pd.read_parquet("data/clusters/st/want17.parquet"); I = w.dr3.tolist(); print(len(I), "stars", flush=True); n = 10; t0 = time.time()
for i in range(0, len(I), n):
    for a in range(8):
        try: E.fetch(I[i:i + n]); break
        except Exception as e: print("wait", str(e)[:100], flush=True); time.sleep(60 * (a + 1))
    print(i, round(time.time() - t0), "s", flush=True); time.sleep(2)
