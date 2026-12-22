"""bhwide.prof for every accelerating star of the 100 pc sample (delta lnL > 15), 4 processes. Output bhw/vol_all.parquet"""
import bhwide as B, pandas as pd, numpy as np, time, sys
from concurrent.futures import ProcessPoolExecutor
if __name__ == "__main__":
    d = pd.read_parquet(B.C.ROOT + "/data/dynamics/vol/sum.parquet"); d = d[(d.sg > 15) & (d.aau > .02)].sort_values("aau", ascending=False); L = [(int(r.source_id), r.raw_g_mean_mag, r.parallax, 0) for r in d.itertuples()]; t = time.time(); print(len(L), flush=True)
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: q = pd.DataFrame(list(ex.map(B.one, L, chunksize=10)))
    q.merge(d[["source_id", "aau", "F", "sg", "acc", "ms"]], on="source_id").to_parquet(B.D + "vol_all.parquet"); print("done", len(q), "%.0fs" % (time.time() - t))
