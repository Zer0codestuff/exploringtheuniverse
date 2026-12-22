"""Fetch raw epochs and fit orbits for any list with source_id, G, parallax: dcrun.py LIST.parquet OUT.parquet NPROC (same fit as dc200.py)"""
import sys, os, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import ids
if __name__ == "__main__":
    import bhwide as B, volextfit as X; from concurrent.futures import ProcessPoolExecutor
    s = pd.read_parquet(sys.argv[1]).sort_values("source_id"); f = sys.argv[2]; n = int(sys.argv[3]); t0 = time.time()
    B.C.fetch(s.source_id.values, n); print("fetch %.0fs" % (time.time() - t0), flush=True)
    done = pd.read_parquet(f) if os.path.exists(f) else pd.DataFrame(dict(source_id=np.array([], dtype=np.int64))); s = s[~s.source_id.isin(done.source_id) & np.array([os.path.exists(f"{B.C.RAW}/{i}.parquet") for i in s.source_id])]; print("to fit", len(s), flush=True); R = []
    with ProcessPoolExecutor(n) as ex:
        for i, u in enumerate(ex.map(X.one, [(int(r.source_id), r.G, r.parallax) for r in s.itertuples()], chunksize=16)):
            R.append(u)
            if i % 500 == 499: pd.concat([done, pd.DataFrame(R)]).to_parquet(f); print(i + 1, "%.0fs" % (time.time() - t0), flush=True)
    ids.chk(pd.concat([done, pd.DataFrame(R)])).to_parquet(f); print("fit done", len(R), "%.0fs" % (time.time() - t0))
