"""Second stage over all stars with S > 30 (or S7 > 25). runvet.py g1,g2 out nproc"""
import sys, glob, os, time, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import vet as V, bhscan as B
from concurrent.futures import ProcessPoolExecutor
SUF = f"_flip{B.FLIP}" if B.FLIP else ""
def job(a):
    s, D, P, g = a
    if B.FLIP: g = B.flip(g, D, (int(s) + B.FLIP) % (1 << 60))
    try: return dict(source_id=s, D=D, **V.vet(g, D, P))
    except Exception as e: return dict(source_id=s, D=D, err=str(e)[:90])
if __name__ == "__main__":
    G = sys.argv[1].split(","); out = sys.argv[2]; R = []; t0 = time.time()
    with ProcessPoolExecutor(int(sys.argv[3])) as ex:
        for x in G:
            r = pd.read_parquet(f"data/clusters/scan_{x}{SUF}.parquet").drop_duplicates("source_id").set_index("source_id"); r = r[(r.S > 30) | (r.S7 > 25)]; print(x, len(r), flush=True)
            fs = sorted(glob.glob(f"data/clusters/ep/{x}/*.parquet"))
            for b in range(0, len(fs), 60):
                e = pd.concat([pd.read_parquet(f) for f in fs[b:b + 60]]); e = e[e.source_id.isin(r.index)]
                R += list(ex.map(job, [(s, r.D[s], r.P[s], g) for s, g in e.groupby("source_id")], chunksize=4)); print(b, len(fs), len(R), f"{time.time()-t0:.0f}s", flush=True)
                pd.DataFrame(R).to_parquet(out)
