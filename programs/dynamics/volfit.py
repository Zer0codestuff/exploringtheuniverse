"""Stage 1 of the dark-companion search: 5, 7 and 9-parameter fits plus a photocentre-orbit scan for every star of the volume sample with raw epochs. Usage: volfit.py NPROC -> data/dynamics/vol/fits.parquet (incremental)"""
import os, sys, glob, time, numpy as np, pandas as pd
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cdnraw as C, epveto as V; from gdr4 import fit
D = C.ROOT + "/data/dynamics/vol/"


def one(a):
    sid, G = a
    try:
        b = C.load(sid)
        if len(b) < 20: return dict(source_id=sid, n=len(b))
        f = [fit.linear(b, k) for k in (1, 2, 3)]; p, e = f[1]["p"], f[1]["err"]; q, h = f[2]["p"], f[2]["err"]; J = [k for k in q if k in ("jra", "jdec")]
        o = dict(source_id=sid, n=len(b), span=np.ptp(b.t.values), j5=f[0]["jitter"], j7=f[1]["jitter"], j9=f[2]["jitter"], l5=f[0]["lnL"], l7=f[1]["lnL"], l9=f[2]["lnL"], ax=p["accra"], ay=p["accdec"], eax=e["accra"], eay=e["accdec"], plx=p["plx"] if "plx" in p else np.nan, a9x=q["accra"], a9y=q["accdec"], ea9x=h["accra"], ea9y=h["accdec"])
        if J: o.update(jx=q[J[0]], jy=q[J[1]], ejx=h[J[0]], ejy=h[J[1]])
        z = V.Star(sid, G); T7, TO, R, fb, _, _ = z.stats(z.w); o.update(TO=TO[0], R=R[0], fbest=fb[0]); return o
    except Exception as e: return dict(source_id=sid, n=-1, err=repr(e)[:80])


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    v = pd.concat(pd.read_parquet(f) for f in glob.glob(D + "vol_*_*.parquet")).drop_duplicates("source_id"); v = v[v.parallax > 10]; G = v.set_index("source_id").raw_g_mean_mag; have = [int(x[:-8]) for x in os.listdir(C.RAW)]; O = D + "fits.parquet"; done = pd.read_parquet(O) if os.path.exists(O) else pd.DataFrame(dict(source_id=pd.Series(dtype="int64"))); k = set(done.source_id); L = [(h, float(G[h])) for h in have if h in G.index and h not in k]; t = time.time()
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: d = pd.DataFrame(list(ex.map(one, L, chunksize=50)))
    d = pd.concat([done, d], ignore_index=True) if len(done) else d; d.to_parquet(O); print(len(L), "new,", len(d), "total %.0fs" % (time.time() - t))
