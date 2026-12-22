"""volextfit.py ext|gap: raw epochs and orbit fits (parallax inside the orbit) for the stars of vol/ext.parquet. Output bhw/ext_fit.parquet"""
import sys, time, numpy as np, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import bhwide as B
from gdr4 import fit
def one(r):
    try:
        b = B.C.load(r[0])
        if len(b) < 20: return dict(source_id=r[0], n=len(b))
        f = [fit.linear(b, k) for k in (1, 2, 3)]; return dict(source_id=r[0], G=r[1], plx=r[2], sg=f[1]["lnL"] - f[0]["lnL"], lj=f[2]["lnL"], **B.prof(b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values, fit.design(b, 1), r[1], max(r[2], 5)))
    except Exception as e: return dict(source_id=r[0], n=-1, err=repr(e)[:80])
if __name__ == "__main__":
    K = sys.argv[1]; d = pd.read_parquet(f"data/dynamics/vol/{K}.parquet"); B.C.fetch(d.source_id.values, 1); t = time.time(); print("fetched", flush=True)
    q = pd.DataFrame([one((int(r.source_id), r.raw_g_mean_mag, r.parallax)) for r in d.itertuples()]); q.to_parquet(f"data/dynamics/bhw/{K}_fit.parquet"); print("done", len(q), "%.0fs" % (time.time() - t))
