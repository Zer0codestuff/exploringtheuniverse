"""Light curves written by photpass.py (all stars with median G < 16.1), looked up by source_id."""
import os, numpy as np, pandas as pd, pyarrow.parquet as pq
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "data", "allsky"); _ix = [None, 0]
def index():
    """(name, lo, hi) of the finished light-curve files, sorted by source_id."""
    x = pd.read_csv(OUT + "/phot_index.csv", header=None, names=["key", "lo", "hi"]).drop_duplicates("key"); x["nm"] = [os.path.basename(k)[len("EpochPhotometry_"):-8] for k in x.key]
    have = {f[:-10] for f in os.listdir(OUT + "/lc") if f.endswith(".d.parquet")}; return x[x.nm.isin(have)].sort_values("lo").reset_index(drop=True)
def get(ids, ix=None):
    """{source_id: (t [Julian years from J2017.5], mag)} for the ids that have a finished light curve."""
    ids = np.sort(np.asarray(ids, np.int64)); ix = index() if ix is None else ix; out = {}
    if not len(ids): return out
    for r in ix[(ix.hi >= ids[0]) & (ix.lo <= ids[-1])].itertuples():
        a, b = np.searchsorted(ids, [r.lo, r.hi + 1])
        if a == b: continue
        s = pq.read_table(f"{OUT}/lc/{r.nm}.s.parquet"); sid = s["source_id"].to_numpy(); o = np.r_[0, np.cumsum(s["n"].to_numpy())]; j = np.where(np.isin(sid, ids[a:b]))[0]
        if not len(j): continue
        d = pq.read_table(f"{OUT}/lc/{r.nm}.d.parquet", use_threads=False); t = d["t"].to_numpy(); m = d["m"].to_numpy()
        for i in j: q = slice(o[i], o[i + 1]); k = m[q] < 65535; out[int(sid[i])] = ((t[q][k].astype(float) - 1e6) / 315576., m[q][k] / 4000.)
    return out
