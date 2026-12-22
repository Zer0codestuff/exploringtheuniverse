"""Read the compact all-sky store written by ingest.py."""
import os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ephem
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "data", "allsky")
def decode(tr, src):
    """dict of flat transit arrays plus offsets 'o' (source i owns rows o[i]:o[i+1]). t in Julian years from J2017.5, w,s in mas, th in rad."""
    a = {c: tr[c].to_numpy() for c in ("t", "th", "w", "s", "x", "q")}
    d = dict(t=a["t"] / ephem.YR, th=a["th"] * (2 * np.pi / 2 ** 22), w=a["w"] * 1e-3, s=1e-3 * np.exp(a["s"] / 25.), x=1e-2 * np.exp(a["x"] / 25.), q=a["q"])
    n = src["n"].to_numpy(); d["o"] = np.r_[0, np.cumsum(n)]; k = np.repeat(np.arange(len(n)), n)
    ra, de = src["ra0"].to_numpy(), src["dec0"].to_numpy(); e, no, _ = ephem.triad(ra, de)
    x = (a["t"] + ephem.TREF - ephem.G0) / ephem.DG; i = x.astype(np.int64); f = (x - i)[:, None]
    P = ephem.GRID[i] * (1 - f) + ephem.GRID[i + 1] * f           # barycentric correction (< 500 s) is negligible here
    d["pE"], d["pN"] = -(P * e[k]).sum(1), -(P * no[k]).sum(1); d["fw"] = np.sin(d["th"]) * d["pE"] + np.cos(d["th"]) * d["pN"]
    return d
def load(name):
    src = pq.read_table(f"{OUT}/src/{name}.parquet"); return decode(pq.read_table(f"{OUT}/tr/{name}.parquet", use_threads=False), src), src.to_pandas()
def names(): return sorted(x[:-8] for x in os.listdir(OUT + "/tr") if x.endswith(".parquet"))
