"""Round 8: G magnitude of every star with an orbit, from the velocity catalogue on disk -> data/clusters/r8/gmag/rv.parquet"""
import glob, os, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
d = pd.read_parquet("data/clusters/r8/orb.parquet", columns=["source_id", "solution_type"]); ids = np.sort(d.source_id.values); os.makedirs("data/clusters/r8/gmag", exist_ok=True)
def f(x):
    t = pd.read_parquet(x, columns=["source_id", "phot_g_mean_mag"]); j = np.clip(np.searchsorted(ids, t.source_id.values), 0, len(ids) - 1); return t[ids[j] == t.source_id.values]
with ThreadPoolExecutor(3) as ex: g = pd.concat(ex.map(f, sorted(glob.glob("data/clusters/r7/rv/*.parquet"))))
g.to_parquet("data/clusters/r8/gmag/rv.parquet"); print("orbits", len(d), "with G", len(g), g.phot_g_mean_mag.describe().round(2).to_dict())
m = pd.read_parquet("data/clusters/oc/members.parquet"); m = m[m.Prob > .5]; m = m[m.GaiaDR3.isin(ids)]; print("members with orbit", len(m), "in the velocity catalogue", m.GaiaDR3.isin(g.source_id).sum(), m.Gmag.describe().round(2).to_dict())
