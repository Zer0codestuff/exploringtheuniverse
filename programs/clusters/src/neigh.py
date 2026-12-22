"""All DR4 sources (G < 19.5) around every cluster, no proper-motion cut, for the neighbour test: data/clusters/nb/<cluster>.parquet"""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, "."); sys.path.insert(0, "programs/clusters/src")
from gdr4.tap import tap_async
import gctab as gt
c = gt.load(); c["ang"] = np.minimum(np.degrees(5 * c.rhl / c.D / 1e3), 0.7).clip(lower=0.03) + .002; os.makedirs("data/clusters/nb", exist_ok=True)
import time
def one(i):
    for a in range(8):
        if one_(i): return
        time.sleep(60 * (a + 1))
def one_(i):
    r = c.iloc[i]; f = f"data/clusters/nb/{r['name']}.parquet"
    if os.path.exists(f): return True
    try:
        d = tap_async(f"select source_id, ra, dec, pmra, pmdec, phot_g_mean_mag from gaiadr4.gaia_source where 1=contains(point(ra,dec),circle({r.ra},{r.dec},{r.ang:.4f})) and phot_g_mean_mag<19.5", verbose=False)
        d.to_parquet(f); print(i, r["name"], len(d), "TRUNCATED?" if len(d) >= 2999999 else "", flush=True); return True
    except Exception as e: print(i, r["name"], "ERR", str(e)[-60:].strip()[:40], flush=True)
from concurrent.futures import ThreadPoolExecutor
n = pd.read_parquet("data/clusters/stars.parquet", columns=["cluster", "mem", "phot_g_mean_mag"]).query("mem and phot_g_mean_mag<16").cluster.value_counts()
o = sorted(range(len(c)), key=lambda i: -n.get(c["name"].iloc[i], 0))
with ThreadPoolExecutor(2) as ex: list(ex.map(one, o))
