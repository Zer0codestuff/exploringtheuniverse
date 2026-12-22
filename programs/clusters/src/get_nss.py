"""All published DR4 non-single-star rows and crowded-field flags inside the cluster cones (one query per table, clusters looped in Python)."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, "."); sys.path.insert(0, "programs/clusters/src")
from gdr4.tap import tap_async
import gctab as gt
c = gt.load(); c["ang"] = np.minimum(np.degrees(5 * c.rhl / c.D / 1e3), 0.7).clip(lower=0.03)
T = ["nss_two_body_orbit","nss_two_body_orbit_supp","nss_acceleration_astro","nss_acceleration_astro_supp","nss_multiple_orbits","nss_vim_fl","bh_two_body_orbit"]
for t in T:
    f = f"data/clusters/nss/{t}.parquet"
    if os.path.exists(f): continue
    out = []
    for k in range(0, len(c), 28):
        w = " or ".join(f"1=contains(point(ra,dec),circle({r.ra},{r.dec},{r.ang:.4f}))" for r in c.iloc[k:k+28].itertuples())
        try: out.append(tap_async(f"select * from gaiadr4.{t} where {w}", verbose=False))
        except Exception as e: print(t, k, "ERR", str(e)[:300], flush=True)
    d = pd.concat([o for o in out if len(o)]) if any(len(o) for o in out) else pd.DataFrame()
    for col in d.columns:
        if d[col].dtype == object: d[col] = d[col].astype(str)
    d.to_parquet(f); print(t, len(d), flush=True)
