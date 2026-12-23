"""M2 cone of 12 deg from the bulk velocity files, bias corrected -> data/clusters/r7/M2_rv12.parquet"""
import glob, numpy as np, pandas as pd
A = []
for f in sorted(glob.glob("data/clusters/r7/rv/*.parquet")):
    d = pd.read_parquet(f, columns=["source_id", "ra", "dec"]); c = np.sin(np.radians(d.dec)) * np.sin(np.radians(-.82325)) + np.cos(np.radians(d.dec)) * np.cos(np.radians(-.82325)) * np.cos(np.radians(d.ra - 323.36258)); k = (c > np.cos(np.radians(12))).values
    if k.any(): d = pd.read_parquet(f)[k]; A.append(d[d.radial_velocity.notna()])
a = pd.concat(A, ignore_index=True); a["plx"] = a.parallax - a.tentative_parallax_bias; a.to_parquet("data/clusters/r7/M2_rv12.parquet"); print(len(a), a.plx.notna().mean())
