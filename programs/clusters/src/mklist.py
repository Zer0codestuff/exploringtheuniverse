"""Merge the per-cluster catalogue pulls into one table with tangential offsets in km/s; write the golden-sample epoch list."""
import sys, glob, os, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import gctab as gt
c = gt.load().set_index("name"); R = []
for f in glob.glob("data/clusters/members/*.parquet"):
    n = os.path.basename(f)[:-8]; d = pd.read_parquet(f)
    if not len(d): continue
    d["cluster"] = n; R.append(d[d.phot_g_mean_mag < 18.7])
d = pd.concat(R, ignore_index=True); q = c.loc[d.cluster]; d["D"] = q.D.values
d["x"] = (d.ra - q.ra.values) * np.cos(np.radians(d.dec)) * 60; d["y"] = (d.dec - q.dec.values) * 60; d["r"] = np.hypot(d.x, d.y); d["rrh"] = d.r / np.degrees(q.rhl.values / q.D.values / 1e3) / 60
d["dv"] = 4.7405 * d.D * np.hypot(d.pmra - q.pmra.values, d.pmdec - q.pmdec.values); d["edv"] = 4.7405 * d.D * np.hypot(d.pmra_error, d.pmdec_error)
d["zplx"] = (d.parallax + 0.035 - 1 / d.D) / np.hypot(np.hypot(d.parallax_error, 0.025), 0.03 / d.D); d["sig0"] = q.sig0.values; d["vesc"] = q.vesc.values; d["drv"] = d.radial_velocity - q.rv.values
for col in ("rv_nb_transits", "radial_velocity", "radial_velocity_error"): d[col] = pd.to_numeric(d[col], errors="coerce")
d["mem"] = (d.dv < np.minimum(2.5 * d.vesc, 80) + 2 * d.edv) & ((d.zplx.abs() < 5) | d.zplx.isna())
d = d.sort_values("source_id").drop_duplicates("source_id"); d.to_parquet("data/clusters/stars.parquet")
g = d[(d.phot_g_mean_mag < 16.05) & (d.dv < 60 + 3 * d.edv)]; g[["source_id", "D", "cluster"]].to_parquet("data/clusters/ep/list_gold.parquet")
print(d.cluster.nunique(), len(d), "gold list", len(g), "mem gold", (g.mem).sum(), "mem<17", (d.mem & (d.phot_g_mean_mag < 17)).sum())
