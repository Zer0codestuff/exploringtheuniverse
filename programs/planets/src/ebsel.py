"""Merge eclipsing-binary lists on near.parquet -> data/planets/eb/ebsel.parquet (one row per star, period, sources), out/eb_ids.csv, out/ebc_ids.csv (matched non-eclipsing controls)"""
import glob, numpy as np, pandas as pd
from scipy.spatial import cKDTree
D, O = "data/planets/eb/", "programs/planets/out/"
n = pd.read_parquet(D + "near.parquet").drop_duplicates("source_id").reset_index(drop=True)
def xyz(r, d): r, d = np.radians(r), np.radians(d); return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])
dt = -17.5; ra0 = n.ra + n.pmra.fillna(0) * dt / 3.6e6 / np.cos(np.radians(n.dec)); de0 = n.dec + n.pmdec.fillna(0) * dt / 3.6e6
T = cKDTree(xyz(ra0, de0)); L = []
e = pd.read_parquet(D + "VariEclipsingBinary.parquet", columns=["source_id", "frequency", "derived_primary_ecl_depth", "derived_secondary_ecl_depth", "derived_primary_ecl_duration", "derived_primary_ecl_phase", "derived_secondary_ecl_phase", "global_ranking", "sample_classification"])
e = e[e.source_id.isin(n.source_id)]; e["pin"] = 1 / e.frequency; L.append(e.assign(src="gaia")[["source_id", "pin", "src"]])
def match(t, ra, de, mag, per, tag, rad=4., dm=1.0):
    ra, de, per, mag = [pd.to_numeric(t[c], errors="coerce").values for c in (ra, de, per, mag)]; ok = np.isfinite(ra + de + per); q = T.query_ball_point(xyz(ra[ok], de[ok]), rad / 206265); r = []
    for j, (m, p) in zip(q, zip(mag[ok], per[ok])):
        j = [k for k in j if abs(n.phot_g_mean_mag[k] - m) < dm]
        if j: k = min(j, key=lambda k: n.phot_g_mean_mag[k]); r.append((n.source_id[k], p, tag))
    print(tag, ok.sum(), len(r)); L.append(pd.DataFrame(r, columns=["source_id", "pin", "src"]))
t = pd.read_parquet(D + "tesseb.parquet")
t0 = pd.to_numeric(t.TIC); t["mag"] = np.nan
# TESS list has no magnitude here: take the brightest star inside 4 arcsec
def matcht():
    ra, de, per = [pd.to_numeric(t[c], errors="coerce").fillna(-99).values for c in ("RAJ2000", "DEJ2000", "Per")]; r = []
    for j, p in zip(T.query_ball_point(xyz(ra, de), 4 / 206265), per):
        if j: k = min(j, key=lambda k: n.phot_g_mean_mag[k]); r.append((n.source_id[k], p, "tess"))
    print("tess", len(r)); L.append(pd.DataFrame(r, columns=["source_id", "pin", "src"]))
matcht()
for f in sorted(glob.glob(D + "vsx_*.parquet")):
    v = pd.read_parquet(f); match(v, "RAJ2000", "DEJ2000", "max", "Period", "vsx" + f.split("_")[-1][:-8])
a = pd.concat(L); a = a[a.pin.between(.1, 100)]
pr = {"tess": 0, "vsxEA": 1, "vsxED": 1, "gaia": 2}; a["o"] = a.src.map(pr).fillna(3); a = a.sort_values("o")
s = a.groupby("source_id").agg(pin=("pin", "first"), src=("src", lambda x: "+".join(sorted(set(x)))), nsrc=("src", "nunique")).reset_index().merge(n, on="source_id").merge(e.drop(columns=["pin", "frequency"]), on="source_id", how="left")
s["vtype"] = s.src.str.extract(r"vsx(E\w*)")[0]; s.to_parquet(D + "ebsel.parquet"); print("EBs", len(s)); d = 1000 / s.parallax
print(pd.crosstab(pd.cut(d, [0, 50, 100, 150, 200, 300]), pd.cut(s.phot_g_mean_mag, [0, 9, 11, 13, 14, 15]))); print(s.src.value_counts().head(12)); print(pd.cut(s.pin, [0, .5, 1, 3, 10, 40, 100]).value_counts(sort=False))
s[["source_id"]].to_csv(O + "eb_ids.csv", index=False)
# controls: same (G, distance, colour), not in any variable list
rng = np.random.default_rng(3); pool = n[~n.source_id.isin(a.source_id) & n.bp_rp.notna()]; f = lambda x: np.column_stack([x.phot_g_mean_mag / .5, np.log(x.parallax) / .1, x.bp_rp.fillna(.8) / .1]); K = cKDTree(f(pool)); _, i = K.query(f(s), k=30); c = pd.unique(np.array([rng.choice(x) for x in i])); c = pool.iloc[c]; c.to_parquet(D + "ebcsel.parquet"); c[["source_id"]].to_csv(O + "ebc_ids.csv", index=False); print("controls", len(c))
