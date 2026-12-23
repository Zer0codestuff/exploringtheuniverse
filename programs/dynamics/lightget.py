"""Photometry and host parameters for the light test: all orbits of the node, and quiet stars of the same distances -> data/dynamics/light/{orb,quiet}.parquet"""
import sys, glob, os, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]; import wise, ids; from gdr4 import tap
O = "data/dynamics/light/"; os.makedirs(O, exist_ok=True); D = "data/dynamics/vol/"; H = "data/dynamics/hw/"
def ap(i):
    r = []; i = [int(x) for x in i]
    for k in range(0, len(i), 400):
        s = ",".join(map(str, i[k:k + 400])); a = tap.tap(f"select source_id, teff_gspphot, mh_gspphot, ag_gspphot, azero_gspphot, logg_gspphot, ebpminrp_gspphot from gaiadr4.ap_xp where source_id in ({s})", "light"); b = tap.tap(f"select source_id, mh_gspspec, logg_gspspec, teff_gspspec from gaiadr4.ap_rvs where source_id in ({s})", "light"); c = tap.tap(f"select source_id, l, b, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag from gaiadr4.gaia_source where source_id in ({s})", "light"); r.append(c.merge(a, on="source_id", how="left").merge(b, on="source_id", how="left"))
    return pd.concat(r)
if __name__ == "__main__":
    o = pd.concat([pd.read_parquet(H + "final.parquet").assign(vol=350), pd.read_parquet(D + "final200.parquet").assign(vol=200), pd.read_parquet(D + "final.parquet").assign(vol=100), pd.read_parquet(D + "added100.parquet").assign(vol=100)]); o = ids.chk(o); o = o[o.meas & (o.sg > 15)].drop_duplicates("source_id"); o["pmra"] = 0.; o["pmdec"] = 0.; pm = pd.concat([pd.read_parquet(f, columns=["source_id", "pmra", "pmdec"]) for f in glob.glob(D + "p200/*.parquet")]).drop_duplicates("source_id"); print(len(o), o.source_id.isin(pm.source_id).sum())
    a = []
    for k in range(0, len(o), 400): a.append(tap.tap("select source_id, pmra, pmdec from gaiadr4.all_source_astrometry where source_id in (" + ",".join(map(str, o.source_id.iloc[k:k + 400])) + ")", "light"))
    o = o.drop(columns=["pmra", "pmdec"]).merge(pd.concat(a), on="source_id", how="left"); o = o.merge(wise.both(o), on="source_id", how="left").merge(ap(o.source_id), on="source_id", how="left"); ids.chk(o).to_parquet(O + "orb.parquet"); print("orbits", len(o), o.k_m.notna().sum(), o.w1mpro.notna().sum(), o.mh_gspphot.notna().sum())
