"""Metallicity, gravity, abundances of cluster and field giants from the DR4 bulk tables -> data/clusters/ap_{ApRvs,ApChem,ApXp}.parquet"""
import sys, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import bulk
s = pd.read_parquet("data/clusters/stars.parquet", columns=["source_id", "mem", "phot_g_mean_mag"]); ids = set(s[s.mem & (s.phot_g_mean_mag < 16.05)].source_id) | set(pd.read_parquet("data/clusters/field_sel.parquet").source_id)
f = pd.read_parquet("data/clusters/field90.parquet"); ids |= set(f[f.vt > 180].source_id); ids = list(ids)
C = dict(ApRvs=["source_id"] + [a + b for a in ("teff", "logg", "mh", "alphafe", "feh") for b in ("_gspspec", "_gspspec_lower", "_gspspec_upper", "_gspspec_calib")] + ["flags_gspspec", "chisq_gspspec"], ApChem=None,
         ApXp=["source_id"] + ["teff_gspphot", "logg_gspphot", "mh_gspphot", "mh_gspphot_lower", "mh_gspphot_upper", "feh_gspphot", "ag_gspphot", "ebpminrp_gspphot", "distance_gspphot", "libname_gspphot", "mass_flame", "age_flame", "evolstage_flame", "radius_flame", "lum_flame"])
for t in sys.argv[1:] or ["ApRvs", "ApChem", "ApXp"]: d = bulk.get("Astrophysical_parameters/" + t, ids, C[t]); d.to_parquet(f"data/clusters/ap_{t}.parquet"); print(d.describe().T.iloc[:, [0, 1, 5]].to_string())
