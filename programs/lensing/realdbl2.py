"""Real published doubles without the archive: catalogue amplitude from match.parquet, images from the local cache.  realdbl2.py list | fit k n | sum"""
import sys, os; sys.path[:0] = [".", "programs/lensing", "nodes/dark-matter-not-billion-sun-black-holes"]; import numpy as np, pandas as pd; O = "data/lensing/realdbl/"; C = "data/cache/epoch/EPOCH_IMAGE/"
if sys.argv[1] == "list":
    s = open("programs/lensing/realdbl.py").read(); exec(s[s.index("def rows"):s.index("if sys.argv")]); import re; r = rows(); m = pd.read_parquet("data/lensing/qso/match.parquet").drop_duplicates("source_id"); L = []
    for a in r.itertuples():
        d = m[(m.dec - a.dec).abs() < 6e-4]; d = d[((d.ra - a.ra) * np.cos(np.radians(a.dec))).abs() < 6e-4]
        for x in d.itertuples(): L.append((a.tag, x.source_id, x.raw_g_mean_mag, x.ipd_gof_harmonic_amplitude, x.ipd_frac_multi_peak, np.hypot((x.ra - a.ra) * np.cos(np.radians(a.dec)), x.dec - a.dec) * 3600))
    h = pd.read_csv("nodes/gaia-dr4-quasar-pairs-hubble-check/data/hubble_gaia_table.csv")
    for x in m[m.source_id.isin(h.gaia_source_id)].itertuples(): L.append(("HST25", x.source_id, x.raw_g_mean_mag, x.ipd_gof_harmonic_amplitude, x.ipd_frac_multi_peak, 0.))
    d = pd.DataFrame(L, columns="tag source_id G amp fmp off".split()).drop_duplicates("source_id"); d["image"] = [os.path.exists(f"{C}{i}.parquet") and os.path.getsize(f"{C}{i}.parquet") > 5000 for i in d.source_id]; d.to_csv(O + "list2.csv", index=False); print(len(r), len(d), "Hubble in match", d.tag.eq("HST25").sum(), "of", len(h)); print(d.groupby("tag").image.agg(["size", "sum"]).to_string()); print(d[d.tag != "HST25"].to_string())
