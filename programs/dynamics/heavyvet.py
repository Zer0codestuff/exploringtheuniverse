"""Catalogues at the places of the heavy dark companions: UV, X-ray, radio, velocities. VizieR cones."""
import requests, sys
S = {"HD165353": (272.037135, -48.855840), "5814431415723089792": (254.536067, -68.513183), "1522039450816350336": None, "HD15249": (35.357350, -77.645099)}
import pandas as pd; f = pd.read_parquet("data/dynamics/vol/final.parquet").set_index("source_id"); r = f.loc[1522039450816350336]; S["1522039450816350336"] = (r.ra, r.dec)
C = {"GALEX GUVcat": ("II/335/galex_ais", 6), "GALEX AIS": ("II/312/ais", 6), "eRASS1": ("J/A+A/682/A34/erass1-m", 15), "2RXS": ("J/A+A/588/A103/cat2rxs", 40), "4XMM": ("IX/69/xmm4d13s", 15), "NVSS": ("VIII/65/nvss", 30), "SUMSS": ("VIII/81B/sumss212", 20), "VLASS": ("J/ApJS/255/30/comp", 6), "RACS-mid": ("J/other/PASA/41.3/sources", 10), "RACS-low": ("J/other/PASA/38.58/gausscut", 10), "Hipparcos": ("I/239/hip_main", 20), "RAVE": ("III/283/ravedr6", 5), "GALAH": ("J/MNRAS/506/150/stars", 5), "Pulkovo": ("III/252/table8", 20), "GCS": ("V/130/gcs3", 20), "LAMOST": ("V/164/dr5", 5), "WDS": ("B/wds/wds", 20), "SkyMapper": ("II/379/smssdr4", 4), "Swift": ("II/339/uvotssc1", 5), "APASS": ("II/336/apass9", 5), "ASAS-SN rot": ("II/366/catv2021", 10), "TESS TIC": ("IV/39/tic82", 4), "AllWISE": ("II/328/allwise", 5)}
for n, (a, d) in S.items():
    print("==", n, round(a, 4), round(d, 4), flush=True)
    for k, (c, rad) in C.items():
        try:
            t = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": c, "-c": f"{a} {d}", "-c.rs": rad, "-out.max": 3, "-out.add": "_r"}, timeout=60).text; L = [l for l in t.split("\n") if l.strip() and l[0] != "#"]
            if len(L) > 3: h = [x.strip() for x in L[0].split("\t")]; [print("  ", k, {p: q.strip() for p, q in zip(h, l.split("\t")) if q.strip()} if len(h) < 60 else {p: q.strip() for p, q in zip(h, l.split("\t")) if q.strip() and p in ("TIC", "HIP", "TYC", "Teff", "Mass", "Rad", "logg", "MH")}) for l in L[3:]]
            elif "rror" in t[:3000] and "No" not in t[:3000]: print("  ", k, "query problem")
        except Exception as e: print("  ", k, repr(e)[:60])
