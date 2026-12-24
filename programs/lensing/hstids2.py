"""Gaia DR3 ids (VizieR mirror, 1.5 arcsec cones) of Hubble targets outside S -> data/lensing/qso/hst/ids3.csv. DR3 and DR4 share most identifiers; the image download shows if one is missing."""
import requests, pandas as pd
h = pd.read_csv("data/lensing/qso/hst/snapfit_gaia.csv"); q = h[h.source_id == 0].dropna(subset=["ra"]); O = []
for r in q.itertuples():
    for u in ("https://vizier.cfa.harvard.edu",):
        try: t = requests.get(u + "/viz-bin/asu-tsv", params={"-source": "I/355/gaiadr3", "-c": f"{r.ra:.6f} {r.dec:+.6f}", "-c.rs": "1.5", "-out": "Source,RA_ICRS,DE_ICRS,Gmag"}, timeout=25).text
        except Exception as e: print(r.name, str(e)[:50], flush=True); continue
        L = [l.split("\t") for l in (z.strip() for z in t.splitlines()) if l and l[0].isdigit() and "\t" in l]; O += [dict(name=r.name, source_id=int(a[0]), ra=float(a[1]), dec=float(a[2]), G=float(a[3])) for a in L]; print(r.name, len(L), flush=True); break
pd.DataFrame(O).to_csv("data/lensing/qso/hst/ids3.csv", index=False); print(len(O))
