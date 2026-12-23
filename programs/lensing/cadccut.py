"""Cutouts of public CFHT and Subaru images around a position from the CADC archive. usage: cadccut.py <name> <ra> <dec> [radius deg]"""
import sys, io, os, requests, pandas as pd; from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
nm, ra, de = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); rad = float(sys.argv[4]) if len(sys.argv) > 4 else .03; B = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/"; D = f"data/lensing/qso/cadc/{nm}/"; os.makedirs(D, exist_ok=True)
q = f"SELECT o.collection c, p.productID p, p.energy_bandpassName b, p.time_exposure e, p.time_bounds_lower t, p.dataRelease rel, a.uri FROM caom2.Plane p JOIN caom2.Observation o ON p.obsID=o.obsID JOIN caom2.Artifact a ON a.planeID=p.planeID WHERE CONTAINS(POINT('ICRS',{ra},{de}),p.position_bounds)=1 AND p.calibrationLevel>=2 AND o.collection NOT IN ('TESS','VLASS','APASS','IRIS','NOAO','SDSS','JCMT','SCUBA-LC')"
d = pd.read_csv(io.StringIO(requests.get(B + "argus/sync", params=dict(LANG="ADQL", FORMAT="csv", QUERY=q), timeout=110).text)); d = d[d.uri.str.contains(r"\.fits") & (d.rel.astype(str) < "2026-12-23")]; print(d.groupby(["c", "b"]).size().to_dict()); d.to_csv(D + "list.csv", index=False)
def one(r):
    f = D + r.uri.split("/")[-1].replace(".fz", "")
    if not os.path.exists(f):
        x = requests.get(B + "caom2ops/sync", params={"ID": r.uri, "CIRCLE": f"{ra} {de} {rad}"}, timeout=300)
        if x.status_code != 200 or x.content[:6] != b"SIMPLE": return r.uri, x.status_code, x.text[:120]
        open(f, "wb").write(x.content)
    h = fits.open(f); return f.split("/")[-1], r.b, [(i, x.data.shape, x.header.get("FILTER")) for i, x in enumerate(h) if x.data is not None]
with ThreadPoolExecutor(3) as p:
    for o in p.map(one, d.itertuples()): print(*o)
