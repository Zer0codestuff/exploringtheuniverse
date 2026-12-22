"""High-resolution images, X-ray and radio counterparts at a position: archives.py ra dec [radius_arcsec]"""
import sys, io, json, requests, pandas as pd
ra, de = map(float, sys.argv[1:3]); r = float(sys.argv[3]) if len(sys.argv) > 3 else 30.
def show(n, f):
    try: print("##", n, "\n", f(), flush=True)
    except Exception as e: print("##", n, "ERROR", repr(e)[:200], flush=True)
def mast():
    q = dict(service="Mast.Caom.Cone", params=dict(ra=ra, dec=de, radius=r / 3600), format="json", pagesize=2000, page=1); d = pd.DataFrame(requests.post("https://mast.stsci.edu/api/v0/invoke", data=dict(request=json.dumps(q)), timeout=120).json()["data"]); return d.groupby(["obs_collection", "instrument_name"]).size().to_string() if len(d) else "none"
def tap(u, q, **k): x = requests.get(u, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, **k), timeout=120); d = pd.read_csv(io.StringIO(x.text)); return d.to_string()[:1500] if len(d) else "none"
eso = f"SELECT instrument_name, dp_cat, count(*) AS n FROM dbo.raw WHERE dp_cat='SCIENCE' AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{max(r, 60) / 3600})) GROUP BY instrument_name, dp_cat"
show("MAST (HST, JWST, Swift, GALEX, TESS)", mast); show("ESO raw science within 1 arcmin", lambda: tap("https://archive.eso.org/tap_obs/sync", eso))
show("Gemini", lambda: (lambda j: pd.DataFrame(j)[["instrument", "observation_type", "ut_datetime"]].to_string()[:800] if j else "none")(requests.get(f"https://archive.gemini.edu/jsonsummary/canonical/ra={ra}/dec={de}/sr={r}", timeout=120).json()))
show("Keck KOA NIRC2", lambda: tap("https://koa.ipac.caltech.edu/TAP/sync", f"select koaid, targname from koa_nirc2 where contains(point('J2000',ra,dec),circle('J2000',{ra},{de},{r / 3600}))=1"))
V = "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync"
for n, t, a, d, R in (("ROSAT 2RXS", "J/A+A/588/A103/cat2rxs", "RAJ2000", "DEJ2000", 60), ("4XMM-DR13", "IX/69/xmm4d13s", "RA_ICRS", "DE_ICRS", 15), ("Chandra CSC2", "IX/57/csc2master", "RAICRS", "DEICRS", 10), ("Swift 2SXPS", "IX/58/2sxps", "RAJ2000", "DEJ2000", 15), ("NVSS", "VIII/65/nvss", "RAJ2000", "DEJ2000", 45), ("RACS-low", "J/other/PASA/38.58/galcut", "RAJ2000", "DEJ2000", 25), ("VLASS QL", "J/ApJS/255/30/comp", "RAJ2000", "DEJ2000", 10), ("TGSS", "J/A+A/598/A78/table3", "RAJ2000", "DEJ2000", 30), ("ATNF pulsars", "B/psr/psr", "RAJ2000", "DEJ2000", 600)):
    show(n, lambda: tap(V, f"SELECT TOP 5 * FROM \"{t}\" WHERE 1=CONTAINS(POINT('ICRS',{a},{d}),CIRCLE('ICRS',{ra},{de},{R / 3600}))"))
