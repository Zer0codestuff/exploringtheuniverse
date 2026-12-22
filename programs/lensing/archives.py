"""High-resolution images, X-ray and radio counterparts at a position: archives.py ra dec [radius_arcsec]"""
import sys, io, json, requests, pandas as pd
ra, de = map(float, sys.argv[1:3]); r = float(sys.argv[3]) if len(sys.argv) > 3 else 30.
def show(n, f):
    try: print("##", n, "\n", f(), flush=True)
    except Exception as e: print("##", n, "ERROR", repr(e)[:200], flush=True)
def mast():
    q = dict(service="Mast.Caom.Cone", params=dict(ra=ra, dec=de, radius=r / 3600), format="json", pagesize=2000, page=1); d = pd.DataFrame(requests.post("https://mast.stsci.edu/api/v0/invoke", data=dict(request=json.dumps(q)), timeout=50).json()["data"]); return d.groupby(["obs_collection", "instrument_name"]).size().to_string() if len(d) else "none"
def tap(u, q, **k): x = requests.get(u, params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, **k), timeout=50); d = pd.read_csv(io.StringIO(x.text), on_bad_lines="skip") if "xml" not in x.text[:200].lower() else [][x.text[:400]]; return d.to_string()[:1500] if len(d) else "none"
eso = f"SELECT instrument_name, dp_cat, count(*) AS n FROM dbo.raw WHERE dp_cat='SCIENCE' AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{max(r, 60) / 3600})) GROUP BY instrument_name, dp_cat"
show("MAST (HST, JWST, Swift, GALEX, TESS)", mast); show("ESO raw science within 1 arcmin", lambda: tap("https://archive.eso.org/tap_obs/sync", eso))
show("Gemini", lambda: (lambda j: pd.DataFrame(j)[["instrument", "observation_type", "ut_datetime"]].to_string()[:800] if j else "none")(requests.get(f"https://archive.gemini.edu/jsonsummary/canonical/ra={ra}/dec={de}/sr={r}", timeout=50).json()))
show("Keck KOA NIRC2", lambda: tap("https://koa.ipac.caltech.edu/TAP/sync", f"select koaid, targname from koa_nirc2 where contains(point('J2000',ra,dec),circle('J2000',{ra},{de},{r / 3600}))=1"))
def cfa(cat, R):   # VizieR mirror
    x = requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params={"-source": cat, "-c": f"{ra} {de}", "-c.rs": R, "-out.max": 5}, timeout=50); L = [l for l in x.text.splitlines() if l and l[0] != "#"]; x.raise_for_status(); return "none (server answered)" if len(L) < 4 else "\n".join(L)[:900]
for n, c, R in (("ROSAT 2RXS", "J/A+A/588/A103/cat2rxs", 60), ("4XMM-DR13", "IX/69", 15), ("Chandra CSC2", "IX/57", 10), ("Swift 2SXPS", "IX/58/2sxps", 15), ("NVSS", "VIII/65/nvss", 45), ("RACS-low", "J/other/PASA/38.58", 25), ("VLASS QL", "J/ApJS/255/30/comp", 10), ("TGSS", "J/A+A/598/A78/table3", 30), ("ATNF pulsars", "B/psr/psr", 1200), ("Fermi 4FGL", "J/ApJS/260/53", 900)): show(n, lambda: cfa(c, R))
N = "https://datalab.noirlab.edu/tap/sync"
show("NOIRLab Source Catalog DR2 epochs", lambda: tap(N, f"SELECT m.mjd,m.filter,m.mag_auto,m.magerr_auto,m.fwhm FROM nsc_dr2.meas AS m WHERE m.ra BETWEEN {ra - 3e-4} AND {ra + 3e-4} AND m.dec BETWEEN {de - 3e-4} AND {de + 3e-4}"))
show("NOIRLab archive images", lambda: str(requests.post("https://astroarchive.noirlab.edu/api/adv_search/find/?limit=50", json=dict(outfields=["instrument", "dateobs_center", "ifilter", "exposure"], search=[["ra_center", ra - .9, ra + .9], ["dec_center", de - .9, de + .9], ["obs_type", "object"]]), timeout=50).json())[:1500])
show("RACS and VLASS at CASDA", lambda: tap("https://casda.csiro.au/casda_vo_tools/tap/sync", f"SELECT TOP 5 source_name, ra_deg_cont, dec_deg_cont, flux_peak FROM casda.continuum_component WHERE 1=CONTAINS(POINT('ICRS',ra_deg_cont,dec_deg_cont),CIRCLE('ICRS',{ra},{de},{25 / 3600}))"))
