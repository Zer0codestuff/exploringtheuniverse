"""Radio images at a position: VLASS quick look (CADC) and LoTSS DR2 cutout; peak and noise. usage: radiocut.py <ra> <dec> <tmpdir>"""
import sys, io, requests, numpy as np; from astropy.io import fits; from astropy.wcs import WCS
ra, de, T = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
def look(b, n):
    h = [x for x in fits.open(io.BytesIO(b)) if x.data is not None][0]; d = np.squeeze(h.data) * 1e3; w = WCS(h.header).celestial; x, y = w.all_world2pix(ra, de, 0); X, Y = int(round(float(x))), int(round(float(y))); s = d[max(0, Y - 40):Y + 41, max(0, X - 40):X + 41]; r = 1.4826 * np.nanmedian(abs(s - np.nanmedian(s))); print(n, "peak within 2 pixels", round(float(np.nanmax(d[Y - 2:Y + 3, X - 2:X + 3])), 3), "value", round(float(d[Y, X]), 3), "noise", round(float(r), 3), "mJy per beam", h.header.get("DATE-OBS"))
try:
    q = f"SELECT publisherID, productID FROM caom2.Plane AS p JOIN caom2.Observation AS o ON p.obsID=o.obsID WHERE o.collection='VLASS' AND CONTAINS(POINT('ICRS',{ra},{de}),p.position_bounds)=1"
    t = requests.get("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync", params=dict(LANG="ADQL", QUERY=q, FORMAT="csv"), timeout=100).text; L = [l.split(",")[0] for l in t.splitlines()[1:]]; print("VLASS planes", len(L))
    for p in [x for x in L if "quicklook" in x or "/se" not in x.lower()][:6]:
        try:
            v = requests.get("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/datalink", params=dict(ID=p), timeout=100).text; import re; U = re.findall(r"(?:nrao|cadc):VLASS/[^<\"&]*?(?:tt0|I\.iter1\.image\.pbcor\.tt0)\.subim\.fits", v)
            for u in sorted(set(U))[:1]: r = requests.get("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync", params=dict(ID=u, CIRCLE=f"{ra} {de} 0.03"), timeout=200); print(u.split("/")[-1][:60], r.status_code, len(r.content)); look(r.content, "VLASS")
        except Exception as e: print("x", str(e)[:100])
except Exception as e: print("VLASS", str(e)[:100])
for u in (f"https://lofar-surveys.org/dr3-cutout.fits?pos={ra}+{de}&size=3", f"https://lofar-surveys.org/dr2-cutout.fits?pos={ra},{de}&size=3"):
    try: r = requests.get(u, timeout=100); print(u[:50], r.status_code, len(r.content)); look(r.content, "LoTSS"); break
    except Exception as e: print("LoTSS", str(e)[:100])
