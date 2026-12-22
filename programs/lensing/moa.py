"""MOA alert positions 2013 to 2020 from archived copies of the alert pages (web.archive.org; the MOA servers do not answer) -> data/lensing/moa.csv; nearest event to the seven published stars; SIMBAD names through the CDS name resolver."""
import requests, re, time, numpy as np, pandas as pd, sys
sys.path.insert(0, "programs/lensing"); from names import POS
rows = []
for y in range(2013, 2022):
    for u in (f"https://web.archive.org/web/{y+1}1201/https://www.massey.ac.nz/~iabond/moa/alert{y}/alert.php", f"https://web.archive.org/web/{y+2}/http://www.massey.ac.nz/~iabond/moa/alert{y}/alert.php", f"https://web.archive.org/web/{y+1}/https://www.massey.ac.nz/~iabond/moa/alert{y}/alert.html"):
        try: t = requests.get(u, timeout=90).text
        except requests.RequestException: continue
        t = re.sub(r"\s+", " ", re.sub("<[^>]+>", " ", t)); m = re.findall(rf"({y}-BLG-\d+[a-z]*)\D{{0,20}}?\s+(\d\d):(\d\d):(\d\d\.\d+)\s+(-?\d\d):(\d\d):(\d\d\.\d+)\s+(\S+)?\s*(\S+)?\s*(\S+)?", t); time.sleep(3)
        if len(m) > 50: break
    print(y, len(m), u if len(m) else "none", t[:0]); rows += [dict(ev="MOA-" + a, ra=15 * (int(b) + int(c) / 60 + float(d) / 3600), dec=-(abs(int(e)) + int(f) / 60 + float(g) / 3600), x1=h, x2=i, x3=j) for a, b, c, d, e, f, g, h, i, j in m]
d = pd.DataFrame(rows).drop_duplicates("ev"); d.to_csv("data/lensing/moa.csv", index=False); print(len(d), d.head(3).to_string())
for s, (ra, de) in POS.items(): r = 3600 * np.hypot((d.ra - ra) * np.cos(np.radians(de)), d.dec - de); print(s, "nearest MOA event", d.ev[r.idxmin()], "%.0f arcsec" % r.min())
for s in POS:
    for n in (f"Gaia DR3 {s}", f"Gaia DR2 {s}"): t = requests.get("http://cdsweb.u-strasbg.fr/cgi-bin/nph-sesame/-oI/S?" + n.replace(" ", "%20"), timeout=60).text; print(n, "|", " ".join(x for x in t.split("\n") if x[:2] in ("%I", "%C", "%J", "#!"))[:300])
