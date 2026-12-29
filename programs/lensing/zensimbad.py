"""SIMBAD within 5 arcsec of our stars and quasars (Harvard mirror first): identifiers, type, number of papers since 2015."""
import concurrent.futures as cf, urllib.parse, urllib.request, pandas as pd
o = pd.read_csv("data/lensing/zen/ours.csv", dtype={"name": str}); o = o[~o.name.str.contains("Q")].head(18)
def one(r):
    s = f'format object "%IDLIST(1) | %OTYPE | %BIBCODELIST(2015-2026;N)|%BIBCODELIST(2015-2026)"\nquery coo {r.ra} {r.dec} radius=5s frame=ICRS'
    for h in ("https://simbad.cfa.harvard.edu/simbad", "https://simbad.u-strasbg.fr/simbad"):
        try: return r.name, h[15:18], urllib.request.urlopen(h + "/sim-script?" + urllib.parse.urlencode({"script": s}), timeout=8).read().decode()[-420:].replace("\n", " ")
        except Exception as e: err = str(e)[:80]
    return r.name, "FAILED", err
class Row: pass
rows = []
for n, a, d in zip(o.name, o.ra, o.dec): r = Row(); r.name, r.ra, r.dec = n, a, d; rows.append(r)
with cf.ThreadPoolExecutor(8) as ex:
    for x in ex.map(one, rows): print(*x)
