"""SIMBAD, VSX and MOA lookups for the seven published positions (coordinator item 3c). -> data/lensing/names.csv"""
import requests, time, re, numpy as np, pandas as pd
POS = {1823388856154896768: (299.654683, 20.551126), 5913863963069914368: (259.295355, -61.303248), 4048964900863796992: (273.017395, -31.530315), 1784457073519965824: (322.632070, 17.535104), 1995583578305878528: (348.655194, 53.762422), 2934883545734923392: (108.678183, -16.977664), 6054502667204629760: (184.5621, -62.377863)}
def get(u, **k):
    for i in range(3):
        try:
            r = requests.get(u, timeout=60, **k)
            if r.ok: return r
            e = r.status_code
        except requests.RequestException as x: e = type(x).__name__
        time.sleep(5)
    return e
if __name__ != "__main__": h = None
for h in () if __name__ != "__main__" else ("https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.u-strasbg.fr/simbad/sim-tap/sync", "http://simbad.u-strasbg.fr/simbad/sim-tap/sync", "https://simbad.cds.unistra.fr/simbad/tap/sync", "http://simbad.cds.unistra.fr/simbad/sim-tap/sync"):
    r = get(h, params=dict(request="doQuery", lang="adql", format="csv", query="SELECT TOP 1 main_id FROM basic")); print(h, r if not hasattr(r, "text") else r.text[:80]); 
    if hasattr(r, "text") and "main_id" in r.text: S = h; break
else: S = None
out = []
for s, (ra, de) in POS.items() if __name__ == "__main__" else ():
    v = get("https://vsx.aavso.org/index.php", params=dict(view="api.list", ra=ra, dec=de, radius=.02, format="json")); o = v.json().get("VSXObjects") if hasattr(v, "json") else None; L = (o or {}).get("VSXObject", []) if isinstance(o, dict) else []; near = [(x["Name"], x.get("VariabilityType"), x.get("Period"), round(3600 * np.hypot((float(x["RA2000"]) - ra) * np.cos(np.radians(de)), float(x["Declination2000"]) - de), 1)) for x in L]
    b = None
    if S:
        q = get(S, params=dict(request="doQuery", lang="adql", format="csv", query=f"SELECT main_id, otype, nbref, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{de}))*3600 AS sep FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},0.006))")); b = q.text.replace("\n", " ; ") if hasattr(q, "text") else q
    print(s, "| VSX", near, "| SIMBAD", b); out.append(dict(source_id=s, vsx=str(near), simbad=str(b)))
if __name__ == "__main__": pd.DataFrame(out).to_csv("data/lensing/names.csv", index=False)
