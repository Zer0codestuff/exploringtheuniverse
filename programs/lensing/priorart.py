"""Everything known at the position of the unlisted events: SIMBAD, VizieR (all microlensing and variable star tables within 3 arcsec), ZTF alert lists. Reads only."""
import requests, re, time
P = {"1823388856154896768": (299.654683, 20.551126), "5913863963069914368": (259.295355, -61.303248), "4048964900863796992": (273.017395, -31.530315), "1784457073519965824": (322.632070, 17.535104), "1995583578305878528": (348.655194, 53.762422), "2934883545734923392": (108.678183, -16.977664), "6054502667204629760": (184.562100, -62.377863)}
for s, (a, d) in P.items():
    print("==", s)
    for u in ("https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.harvard.edu/simbad/sim-tap/sync"):
        try:
            r = requests.get(u, params=dict(request="doQuery", lang="adql", format="tsv", query=f"SELECT main_id,otype_txt,nbref FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a},{d},0.0011))=1"), timeout=40)
            if r.ok: print("  SIMBAD", " | ".join(r.text.split("\n")[1:4])); break
        except Exception as e: print("  simbad", type(e).__name__)
    for base in ("https://vizier.cds.unistra.fr/viz-bin/votable", "https://vizier.cfa.harvard.edu/viz-bin/votable"):
        try:
            r = requests.get(base, params={"-source": "B/vsx/vsx,J/ApJ/959/67,J/ApJ/927/150,J/ApJ/938/5,J/AcA/65/1,J/ApJS/244/29,J/ApJS/255/35,J/AcA/69/321,J/AcA/70/61,J/A+A/674/A23,J/AJ/156/241,J/MNRAS/477/3145,II/366,J/A+A/648/A44", "-c": f"{a} {d:+}", "-c.rs": 3, "-out.max": 5}, timeout=60)
            if r.ok: print("  VizieR", re.findall(r'<RESOURCE ID="\w+" name="([^"]+)"', r.text), [re.sub("<[^>]+>", " ", x)[:200] for x in re.findall(r"<TR>(.*?)</TR>", r.text, re.S)][:4]); break
        except Exception as e: print("  vizier", type(e).__name__)
    time.sleep(1)
