"""Which of our objects lie in Euclid DR1 (IRSA, MER catalogue wide and deep)? One cone of 5 arcsec per object. usage: euclidhit.py <csv source_id,ra,dec> <out.csv>"""
import sys, io, requests, pandas as pd, time; from concurrent.futures import ThreadPoolExecutor
L = pd.read_csv(sys.argv[1]).dropna(subset=["ra", "dec"]).drop_duplicates("source_id"); L = L[L.dec < 40] if len(sys.argv) > 3 else L
def one(a):
    r, tb = a
    for k in range(3):
        try:
            t = requests.get("https://irsa.ipac.caltech.edu/TAP/sync", params=dict(QUERY=f"SELECT object_id,ra,dec,flux_vis_psf,ellipticity,point_like_prob,tile_index FROM {tb} WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra:.6f},{r.dec:.6f},0.0014))=1", FORMAT="CSV"), timeout=60).text
            if t.lower().startswith("object_id"): return r.source_id, tb[-11:], pd.read_csv(io.StringIO(t)), True
        except Exception: pass
        time.sleep(3)
    return r.source_id, tb[-11:], pd.DataFrame(), False
J = [(r, t) for t in ("euclid_dr1_mer_catalogue_wide_survey", "euclid_dr1_mer_catalogue_deep_survey") for r in L.itertuples()]; O = []; bad = 0
with ThreadPoolExecutor(4) as p:
    for i, (s, tb, t, ok) in enumerate(p.map(one, J)):
        bad += not ok
        if len(t): O.append(t.assign(source_id=s, table=tb)); pd.concat(O).to_csv(sys.argv[2], index=False)
        if i % 50 == 0: print(i, len(J), "objects with a hit", len({x.source_id.iloc[0] for x in O}), "failed", bad, flush=True)
print("done", len({x.source_id.iloc[0] for x in O}), "failed", bad)
