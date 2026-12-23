"""Round 8, goal 2: 2MASS for the members with orbits and a comparison sample of single members of the same clusters (IRSA TAP, positions moved to 2000 only)."""
import io, sys, time, requests, numpy as np, pandas as pd
R = "data/clusters/r8/"; x = pd.read_parquet(R + "wdcand.parquet"); m = pd.read_parquet(R + "wdmem.parquet"); rng = np.random.default_rng(4)
# positions of the comparison stars come from the velocity catalogue on disk
import glob, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
s = m[m.ID.isin(x.ID) & ~m.source_id.isin(x.source_id) & (m.Gm < 15.5)]; ids = np.sort(s.source_id.values)
def f(p): t = pq.read_table(p, columns=["source_id", "ra", "dec", "pmra", "pmdec"]).to_pandas(); j = np.clip(np.searchsorted(ids, t.source_id.values), 0, len(ids) - 1); return t[ids[j] == t.source_id.values]
with ThreadPoolExecutor(3) as e: g = pd.concat(e.map(f, sorted(glob.glob(R[:-3] + "r7/rv/*.parquet"))))
u = pd.concat([x[["source_id", "ra", "dec", "pmra", "pmdec"]], g]).drop_duplicates("source_id"); print("to match", len(u), flush=True); out = []
u["dec"] -= 17.5 * u.pmdec.fillna(0) / 3.6e6; u["ra"] -= 17.5 * u.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(u.dec)); u = u.sort_values("source_id")
q = "SELECT u.sid,u.ra AS r1,u.dec AS d1,p.ra,p.dec,p.j_m,p.k_m,p.k_msigcom,p.ph_qual FROM TAP_UPLOAD.u AS u, fp_psc AS p WHERE CONTAINS(POINT('ICRS',p.ra,p.dec),CIRCLE('ICRS',u.ra,u.dec,0.0004))=1"
def go(i):
    b = pd.DataFrame(dict(sid=np.arange(i, min(i + 5000, len(u))), ra=u.ra.values[i:i + 5000], dec=u.dec.values[i:i + 5000]))
    for k in range(6):
        try:
            r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", data={"QUERY": q, "FORMAT": "csv", "UPLOAD": "u,param:u"}, files={"u": ("u.csv", b.to_csv(index=False))}, timeout=280)
            if r.status_code == 200 and r.text.startswith("sid"): t = pd.read_csv(io.StringIO(r.text)); print(i, len(t), flush=True); return t
            print("ERR", i, r.status_code, r.text[:200], flush=True)
        except Exception as e: print("ERR", i, repr(e)[:150], flush=True)
        time.sleep(5 * 2**k)
    raise IOError(i)
with ThreadPoolExecutor(4) as e: out = list(e.map(go, range(0, len(u), 5000)))
t = pd.concat(out); t["source_id"] = u.source_id.values[t.sid.values]; t["angDist"] = np.hypot((t.ra - t.r1) * np.cos(np.radians(t.d1)), t.dec - t.d1) * 3600; t.sort_values("angDist").drop_duplicates("source_id").to_parquet(R + "wdtmass.parquet"); print("DONE", len(t), "stars", t.source_id.nunique())
