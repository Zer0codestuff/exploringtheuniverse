"""2MASS and AllWISE photometry by position from the public IRSA TAP service, moved to the epoch of each survey"""
import requests, io, time, numpy as np, pandas as pd
from astropy.table import Table
def query(d, table, cols, years, n=1000):
    R = []
    for i in range(0, len(d), n):
        q = d.iloc[i:i + n]; de = q.dec - years * q.pmdec.fillna(0) / 3.6e6; ra = q.ra - years * q.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(q.dec)); f = io.BytesIO(); Table(dict(k=np.arange(len(q)), ra=ra.values, dec=de.values)).write(f, format="votable")
        for k in range(6):
            try: r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", UPLOAD="u,param:t", QUERY=f"select u.k, u.ra as ra0, u.dec as dec0, p.ra, p.dec, {cols} from {table} as p, TAP_UPLOAD.u as u where contains(point('ICRS',p.ra,p.dec),circle('ICRS',u.ra,u.dec,0.0008))=1"), files={"t": ("t.vot", f.getvalue())}, timeout=600); z = pd.read_csv(io.StringIO(r.text)); z["source_id"] = q.source_id.values[z.k.values]; R.append(z); break
            except Exception as e: time.sleep(10 * (k + 1))
        else: raise RuntimeError("IRSA does not answer")
    z = pd.concat(R); z["sep"] = np.hypot((z.ra - z.ra0) * np.cos(np.radians(z.dec)), z.dec - z.dec0) * 3600; return z.sort_values("sep").drop_duplicates("source_id").set_index("source_id")
def both(d): return query(d, "fp_psc", "p.j_m, p.h_m, p.k_m, p.ph_qual, p.cc_flg", 17.5).join(query(d, "allwise_p3as_psd", "p.w1mpro, p.w2mpro", 7.), rsuffix="_w", how="outer")
