"""2MASS photometry by position (IRSA TAP upload, epoch 2000 positions) for sample stars. tmass(df with source_id, ra, dec, pmra, pmdec) -> J H Ks"""
import requests, io, time, numpy as np, pandas as pd
from astropy.table import Table
def tmass(d, n=3000):
    R = []
    for i in range(0, len(d), n):
        q = d.iloc[i:i + n]; de = q.dec - 17.5 * q.pmdec / 3.6e6; ra = q.ra - 17.5 * q.pmra / 3.6e6 / np.cos(np.radians(q.dec)); T = Table(dict(k=np.arange(len(q)), ra=ra.values, dec=de.values)); f = io.BytesIO(); T.write(f, format="votable")
        for k in range(4):
            try:
                r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", UPLOAD="u,param:t", QUERY="select u.k, u.ra as ra0, u.dec as dec0, p.ra, p.dec, p.j_m, p.h_m, p.k_m, p.j_msigcom, p.h_msigcom, p.k_msigcom, p.ph_qual, p.cc_flg from fp_psc as p, TAP_UPLOAD.u as u where contains(point('ICRS',p.ra,p.dec),circle('ICRS',u.ra,u.dec,0.0008))=1"), files={"t": ("t.vot", f.getvalue())}, timeout=600); z = pd.read_csv(io.StringIO(r.text)); z["source_id"] = q.source_id.values[z.k.values]; break
            except Exception as e: err = repr(e)[:80] + r.text[:200]; time.sleep(5)
        else: print("failed", i, err); continue
        R.append(z)
    z = pd.concat(R); z["sep"] = np.hypot((z.ra - z.ra0) * np.cos(np.radians(z.dec)), z.dec - z.dec0) * 3600; return z.sort_values("sep").drop_duplicates("source_id")
