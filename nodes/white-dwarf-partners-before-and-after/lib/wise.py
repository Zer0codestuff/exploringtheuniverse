"""AllWISE and 2MASS photometry by position (IRSA TAP upload). wise(df with source_id, ra, dec, pmra, pmdec) -> w1 w2 and flags; both(df) adds J H K"""
import requests, io, time, numpy as np, pandas as pd
from astropy.table import Table
import tmass
def wise(d, n=2000):
    R = []
    for i in range(0, len(d), n):
        q = d.iloc[i:i + n]; de = q.dec - 7. * q.pmdec.fillna(0) / 3.6e6; ra = q.ra - 7. * q.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(q.dec)); T = Table(dict(k=np.arange(len(q)), ra=ra.values, dec=de.values)); f = io.BytesIO(); T.write(f, format="votable")
        for k in range(5):
            try:
                r = requests.post("https://irsa.ipac.caltech.edu/TAP/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", UPLOAD="u,param:t", QUERY="select u.k, u.ra as ra0, u.dec as dec0, p.ra, p.dec, p.w1mpro, p.w2mpro, p.w1sigmpro, p.w2sigmpro, p.w1rchi2, p.w1sat, p.w2sat, p.cc_flags, p.ext_flg, p.ph_qual as wq, p.nb from allwise_p3as_psd as p, TAP_UPLOAD.u as u where contains(point('ICRS',p.ra,p.dec),circle('ICRS',u.ra,u.dec,0.0008))=1"), files={"t": ("t.vot", f.getvalue())}, timeout=600); z = pd.read_csv(io.StringIO(r.text)); z["source_id"] = q.source_id.values[z.k.values]; break
            except Exception as e: err = repr(e)[:80]; time.sleep(5)
        else: print("failed", i, err); continue
        R.append(z)
    z = pd.concat(R); z["wsep"] = np.hypot((z.ra - z.ra0) * np.cos(np.radians(z.dec)), z.dec - z.dec0) * 3600; return z.sort_values("wsep").drop_duplicates("source_id").drop(columns=["k", "ra", "dec", "ra0", "dec0"])
def both(d):
    t = tmass.tmass(d.assign(pmra=d.pmra.fillna(0), pmdec=d.pmdec.fillna(0))[["source_id", "ra", "dec", "pmra", "pmdec"]]).rename(columns=dict(ph_qual="tq", sep="tsep"))[["source_id", "j_m", "h_m", "k_m", "j_msigcom", "h_msigcom", "k_msigcom", "tq", "cc_flg", "tsep"]]; return t.merge(wise(d), on="source_id", how="outer")
