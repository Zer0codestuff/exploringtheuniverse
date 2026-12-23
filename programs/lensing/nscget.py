"""Single-exposure measurements of NSC DR2 (Data Lab TAP) around quasars. usage: nscget.py <csv source_id,name,ra,dec> [box half size, deg] -> data/lensing/qso/nsc/<source_id>.parquet"""
import sys, io, os, time, requests, numpy as np, pandas as pd; from concurrent.futures import ThreadPoolExecutor
D = "data/lensing/qso/nsc/"; os.makedirs(D, exist_ok=True); H = float(sys.argv[2]) if len(sys.argv) > 2 else .06
def q(s, t=170):
    e = ""
    for k in range(6):
        try:
            r = requests.get("https://datalab.noirlab.edu/tap/sync", params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=s), timeout=t)
            if r.ok and not r.text.lstrip().startswith("<"): return pd.read_csv(io.StringIO(r.text), dtype=dict(objectid=str, exposure=str))
            e = r.text[-220:]
        except Exception as x: e = str(x)[:100]
        time.sleep(10 * (k + 1))
    raise RuntimeError(e)
def one(s):
    f = f"{D}{s.source_id}.parquet"
    if os.path.exists(f): return
    try:
        t = time.time(); c = np.cos(np.radians(s.dec)); o = q(f"select id, ra, dec, pmra, pmdec, gmag, rmag, imag, zmag, class_star, ndet from nsc_dr2.object where ra > {s.ra-H/c} and ra < {s.ra+H/c} and dec > {s.dec-H} and dec < {s.dec+H} and ndet > 5 and rmag < 21"); L = list(o.id); R = []
        for i in range(0, len(L), 40): R.append(q("select objectid, exposure, ccdnum, filter, mjd, ra, dec, mag_auto, magerr_auto, fwhm, flags from nsc_dr2.meas where objectid in (" + ",".join(f"'{x}'" for x in L[i:i + 40]) + ")"))
        m = pd.concat(R).merge(o.rename(columns=dict(id="objectid", ra="ora", dec="odec")), on="objectid"); m.to_parquet(f); print(s.name_, len(o), len(m), round(time.time() - t), flush=True)
    except Exception as x: print(s.name_, "FAILED", str(x)[:200].replace("\n", " "), flush=True)
if __name__ == "__main__":
    with ThreadPoolExecutor(2) as p: list(p.map(one, pd.read_csv(sys.argv[1]).rename(columns={"name": "name_"}).itertuples()))
