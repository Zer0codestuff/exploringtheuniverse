"""Milliquas v8 objects with a published spectrum (types Q, A, B; R < 20) matched to every source of gaiadr4.all_source_astrometry within 2 arcsec (chunked TAP upload, public catalogue positions only)."""
import io, os, re, sys, time, requests, pandas as pd, numpy as np; from concurrent.futures import ThreadPoolExecutor
D = "data/lensing/qso/"; m = pd.read_parquet(D + "mq.parquet"); s = m[m.type.str[:1].isin(["Q", "A", "B"]) & (m.R < 20)]; os.makedirs(D + "match", exist_ok=True); N = 10000; B = "https://gea.esac.esa.int/tap-server/tap/async"
C = "source_id ra dec ruwe raw_g_mean_mag astrometric_excess_noise astrometric_chi2_al astrometric_n_good_obs_al astrometric_params astrometric_sigma5d_max parallax parallax_error pmra pmra_error pmdec pmdec_error ipd_frac_multi_peak ipd_frac_odd_win ipd_gof_harmonic_amplitude visibility_periods_used matched_transits in_gaia_source blended num_components sea_num_components scan_direction_strength_k2 duplicated_source".split()
Q = "select u.k, " + ", ".join("s." + c for c in C) + " from tap_upload.q as u join gaiadr4.all_source_astrometry as s on 1=contains(point(u.r,u.d),circle(s.ra,s.dec,0.00055556))"
def one(i):
    f = f"{D}match/{i}.parquet"
    if os.path.exists(f): return 0
    x = s.iloc[i * N:(i + 1) * N]; v = '<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE><FIELD name="k" datatype="long"/><FIELD name="r" datatype="double"/><FIELD name="d" datatype="double"/><DATA><TABLEDATA>' + "".join(f"<TR><TD>{k}</TD><TD>{a}</TD><TD>{b}</TD></TR>" for k, a, b in zip(x.index, x.ra, x.dec)) + "</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>"
    for a in range(5):
        try:
            r = requests.post(B, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", PHASE="RUN", MAXREC="3000000", QUERY=Q, UPLOAD="q,param:f1"), files=dict(f1=("f1.xml", v)), timeout=200, allow_redirects=False); u = r.headers["location"]
            while True:
                time.sleep(6); p = requests.get(u + "/phase", timeout=60).text.strip()
                if p in ("COMPLETED", "ERROR", "ABORTED"): break
            assert p == "COMPLETED", requests.get(u + "/error", timeout=60).text[-300:]
            d = pd.read_csv(io.BytesIO(requests.get(u + "/results/result", timeout=300).content), low_memory=False); d.to_parquet(f); return len(d)
        except Exception as e: print(i, a, str(e)[:200], flush=True); time.sleep(20)
if __name__ == "__main__":
    n = int(np.ceil(len(s) / N)); t = time.time()
    with ThreadPoolExecutor(4) as p:
        for i, k in enumerate(p.map(one, range(n))): print(i, k, round(time.time() - t), flush=True)
    d = pd.concat([pd.read_parquet(f"{D}match/{i}.parquet") for i in range(n)]); d.to_parquet(D + "match.parquet"); print(len(s), len(d), d.k.nunique())
