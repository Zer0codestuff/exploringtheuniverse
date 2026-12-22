"""Channel O: OGLE-IV EWS events (dense light curve, annual parallax) + Gaia DR4 epoch astrometry (theta_E) -> lens masses.
ogle.py match  -> data/ogle/match.parquet (Gaia sources within 1 arcsec of events with tE > 30 d, baseline I < 18.5)"""
import sys, os, io, numpy as np, pandas as pd, requests
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
from gdr4 import tap
def bulk_cone(ra, de, rad=1.2, nproc=2):
    """Gaia rows within rad arcsec of each position, by source_id (HEALPix level 12) ranges on the bulk GaiaSource files. Returns a DataFrame with column j = input index."""
    import healpy as hp, glob, pyarrow.parquet as pq, concurrent.futures as cf
    ix = R + "/data/allsky/gs_index.parquet"
    if not os.path.exists(ix):
        L = []
        for f in glob.glob(R + "/data/allsky/cat/gs/*.parquet"):
            x = pq.read_table(f, columns=["source_id"])["source_id"].to_numpy()
            if len(x): L.append((os.path.basename(f)[:-8], x.min(), x.max()))
        pd.DataFrame(L, columns=["nm", "lo", "hi"]).sort_values("lo").to_parquet(ix)
    x = pd.read_parquet(ix); k = pd.read_parquet(R + "/data/allsky/files_gs.parquet"); key = {os.path.basename(q)[:-8]: q for q in k.key}; key = {q: v for q, v in key.items()} | {q.split("_", 1)[1]: v for q, v in key.items()}; x["key"] = x.nm.map(key); lo = x.lo.values; J = {}
    for j, (a, b) in enumerate(zip(ra, de)):
        v = hp.ang2vec(a, b, lonlat=True)
        for p in hp.query_disc(4096, v, np.radians(rad / 3600), inclusive=True, fact=16, nest=True):
            s0 = int(p) << 35; s1 = (int(p) + 1) << 35; i0 = max(np.searchsorted(lo, s0, "right") - 1, 0); i1 = np.searchsorted(lo, s1, "right")
            for i in range(max(i0 - 1, 0), min(i1 + 1, len(x))): J.setdefault(x.key.values[i], set()).add((s0, s1))
    print(len(ra), "positions", len(J), "files", flush=True); L = []
    with cf.ProcessPoolExecutor(nproc) as ex:
        for q, z in enumerate(ex.map(_cone, J.items())):
            L.append(z)
            if q % 50 == 0: print(q, len(J), flush=True)
    g = pd.concat(L).drop_duplicates("source_id"); g = g[g.ra.notna()]; from scipy.spatial import cKDTree
    V = lambda a, b: np.c_[np.cos(np.radians(b)) * np.cos(np.radians(a)), np.cos(np.radians(b)) * np.sin(np.radians(a)), np.sin(np.radians(b))]
    T = cKDTree(V(g.ra.values, g.dec.values)); P = V(np.asarray(ra), np.asarray(de)); o = []
    for j, q in enumerate(T.query_ball_point(P, np.radians(rad / 3600))):
        if q: o.append(g.iloc[q].assign(j=j, sep=np.degrees(np.linalg.norm(T.data[q] - P[j], axis=1)) * 3600))
    return pd.concat(o, ignore_index=True)
def _cone(a):
    import remote, time
    from datafusion import SessionContext, SessionConfig
    from datafusion.object_store import Http
    key, S = a
    for k in range(5):
        try:
            q = "datafusion.execution.parquet."; c = SessionContext(SessionConfig().set(q + "pushdown_filters", "true").set(q + "enable_page_index", "true").set("datafusion.execution.target_partitions", "1"))
            c.register_object_store("https://", Http("https://cdn.gea.esac.esa.int"), "cdn.gea.esac.esa.int"); c.register_parquet("t", remote.CDN + key)
            w = " or ".join(f"(source_id >= {u} and source_id < {v})" for u, v in sorted(S)); return c.sql(f"select source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_error, pmra, pmdec, ruwe, ipd_frac_multi_peak from t where {w}").to_pandas()
        except Exception as e: err = repr(e); time.sleep(2 * 2 ** k)
    print("FAILED", key, err[:200], flush=True); return pd.DataFrame()
def match():
    d = pd.read_parquet(R + "/data/ogle/ews.parquet"); d = d[(d.tE > 30) & (d.tE < 3000) & (d.Ibl < 18.5) & (d.t > -4.5) & (d.t < 4) & (d.A > 1.02)].reset_index(drop=True); print(len(d), "events")
    g = bulk_cone(d.rad.values, d.ded.values); m = g.merge(d, left_on="j", right_index=True, suffixes=("", "_o")); m.to_parquet(R + "/data/ogle/match.parquet"); print(m.ev.nunique(), "matched", len(m))
def phot():
    """OGLE-IV I-band light curves (one request at a time), data/ogle/lc/<event>.dat, strongest events first."""
    import time; os.makedirs(R + "/data/ogle/lc", exist_ok=True); m = pd.read_parquet(R + "/data/ogle/targets.parquet"); ev = list(dict.fromkeys(m.ev)); s = requests.Session(); lk = R + "/data/ogle/phot.lock"; open(lk, "w").close()
    for k, e in enumerate(ev):
        f = f"{R}/data/ogle/lc/{e}.dat"
        if os.path.exists(f): continue
        y, r, n = e.split("-"); u = f"https://www.astrouw.edu.pl/ogle/ogle4/ews/{y}/{r.lower()}-{n}/phot.dat"
        for a in range(4):
            try: x = s.get(u, timeout=40); break
            except requests.RequestException: time.sleep(5 * 2 ** a); x = None
        if x is not None and x.status_code == 200: open(f, "wb").write(x.content)
        if k % 100 == 0: print(time.strftime("%T"), k, len(ev), e, None if x is None else x.status_code, flush=True)
    os.remove(lk); print("phot done", flush=True)
if __name__ == "__main__": globals()[sys.argv[1]]()
