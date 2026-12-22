"""EPOCH_IMAGE of the target and matched reference stars (same G, colour, field): win_get.py source_id nref. AF profiles collapsed across scan -> data/lensing/win/<id>.npz: tid, m = fov row strip th bg flux, x (18), y (18) in mas and counts."""
import sys, os, numpy as np, pandas as pd, requests, io, zipfile, time
from concurrent.futures import ThreadPoolExecutor
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]; O = R + "/data/lensing/win"; os.makedirs(O, exist_ok=True)
P = lambda s: np.array([np.nan if v.strip().lower() in ("nan", "null", "") else float(v) for v in str(s).strip("()[] ").split(",")])
def parse(d):
    M, X, Y, I = [], [], [], []
    for r in d.itertuples():
        na, nc = P(r.n_samp_al), P(r.n_samp_ac); s, xa, sa, ha, bg, g = P(r.af19_samples), P(r.sample_pos_al), P(r.sample_size_al), P(r.scan_pos_angle), P(r.background), P(r.gates); n = np.nan_to_num(na * nc)[1:].astype(int); o = np.r_[0, np.cumsum(n)]
        if len(s) != o[-1]: continue
        for k in range(1, 10):
            if na[k] != 18 or nc[k] < 1: continue
            q = s[o[k - 1]:o[k]].reshape(18, int(nc[k])).sum(1)
            if not np.isfinite(q).all(): continue
            I.append(r.transit_id); M.append([1 + ((int(r.transit_id) >> 15) & 3), r.ccd_row, k, np.radians(ha[k]), bg[k] * nc[k], g[k], nc[k]]); X.append(xa[k] + sa[k] * np.arange(18)); Y.append(q)
    return dict(tid=np.array(I, "int64"), m=np.array(M, float), x=np.array(X), y=np.array(Y))
def get(s):
    p = f"{O}/{s}.npz"
    if os.path.exists(p): return 1
    for a in range(5):
        try: z = zipfile.ZipFile(io.BytesIO(requests.post("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(s), RETRIEVAL_TYPE="EPOCH_IMAGE", DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600).content)); np.savez_compressed(p, **parse(pd.read_csv(io.BytesIO(z.read(z.namelist()[0]))))); return 1
        except Exception as e: err = repr(e)[:100]; time.sleep(3 * 2 ** a)
    print(s, err, flush=True); return 0
if __name__ == "__main__":
    from gdr4 import tap
    DG, DC = float(os.environ.get("DG", .35)), float(os.environ.get("DC", .12));     sid, n = int(sys.argv[1]), int(sys.argv[2]); q = tap.tap(f"select ra, dec, phot_g_mean_mag as gg, bp_rp as cc from gaiadr4.gaia_source where source_id={sid}").iloc[0]
    for rad in (.5, 1., 1.7, 2.5)[:int(os.environ.get("NRAD", 3))]:  # bright stars need a wider field
        d = tap.tap(f"select source_id, ra, dec, phot_g_mean_mag as gg, bp_rp as cc, ruwe, distance(point({q.ra},{q.dec}), point(ra,dec)) as rr from gaiadr4.gaia_source where contains(point(ra,dec), circle({q.ra},{q.dec},{rad}))=1 and phot_g_mean_mag between {q.gg-DG} and {q.gg+DG} and bp_rp between {q.cc-DC} and {q.cc+DC} and ruwe<1.1 and ipd_frac_multi_peak=0 and ipd_gof_harmonic_amplitude<0.03").sort_values("rr"); print(len(d), "reference candidates"); d = d[d.source_id != sid].head(n); d.to_csv(f"{O}/ref_{sid}.csv", index=False); t = time.time()
        if len(d) >= .6 * n: break
    with ThreadPoolExecutor(6) as ex: print(sum(ex.map(get, [sid] + d.source_id.tolist())), "fetched", f"{time.time()-t:.0f} s")
