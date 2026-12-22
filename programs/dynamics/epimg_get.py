"""EPOCH_IMAGE download for a list of sources: along-scan collapsed AF profiles. Output data/dynamics/epimg/<id>.npz with one row per CCD window:
tid, fov, row, strip (1..9), gate, th [rad], x[18] sample positions [mas], y[18] background-subtracted counts summed across scan, v[18] variance, bg."""
import io, os, sys, time, zipfile, numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
O = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../data/dynamics/epimg")); P = lambda s: np.array([np.nan if v.strip().lower() in ("nan", "null", "") else float(v) for v in str(s).strip("()[] ").split(",")])


def parse(d):
    R = []
    for r in d.itertuples():
        if r.g_class != 0: continue
        na, nc = P(r.n_samp_al).astype(int), P(r.n_samp_ac).astype(int); s, xa, sa, ha = P(r.af19_samples), P(r.sample_pos_al), P(r.sample_size_al), P(r.scan_pos_angle); g, bg = P(r.gates), P(r.background); xc, sc = P(r.sample_pos_ac), P(r.sample_size_ac)
        if len(s) != 18 * 12 * 9 or len(na) != 10 or not (na[1:] == 18).all() or not (nc[1:] == 12).all(): continue
        for k in range(1, 10):
            q = s[(k - 1) * 216:k * 216]
            if not np.isfinite(q).all() or not np.isfinite(xa[k] + sa[k] + bg[min(k, len(bg) - 1)]): continue
            R.append([r.transit_id, 1 + ((int(r.transit_id) >> 15) & 3), r.ccd_row, k, g[k], np.radians(ha[k]), xa[k], sa[k], xc[k], sc[k], bg[k], *q])
    return R


def get(s):
    if os.path.exists(f"{O}/{s}.npz"): return 1
    for a in range(5):
        try:
            z = zipfile.ZipFile(io.BytesIO(requests.post("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(s), RETRIEVAL_TYPE="EPOCH_IMAGE", DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600).content)); d = pd.read_csv(io.BytesIO(z.read(z.namelist()[0]))); R = parse(d)
            np.savez_compressed(f"{O}/{s}.npz", tid=np.array([r[0] for r in R], "int64"), m=np.array([r[1:] for r in R], "f8")); return 1
        except Exception as e: time.sleep(2 * 2 ** a); err = repr(e)[:100]
    print("fail", s, err); return 0


if __name__ == "__main__":
    ids = [510911618569239040] + pd.read_csv(sys.argv[1]).source_id.tolist()[:int(sys.argv[2])]; t = time.time()
    with ThreadPoolExecutor(4) as ex: print(sum(ex.map(get, ids)), "of", len(ids), "%.0fs" % (time.time() - t))
