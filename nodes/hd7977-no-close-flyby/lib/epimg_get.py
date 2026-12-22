"""EPOCH_IMAGE download for a list of sources: along-scan collapsed AF profiles. Output data/dynamics/epimg/<id>.npz with one row per CCD window:
tid, fov, row, strip (1..9), gate, th [rad], x[18] sample positions [mas], y[18] raw counts summed across scan, v[18] variance, bg."""
import glob, io, os, sys, time, zipfile, numpy as np, pandas as pd, requests
from concurrent.futures import ThreadPoolExecutor
O = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../data/dynamics/epimg")); P = lambda s: (np.hstack([np.hstack(list(q)) if getattr(q, "dtype", None) == object else q for q in s]).astype(float) if s.dtype == object else s.astype(float)) if isinstance(s, np.ndarray) else np.array([np.nan if v.strip().lower() in ("nan", "null", "") else float(v) for v in str(s).strip("()[] ").split(",")])


def parse(d):
    R = []
    for r in d.itertuples():
        if r.g_class != 0: continue
        na, nc = P(r.n_samp_al).astype(int), P(r.n_samp_ac).astype(int); s, xa, sa, ha = P(r.af19_samples), P(r.sample_pos_al), P(r.sample_size_al), P(r.scan_pos_angle); g, bg = P(r.gates), P(r.background); xc, sc = P(r.sample_pos_ac), P(r.sample_size_ac)
        if len(na) != 10 or not (na[1:] == 18).all() or len(s) != (na[1:] * nc[1:]).sum(): continue
        o = np.r_[0, np.cumsum(na[1:] * nc[1:])]
        for k in range(1, 10):
            q = s[o[k - 1]:o[k]].reshape(18, nc[k])                      # across-scan index runs fastest
            if not np.isfinite(q).all() or not np.isfinite(xa[k] + sa[k] + bg[min(k, len(bg) - 1)]): continue
            R.append([r.transit_id, 1 + ((int(r.transit_id) >> 15) & 3), r.ccd_row, k, g[k], np.radians(ha[k]), xa[k], sa[k], xc[k], sc[k], bg[min(k, len(bg) - 1)] * nc[k], nc[k], *q.sum(1)])
    return R


def get(s):
    """One source through DataLink (slow service, no bulk index needed)."""
    if os.path.exists(f"{O}/{s}.npz"): return 1
    for a in range(5):
        try:
            z = zipfile.ZipFile(io.BytesIO(requests.post("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(s), RETRIEVAL_TYPE="EPOCH_IMAGE", DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600).content)); d = pd.read_csv(io.BytesIO(z.read(z.namelist()[0]))); R = parse(d)
            np.savez_compressed(f"{O}/{s}.npz", tid=np.array([r[0] for r in R], "int64"), m=np.array([r[1:] for r in R], "f8")); return 1
        except Exception as e: time.sleep(2 * 2 ** a); err = repr(e)[:100]
    raise IOError(err)


HOST = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/EpochImageGoldenSample/data/"; COLS = "source_id transit_id g_class ccd_row n_samp_al n_samp_ac af19_samples sample_pos_al sample_size_al scan_pos_angle gates background sample_pos_ac sample_size_ac".split()


def region(s):
    b = int(s) >> 55; return "%X%d%d" % (b // 16, b % 16 // 4, b % 4)


def findex(regs):
    """source_id range of every bulk file in the given level-2 regions, cached"""
    import re; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/../allsky"); import remote
    p = O + "/findex.csv"; d = pd.read_csv(p, dtype=dict(reg=str)) if os.path.exists(p) else pd.DataFrame(columns=["reg", "f", "lo", "hi"]); need = [r for r in regs if r not in set(d.reg)]
    if need:
        L = re.findall(r"data/(region=(\w+)/\S+?\.parquet)\s+(\d+)", requests.get(HOST[:-5] + "_data_file_sizes.txt", timeout=60).text); J = [(f, int(n), r[:3]) for f, r, n in L if r[:3] in need]
        def one(a): f, n, r = a; m = remote.footer(HOST + f, n)[1].metadata; c = [i for i in range(m.num_columns) if m.row_group(0).column(i).path_in_schema == "source_id"][0]; st = [m.row_group(g).column(c).statistics for g in range(m.num_row_groups)]; return r, f, min(x.min for x in st), max(x.max for x in st)
        with ThreadPoolExecutor(16) as ex: d = pd.concat([d, pd.DataFrame(list(ex.map(one, J)), columns=d.columns)], ignore_index=True)
        d.to_csv(p, index=False)
    return d


def _bulk(a):
    f, ids = a
    try: d = resbulk_sql(HOST + f, "select " + ",".join(COLS) + " from {t} where source_id in (" + ",".join(map(str, ids)) + ")")
    except Exception as e: print("ERR", f, str(e)[:120], flush=True); return 0
    n = 0
    for s, g in d.groupby("source_id"): R = parse(g); np.savez_compressed(f"{O}/part_{s}_{abs(hash(f)) % 10**8}.npz", tid=np.array([r[0] for r in R], "int64"), m=np.array([r[1:] for r in R], "f8")); n += 1
    return n


def resbulk_sql(u, q):
    import resbulk
    for k in range(5):
        try: c = resbulk.ctx(); n = "t%d" % abs(hash((u, k, time.time()))); c.register_parquet(n, u); d = c.sql(q.format(t=n)).to_pandas(); c.deregister_table(n); return d
        except Exception as e: err = e; time.sleep(2 * 2 ** k)
    raise err


def fetch(ids, nproc=4):
    """Bulk read of EPOCH_IMAGE for bright sources"""
    from concurrent.futures import ProcessPoolExecutor
    ids = [int(i) for i in ids if not os.path.exists(f"{O}/{int(i)}.npz")]; X = findex(sorted({region(i) for i in ids})); J = {}; t = time.time()
    for s in ids:
        for f in X.f[(X.lo.astype("int64") <= s) & (X.hi.astype("int64") >= s)]: J.setdefault(f, []).append(s)
    with ProcessPoolExecutor(nproc) as ex: n = sum(ex.map(_bulk, J.items()))
    P_ = {}
    for x in glob.glob(O + "/part_*.npz"): P_.setdefault(int(x.split("_")[-2]), []).append(x)
    for s, fs in P_.items():
        z = [np.load(x) for x in fs]; np.savez_compressed(f"{O}/{s}.npz", tid=np.concatenate([q["tid"] for q in z]), m=np.concatenate([q["m"] for q in z if len(q["m"])] or [np.zeros((0, 30))])); [os.remove(x) for x in fs]
    print(f"{len(ids)} asked, {len(P_)} written, {len(J)} files, {time.time()-t:.0f}s", flush=True)


if __name__ == "__main__":
    fetch([510911618569239040] + pd.read_csv(sys.argv[1]).source_id.tolist()[:int(sys.argv[2])], 4)
