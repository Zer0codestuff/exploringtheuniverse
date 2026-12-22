"""Index of the bulk ResidualImage files and sparse reads by source_id. resbulk.py index -> data/dynamics/resimg_index.parquet (source_id, file). fetch(ids, nproc) fills the resimg cache."""
import os, sys, time, re, numpy as np, pandas as pd, requests
from concurrent.futures import ProcessPoolExecutor
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import resimg as R
HOST = "https://cdn.gea.esac.esa.int"; B = "/Gaia/gdr4/Source_environment/ResidualImage/"; IDX = R.ROOT + "/data/dynamics/resimg_index.parquet"; _c = None


def ctx():
    global _c
    if _c is None:
        from datafusion import SessionContext, SessionConfig
        from datafusion.object_store import Http
        p = "datafusion.execution.parquet."; _c = SessionContext(SessionConfig().set(p + "pushdown_filters", "true").set(p + "enable_page_index", "true").set("datafusion.execution.target_partitions", "1")); _c.register_object_store("https://", Http(HOST), "cdn.gea.esac.esa.int")
    return _c


def files(): t = requests.get(HOST + B + "_data_file_sizes.txt", timeout=60).text; return sorted(set(re.findall(r"data/region=\S+?\.parquet", t)))


def sql(f, q):
    for k in range(6):
        try:
            c = ctx(); n = "t" + str(abs(hash((f, k, time.time())))); c.register_parquet(n, HOST + B + f); d = c.sql(q.format(t=n)).to_arrow_table(); c.deregister_table(n); return d
        except Exception as e: err = str(e)[:200]; time.sleep(2 * 2 ** k)
    raise IOError(f + " " + err)


def _ids(f): d = sql(f, "select source_id from {t}").to_pandas(); d["file"] = f; return d


def _rows(a):
    f, ids = a; d = sql(f, "select source_id,flux_map,flux_error_map,n_obs_map,segregation_mask from {t} where source_id in (" + ",".join(map(str, ids)) + ")"); s = d["source_id"].to_numpy()
    g = lambda c: d[c].combine_chunks().flatten().flatten().to_numpy(zero_copy_only=False).reshape(len(s), 102, 102)
    F, E, N, M = (g(c) for c in ("flux_map", "flux_error_map", "n_obs_map", "segregation_mask"))
    for i, x in enumerate(s): np.savez_compressed(f"{R.OUT}/{x}.npz", f=F[i].astype("f4"), e=E[i].astype("f4"), n=N[i].astype("i2"), m=M[i].astype("u1"))
    return len(s)


def fetch(ids, nproc=4):
    ids = np.unique(np.asarray(ids, "int64")); have = {int(x[:-4]) for x in os.listdir(R.OUT) if x.endswith(".npz")}; x = pd.read_parquet(IDX, filters=[("source_id", "in", [i for i in ids.tolist() if i not in have])]); t = time.time()
    with ProcessPoolExecutor(nproc) as ex: n = sum(ex.map(_rows, [(f, g.source_id.tolist()) for f, g in x.groupby("file")]))
    print(f"{len(ids)} asked, {len(have & set(ids.tolist()))} cached, {len(x)} in bulk files, {n} written, {time.time()-t:.0f}s", flush=True)


if __name__ == "__main__":
    F = files(); os.makedirs(R.OUT, exist_ok=True); print(len(F), "files", flush=True)
    with ProcessPoolExecutor(2) as ex: d = pd.concat(ex.map(_ids, F), ignore_index=True)
    d.to_parquet(IDX); print(len(d), "images", d.source_id.duplicated().sum(), "duplicates")
