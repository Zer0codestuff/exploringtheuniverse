"""Sparse rows by source_id from any bulk product: rows(prefix, ids, cols, nproc). File ranges come from parquet footers, cached in data/dynamics/bulkidx/."""
import os, sys, time, re, hashlib, numpy as np, pandas as pd, requests, pyarrow.parquet as pq, io, struct
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")); HOST = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"; I = ROOT + "/data/dynamics/bulkidx/"; _c = None


def _foot(a):
    p, f, n = a
    for k in range(6):
        try:
            u = HOST + p + f; b = requests.get(u, headers={"Range": f"bytes={max(n-262144,0)}-{n-1}"}, timeout=60).content; L = struct.unpack("<I", b[-8:-4])[0] + 8
            if L > len(b): b = requests.get(u, headers={"Range": f"bytes={n-L}-{n-1}"}, timeout=60).content
            m = pq.read_metadata(io.BytesIO(b)); j = m.schema.names.index("source_id"); s = [m.row_group(i).column(j).statistics for i in range(m.num_row_groups)]; return f, min(x.min for x in s), max(x.max for x in s), m.num_rows, m.schema.names if "001_001" in f and "_000_" in f else None
        except Exception as e: time.sleep(1.5 ** k); err = e
    raise IOError(f"{f} {err!r}")


def index(p):
    o = I + p.strip("/").replace("/", "_") + ".parquet"
    if os.path.exists(o): return pd.read_parquet(o)
    os.makedirs(I, exist_ok=True); L = re.findall(r"(data/\S+?\.parquet)\s+(\d+)", requests.get(HOST + p + "_data_file_sizes.txt", timeout=60).text)
    with ThreadPoolExecutor(24) as ex: R = list(ex.map(_foot, [(p, f, int(n)) for f, n in L]))
    d = pd.DataFrame([r[:4] for r in R], columns=["file", "lo", "hi", "n"]); c = [r[4] for r in R if r[4]]; open(o[:-8] + ".cols", "w").write("\n".join(c[0] if c else [])); d.to_parquet(o); return d


def _go(a):
    global _c
    p, f, w, cols = a
    for k in range(6):
        try:
            if _c is None:
                from datafusion import SessionContext, SessionConfig
                from datafusion.object_store import Http
                q = "datafusion.execution.parquet."; _c = SessionContext(SessionConfig().set(q + "pushdown_filters", "true").set(q + "enable_page_index", "true").set("datafusion.execution.target_partitions", "1")); _c.register_object_store("https://", Http("https://cdn.gea.esac.esa.int"), "cdn.gea.esac.esa.int")
            n = "t" + hashlib.md5(f"{f}{k}{time.time()}".encode()).hexdigest(); _c.register_parquet(n, HOST + p + f); d = _c.sql(f"select {','.join(cols)} from {n} where {w}").to_pandas(); _c.deregister_table(n); return d
        except Exception as e: err = str(e)[:300]; time.sleep(1.5 * 2 ** k)
    print("ERR", f, err, flush=True); return None


def rows(p, ids, cols, nproc=4):
    x = index(p); ids = np.unique(np.asarray(ids, "int64")); J = []
    for f, lo, hi in zip(x.file, x.lo, x.hi):
        s = ids[np.searchsorted(ids, lo):np.searchsorted(ids, hi, "right")]; J += [(p, f, "source_id in (" + ",".join(map(str, s[i:i + 400])) + ")", cols) for i in range(0, len(s), 400)]
    with ProcessPoolExecutor(nproc) as ex: R = [r for r in ex.map(_go, J) if r is not None and len(r)]
    return pd.concat(R, ignore_index=True)


def scan(p, where, cols, nproc=4):
    x = index(p)
    with ProcessPoolExecutor(nproc) as ex: R = [r for r in ex.map(_go, [(p, f, where, cols) for f in x.file]) if r is not None and len(r)]
    return pd.concat(R, ignore_index=True)


RVS, GS, GRV = "Spectroscopy/RvsEpochParametersSingle/", "GaiaSource/", "GaiaSourceWithRv/"
if __name__ == "__main__":
    for p in (RVS, GRV, GS): t = time.time(); d = index(p); print(p, len(d), d.n.sum(), "%.0fs" % (time.time() - t), flush=True)
