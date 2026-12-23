"""Round 8: G of the stars with an orbit that have no velocity: two columns of the whole gaia_source, kept only for the wanted stars; checkpoint per file."""
import sys, os, re, time, glob, numpy as np, pandas as pd
sys.argv = ["x", "none"]; sys.path[:0] = ["programs/clusters/src", "programs/dynamics", "."]
import ejbulk as E, requests, bulkrows as B, pyarrow.parquet as pq, pyarrow as pa
from concurrent.futures import ThreadPoolExecutor
P = B.GS; E.P = P; W = ["source_id", "phot_g_mean_mag"]; ids = np.sort(pd.read_parquet("data/clusters/r8/orb.parquet", columns=["source_id"]).source_id.values); O = "data/clusters/r8/gs2/"; os.makedirs(O, exist_ok=True)
L = [(f, int(n)) for f, n in re.findall(r"(data/\S+?\.parquet)\s+(\d+)", requests.get(B.HOST + P + "_data_file_sizes.txt", timeout=60).text)]; print("files", len(L), flush=True)
def one(a):
    f, n = a; o = O + os.path.basename(f)
    if os.path.exists(o): return 0
    u, m, tail = E.meta(f, n); N = m.schema.names; j = [N.index(w) for w in W]; G = []; X = []
    for i in range(m.num_row_groups):
        s = m.row_group(i).column(j[0]).statistics
        if s is None or np.searchsorted(ids, s.max, "right") > np.searchsorted(ids, s.min, "left"):
            G.append(i)
            for c in j: q = m.row_group(i).column(c); a0 = min(x for x in (q.dictionary_page_offset, q.data_page_offset) if x); X.append((a0, E.rng(u, a0, a0 + q.total_compressed_size)))
    if not G: t = pd.DataFrame({w: [] for w in W})
    else:
        t = pq.ParquetFile(pa.PythonFile(E.Sparse(n, X + [(n - len(tail), tail)]), "r"), pre_buffer=False).read_row_groups(G, columns=W).to_pandas(); k = np.clip(np.searchsorted(ids, t.source_id.values), 0, len(ids) - 1); t = t[ids[k] == t.source_id.values]
    t.to_parquet(o); return len(t)
t0 = time.time(); k = s = 0
with ThreadPoolExecutor(10) as ex:
    for r in ex.map(one, L):
        k += 1; s += r
        if k % 200 == 0: print(k, s, "%.0fs" % (time.time() - t0), flush=True)
g = pd.concat([pd.read_parquet(x) for x in glob.glob(O + "*.parquet")]).drop_duplicates("source_id"); print("DONE", len(g), "of", len(ids), "%.0fs" % (time.time() - t0)); g.astype({"source_id": "int64"}).to_parquet("data/clusters/r8/gmag/all.parquet")
