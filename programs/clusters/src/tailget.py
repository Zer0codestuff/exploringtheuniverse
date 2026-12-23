"""Round 9: all DR4 stars with parallax > 1 mas, parallax/error > 8, G < 18 (whole gaia_source, needed columns only; positions later from ra, dec) -> data/clusters/r9/near/. Checkpoint per file. arg: size | get"""
import sys, os, re, time, numpy as np, pandas as pd
mode = sys.argv[1]; sys.argv = ["x", "none"]; sys.path[:0] = ["programs/clusters/src", "programs/dynamics", "."]
import ejbulk as E, requests, bulkrows as B, pyarrow.parquet as pq, pyarrow as pa
from concurrent.futures import ThreadPoolExecutor
P = B.GS; E.P = P; W = "source_id parallax parallax_error pmra pmdec phot_g_mean_mag bp_rp radial_velocity radial_velocity_error tentative_parallax_bias".split(); O = "data/clusters/r9/near/"; os.makedirs(O, exist_ok=True)
L = [(f, int(n)) for f, n in re.findall(r"(data/\S+?\.parquet)\s+(\d+)", requests.get(B.HOST + P + "_data_file_sizes.txt", timeout=60).text)]
def parts(m, i):
    N = m.schema.names; R = []
    for w in W: q = m.row_group(i).column(N.index(w)); a = min(x for x in (q.dictionary_page_offset, q.data_page_offset) if x); R.append([a, a + q.total_compressed_size])
    R.sort(); M = [R[0]]
    for a, b in R[1:]:
        if a - M[-1][1] < 65536: M[-1][1] = max(b, M[-1][1])
        else: M.append([a, b])
    return M
def one(a):
    f, n = a; o = O + os.path.basename(f)
    if os.path.exists(o): return 0, 0
    u, m, tail = E.meta(f, n); T = []; s = 0
    for i in range(m.num_row_groups):
        X = [(x, E.rng(u, x, y)) for x, y in parts(m, i)]; s += sum(len(b) for _, b in X)
        t = pq.ParquetFile(pa.PythonFile(E.Sparse(n, X + [(n - len(tail), tail)]), "r"), pre_buffer=False).read_row_group(i, columns=W).to_pandas(); t = t[(t.parallax > 1) & (t.parallax > 8 * t.parallax_error) & (t.phot_g_mean_mag < 18)]; T.append(t.astype({c: "float32" for c in W if c not in ("source_id", "pmra", "pmdec", "parallax")}))
    t = pd.concat(T); assert t.source_id.dtype == "int64"; t.to_parquet(o + ".tmp"); os.replace(o + ".tmp", o); return len(t), s
if mode == "size":
    f, n = L[len(L) // 2]; u, m, _ = E.meta(f, n); s = sum(b - a for i in range(m.num_row_groups) for a, b in parts(m, i)); print("files", len(L), "all GB", sum(n for _, n in L) / 1e9, "this file", n / 1e6, "MB, wanted", s / 1e6, "groups", m.num_row_groups, "rows", m.num_rows, "-> all wanted GB", s / n * sum(n for _, n in L) / 1e9); sys.exit()
t0 = time.time(); k = r = b = 0
with ThreadPoolExecutor(10) as ex:
    for x, y in ex.map(one, L):
        k += 1; r += x; b += y
        if k % 50 == 0: print(k, len(L), r, "%.1f GB %.0fs" % (b / 1e9, time.time() - t0), flush=True)
print("DONE", r, "%.0fs" % (time.time() - t0))
