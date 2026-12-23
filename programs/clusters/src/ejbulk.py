"""Round 7: needed columns of the whole DR4 velocity catalogue -> data/clusters/r7/rv/<n>.parquet (checkpoint per file). arg: size | get"""
import sys, os, io, re, struct, time, numpy as np, pandas as pd, requests, pyarrow.parquet as pq, pyarrow as pa
from concurrent.futures import ThreadPoolExecutor
sys.path[:0] = ["programs/dynamics", "."]; import bulkrows as B, dcnss
W = "source_id ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error phot_g_mean_mag bp_rp ruwe nu_eff_used_in_astrometry radial_velocity radial_velocity_error tentative_parallax_bias".split()
P = B.GRV if hasattr(B, "GRV") else "GaiaSourceWithRv/"; O = "data/clusters/r7/rv/"; os.makedirs(O, exist_ok=True)
L = [(f, int(n)) for f, n in re.findall(r"(data/\S+?\.parquet)\s+(\d+)", requests.get(B.HOST + P + "_data_file_sizes.txt", timeout=60).text)]
def rng(u, a, b):
    for k in range(7):
        try:
            r = requests.get(u, headers={"Range": f"bytes={a}-{b-1}"}, timeout=90)
            if r.status_code == 206 and len(r.content) == b - a: return r.content
        except Exception: pass
        time.sleep(1.5 ** k)
    raise IOError(u)
def meta(f, n):
    u = B.HOST + P + f; b = rng(u, max(n - 524288, 0), n); l = struct.unpack("<I", b[-8:-4])[0] + 8; b = b if l <= len(b) else rng(u, n - l, n); return u, pq.read_metadata(io.BytesIO(b)), b
class Sparse(io.RawIOBase):
    """a file of which only some byte ranges were fetched"""
    def __init__(s, n, parts): s.n, s.p, s.o = n, sorted(parts), 0
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.o
    def seek(s, o, w=0): s.o = o if w == 0 else (s.o + o if w == 1 else s.n + o); return s.o
    def read(s, k=-1):
        k = s.n - s.o if k is None or k < 0 else k
        for a, b in s.p:
            if a <= s.o and s.o + k <= a + len(b): r = b[s.o - a:s.o - a + k]; s.o += k; return r
        raise IOError(f"range {s.o}+{k} not fetched")
    def readinto(s, b): r = s.read(len(b)); b[:len(r)] = r; return len(r)
def one(a):
    f, n = a; o = O + os.path.basename(f)
    if os.path.exists(o): return 0
    u, m, tail = meta(f, n); N = m.schema.names; j = [N.index(w) for w in W]; R = []
    for i in range(m.num_row_groups):
        for c in j: q = m.row_group(i).column(c); a0 = min(x for x in (q.dictionary_page_offset, q.data_page_offset) if x); R.append((a0, a0 + q.total_compressed_size))
    R.sort(); M = [list(R[0])]
    for a0, b0 in R[1:]:
        if a0 - M[-1][1] < 65536: M[-1][1] = max(b0, M[-1][1])
        else: M.append([a0, b0])
    parts = [(a0, rng(u, a0, b0)) for a0, b0 in M] + [(n - len(tail), tail)]; t = pq.ParquetFile(pa.PythonFile(Sparse(n, parts), "r"), pre_buffer=False).read(columns=W); assert t.num_rows == m.num_rows; pq.write_table(t, o + ".tmp", compression="zstd"); os.replace(o + ".tmp", o); return t.num_rows
if __name__ == "__main__" and sys.argv[1] == "get":
    t0 = time.time(); k = s = 0
    with ThreadPoolExecutor(12) as ex:
        for r in ex.map(one, L):
            k += 1; s += r
            if k % 100 == 0: print(k, len(L), s, "%.0fs" % (time.time() - t0), flush=True)
    print("DONE", s, "%.0fs" % (time.time() - t0)); sys.exit()
if __name__ == "__main__":
    u, m, _ = meta(*L[0]); N = m.schema.names; have = [w for w in W if w in N]; miss = [w for w in W if w not in N]; j = [N.index(w) for w in have]; s = sum(m.row_group(i).column(c).total_compressed_size for i in range(m.num_row_groups) for c in j); print("files", len(L), "total GB", sum(n for _, n in L) / 1e9, "file0", L[0][1] / 1e6, "MB rows", m.num_rows, "groups", m.num_row_groups, "wanted MB", s / 1e6, "-> all GB", s / L[0][1] * sum(n for _, n in L) / 1e9, "missing", miss)
