"""Rows and columns of the Gaia DR4 bulk Parquet files by byte ranges (no archive queries)."""
import io, re, struct, time, numpy as np, pandas as pd, requests, pyarrow as pa, pyarrow.parquet as pq; from concurrent.futures import ThreadPoolExecutor
HOST = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
def rng(u, a, b):
    for i in range(8):
        try:
            r = requests.get(u, headers={"Range": f"bytes={a}-{b-1}"}, timeout=90)
            if r.status_code == 206 and len(r.content) == b - a: return r.content
        except Exception: pass
        time.sleep(1.5 ** i)
    raise IOError(u)
class Sparse(io.RawIOBase):
    """a remote file of which only some byte ranges were fetched"""
    def __init__(s, n, parts): s.n, s.p, s.o = n, sorted(parts), 0
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.o
    def seek(s, o, w=0): s.o = o if w == 0 else (s.o + o if w == 1 else s.n + o); return s.o
    def read(s, m=-1):
        m = s.n - s.o if m is None or m < 0 else m
        for a, b in s.p:
            if a <= s.o and s.o + m <= a + len(b): r = b[s.o - a:s.o - a + m]; s.o += m; return r
        raise IOError("range not fetched")
    def readinto(s, b): r = s.read(len(b)); b[:len(r)] = r; return len(r)
def files(p): return [(p + f, int(n)) for f, n in re.findall(r"(data/\S+?\.parquet)\s+(\d+)", requests.get(HOST + p + "_data_file_sizes.txt", timeout=90).text)]
def table(f, n, cols, ids=None):
    """some columns of one bulk file; with ids only the row groups that can hold them"""
    u = HOST + f; a = max(n - 524288, 0); b = rng(u, a, n); l = struct.unpack("<I", b[-8:-4])[0] + 8
    if l > len(b): a = n - l; b = rng(u, a, n)
    m = pq.read_metadata(io.BytesIO(b)); N = m.schema.names; js = N.index("source_id"); G = []
    for i in range(m.num_row_groups):
        s = m.row_group(i).column(js).statistics
        if ids is None or s is None or np.searchsorted(ids, s.max, "right") > np.searchsorted(ids, s.min): G.append(i)
    if not G: return None
    R = []
    for i in G:
        for c in cols: q = m.row_group(i).column(N.index(c)); o = min(z for z in (q.dictionary_page_offset, q.data_page_offset) if z); R.append((o, o + q.total_compressed_size))
    R.sort(); M = [list(R[0])]
    for o, e in R[1:]:
        if o - M[-1][1] < 65536: M[-1][1] = max(e, M[-1][1])
        else: M.append([o, e])
    d = pq.ParquetFile(pa.PythonFile(Sparse(n, [(o, rng(u, o, e)) for o, e in M] + [(a, b)]), "r"), pre_buffer=False).read_row_groups(G, columns=cols).to_pandas(); return d if ids is None else d[np.isin(d.source_id.values, ids)]
def region(f):                                                               # source_id range of a bulk file from its name
    g = re.search(r"region=([0-9a-fA-F]+)", f)
    if g is None: return 0, 2**63 - 1
    g = g[1]; b, q = int(g[0], 16), g[1:]; lv = len(q); p = b * 4**lv + (int(q, 4) if q else 0); return p << (59 - 2 * lv), ((p + 1) << (59 - 2 * lv)) - 1
def rows(p, ids, cols):
    ids = np.sort(np.unique(np.asarray(ids, "int64"))); L = [(f, n) for f, n in files(p) if np.searchsorted(ids, region(f)[1], "right") > np.searchsorted(ids, region(f)[0])]
    with ThreadPoolExecutor(8) as ex: return pd.concat([d for d in ex.map(lambda z: table(*z, cols, ids), L) if d is not None and len(d)], ignore_index=True)
