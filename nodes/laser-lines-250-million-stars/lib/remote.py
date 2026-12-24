"""Sparse remote Parquet: fetch the footer, then only the needed column chunks, and hand pyarrow a file object with holes."""
import io, time, threading
import numpy as np, pyarrow as pa, pyarrow.parquet as pq, requests
CDN = "https://cdn.gea.esac.esa.int/"
_tl = threading.local()

def sess():
    if not hasattr(_tl, "s"):
        _tl.s = requests.Session()
    return _tl.s

def rng(url, a, b, retries=8):
    """Bytes [a, b) with retries and length check."""
    for k in range(retries):
        try:
            r = sess().get(url, headers={"Range": f"bytes={a}-{b-1}"}, timeout=(20, 120))
            if r.status_code == 206 and len(r.content) == b - a:
                return r.content
            err = f"status {r.status_code} len {len(r.content)} want {b-a}"
        except requests.RequestException as e:
            err = repr(e); _tl.__dict__.pop("s", None)
        time.sleep(min(60, 2 * 2 ** k))
    raise IOError(f"{url} {err}")

class Sparse(io.RawIOBase):
    def __init__(s, size): s.size, s.seg, s.pos = size, [], 0
    def add(s, a, d): s.seg.append((a, d))
    def readable(s): return True
    def seekable(s): return True
    def tell(s): return s.pos
    def seek(s, o, w=0):
        s.pos = o if w == 0 else s.pos + o if w == 1 else s.size + o
        return s.pos
    def read(s, n=-1):
        if n < 0: n = s.size - s.pos
        a, b = s.pos, min(s.pos + n, s.size)
        for x, d in s.seg:
            if x <= a and b <= x + len(d):
                s.pos = b
                return bytes(memoryview(d)[a - x:b - x])
        raise IOError(f"hole {a}-{b}")

def footer(url, size, tail=1 << 17):
    tail = min(max(tail, 1 << 16), size); d = rng(url, size - tail, size)
    n = int.from_bytes(d[-8:-4], "little") + 8
    if n > tail:
        d = rng(url, size - n, size)
    f = Sparse(size); f.add(size - len(d), d)
    return f, pq.ParquetFile(f)

def spans(md, cols, rgs, gap=1 << 18):
    r = []
    for g in rgs:
        for c in range(md.num_columns):
            x = md.row_group(g).column(c)
            if x.path_in_schema.split(".")[0] in cols:
                a = x.data_page_offset if x.dictionary_page_offset is None else min(x.data_page_offset, x.dictionary_page_offset)
                r.append([a, a + x.total_compressed_size])
    r.sort(); m = [r[0]]
    for a, b in r[1:]:
        if a - m[-1][1] <= gap: m[-1][1] = max(b, m[-1][1])
        else: m.append([a, b])
    return m
