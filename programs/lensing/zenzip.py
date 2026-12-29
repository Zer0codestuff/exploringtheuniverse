"""Our star numbers inside the compressed and parquet files of the cloned repositories (read in memory, nothing executed)."""
import gzip, io, sys, zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
R = Path(__file__).resolve().parents[2] / "data/lensing/zen"
IDS = [s.encode() for s in (R / "ids.txt").read_text().split()]
def look(p):
    try:
        b = p.read_bytes(); parts = []
        if p.suffix == ".zip" or p.suffix == ".npz":
            z = zipfile.ZipFile(io.BytesIO(b)); parts = [(i.filename, z.read(i)) for i in z.infolist() if i.file_size < 4e8]
        elif p.suffix == ".gz": parts = [("", gzip.decompress(b))]
        elif p.suffix == ".parquet":
            import pyarrow.parquet as pq
            t = pq.read_table(io.BytesIO(b)); parts = []
            for c in t.schema.names:
                if t.schema.field(c).type in ("int64", "string", "uint64", "large_string"):
                    v = set(map(str, t[c].to_pylist())); parts.append((c, b" ".join(s for s in IDS if s.decode() in v)))
        else: parts = [("", b)]
        arr = [s.to_bytes(8, e) for s in map(int, IDS) for e in ("little", "big")]
        out = []
        for n, t in parts:
            out += [f"{s.decode()} {p.relative_to(R)} {n}" for s in IDS if s in t]
            if p.suffix in (".npz", ".fits", ".gz"): out += [f"binary {int.from_bytes(a, 'little')} {p.relative_to(R)} {n}" for a in arr[::2] if a in t]
            if p.suffix in (".fits", ".gz"): out += [f"binaryBE {int.from_bytes(a, 'big')} {p.relative_to(R)} {n}" for a in arr[1::2] if a in t]
        return out
    except Exception as e: return [f"ERR {p.relative_to(R)} {e}"[:200]]
if __name__ == "__main__":
    fs = [p for d in sys.argv[1:] for p in (R / d).rglob("*") if p.suffix in (".zip", ".gz", ".parquet", ".npz", ".fits") and ".git" not in p.parts]
    with ProcessPoolExecutor(3) as ex:
        for o in ex.map(look, fs, chunksize=4):
            for l in o: print(l)
    print(len(fs), "files read")
