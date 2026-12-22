"""Stream a whole bulk catalogue table, keeping only chosen columns -> one parquet. Usage: bulk.py Prefix out.parquet [col,col,...] [nproc]"""
import sys, os, concurrent.futures as cf, pyarrow as pa, pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import remote, listing
def get(key, size, cols):
    f, p = remote.footer(remote.CDN + key, size, 1 << 17); n = p.schema_arrow.names; c = [x for x in cols if x in n] if cols else n
    for a, b in remote.spans(p.metadata, set(c), range(p.metadata.num_row_groups)): f.add(a, remote.rng(remote.CDN + key, a, b))
    return pq.ParquetFile(f).read(columns=c, use_threads=False).replace_schema_metadata(None)
if __name__ == "__main__":
    d = listing.listing(f"Gaia/gdr4/{sys.argv[1]}/"); d = d[d.key.str.endswith(".parquet")]; cols = sys.argv[3].split(",") if len(sys.argv) > 3 and sys.argv[3] else None
    with cf.ThreadPoolExecutor(int(sys.argv[4]) if len(sys.argv) > 4 else 3) as ex: T = list(ex.map(lambda r: get(*r, cols), zip(d.key, d["size"])))
    T = pa.concat_tables(T, promote_options="permissive"); pq.write_table(T, sys.argv[2] + ".tmp", compression="zstd"); os.replace(sys.argv[2] + ".tmp", sys.argv[2])
    print(sys.argv[1], len(d), "files", T.num_rows, "rows", T.column_names)
