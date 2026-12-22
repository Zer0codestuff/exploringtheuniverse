"""Bulk DR4 tables to one parquet each in data/planets/eb/. usage: ebbulk.py Dir/Table ..."""
import re, sys, io, time, requests, pyarrow as pa, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
H = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"; O = "data/planets/eb/"
DROP = ("solution_id", "corr_vec", "designation")
def one(u):
    for a in range(6):
        try:
            t = pq.read_table(io.BytesIO(requests.get(u, timeout=180).content))
            return t.drop([c for c in DROP if c in t.column_names]).replace_schema_metadata(None)
        except Exception: time.sleep(2 ** a)
    raise IOError(u)
for T in sys.argv[1:]:
    t0 = time.time(); L = re.findall(r"data/\S+?\.parquet", requests.get(H + T + "/_data_file_sizes.txt", timeout=60).text)
    w = None; n = 0; name = T.split("/")[-1]
    with ThreadPoolExecutor(12) as ex:
        for i in range(0, len(L), 96):
            t = pa.concat_tables(list(ex.map(one, [H + T + "/" + x for x in L[i:i + 96]])), promote_options="default")
            if w is None: w = pq.ParquetWriter(O + name + ".parquet", t.schema, compression="zstd")
            w.write_table(t.cast(w.schema)); n += t.num_rows
    w.close(); print(name, len(L), n, "%.0fs" % (time.time() - t0), flush=True)
