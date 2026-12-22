"""Mirror of the small bulk NSS tables as one parquet each: data/dynamics/nssbulk/<table>.parquet (all columns except long correlation vectors)."""
import re, sys, io, time, requests, pandas as pd, pyarrow as pa, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
H = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Non-single_stars/"; O = "data/dynamics/nssbulk/"
def one(u):
    for a in range(6):
        try: b = requests.get(u, timeout=120).content; t = pq.read_table(io.BytesIO(b)); return t.drop([c for c in ("solution_id",) if c in t.column_names]).replace_schema_metadata(None)
        except Exception as e: time.sleep(2 ** a)
    raise IOError(u)
for T in sys.argv[1:]:
    t0 = time.time(); L = re.findall(r"data/\S+?\.parquet", requests.get(H + T + "/_data_file_sizes.txt", timeout=60).text)
    with ThreadPoolExecutor(12) as ex: t = pa.concat_tables(ex.map(one, [H + T + "/" + x for x in L]), promote_options="default")
    pq.write_table(t, O + T + ".parquet"); print(T, t.num_rows, "%.0fs" % (time.time() - t0), flush=True)
