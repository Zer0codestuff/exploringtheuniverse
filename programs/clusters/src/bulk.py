"""Rows of any region-partitioned DR4 bulk table for a list of source ids (range reads, no archive).
bulk.get("Astrophysical_parameters/ApRvs", ids, cols or None) -> DataFrame. Threads only, one process."""
import re, time, requests, numpy as np, pandas as pd, fsspec, pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
H = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
def get(table, ids, cols=None, nt=6, verbose=True):
    ids = np.sort(np.unique(np.asarray(ids, np.int64))); u = H + table + "/"; L = re.findall(r"data/\S+?\.parquet", requests.get(u + "_data_file_sizes.txt", timeout=60).text); F = []; fs = fsspec.filesystem("http", block_size=2 ** 20)
    for x in L:
        g = re.search(r"region=([0-9a-fA-F]+)", x)
        if g is None: F.append((0, 2 ** 63 - 1, x)); continue
        g = g[1]; b, q = int(g[0], 16), g[1:]; lv = len(q); pix = b * 4 ** lv + (int(q, 4) if q else 0); F.append((pix << (59 - 2 * lv), ((pix + 1) << (59 - 2 * lv)) - 1, x))
    X = [x for lo, hi, x in F if np.searchsorted(ids, hi, "right") > np.searchsorted(ids, lo, "left")]; bad = []; t0 = time.time(); done = [0]
    if verbose: print(table, len(ids), "ids, files", len(X), "of", len(L), flush=True)
    def go(x):
        for a in range(6):
            try:
                with fs.open(u + x, cache_type="readahead") as h:
                    p = pq.ParquetFile(h); nm = p.schema_arrow.names; j = p.metadata.schema.names.index("source_id"); O = []; W = [c for c in cols if c in nm] if cols else None
                    for r in range(p.metadata.num_row_groups):
                        s = p.metadata.row_group(r).column(j).statistics
                        if s is None or np.searchsorted(ids, s.max, "right") > np.searchsorted(ids, s.min, "left"): d = p.read_row_group(r, W).to_pandas(); d = d[np.isin(d.source_id.values, ids)]; O.append(d) if len(d) else None
                    done[0] += 1
                    if verbose and done[0] % 200 == 0: print(done[0], f"{time.time()-t0:.0f}s", flush=True)
                    return pd.concat(O) if O else None
            except Exception as e: err = str(e)[:150]; time.sleep(3 * 2 ** a)
        bad.append(x); print("ERR", x, err, flush=True)
    with ThreadPoolExecutor(nt) as ex: R = [y for y in ex.map(go, X) if y is not None]
    d = pd.concat(R, ignore_index=True) if R else pd.DataFrame(); d.attrs["bad"] = bad
    if verbose: print("rows", len(d), "failed files", len(bad), f"{time.time()-t0:.0f}s", flush=True)
    return d
