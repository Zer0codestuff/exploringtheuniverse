"""Epoch velocities (bulk RvsEpochParametersSingle) of all cluster and field giants (id list of a2get.py) -> data/clusters/rvep.parquet; per-file checkpoints rvep/<n>.parquet"""
import sys, os, re, time, requests, numpy as np, pandas as pd, fsspec, pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc
from concurrent.futures import ThreadPoolExecutor
U = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/"; K = ["source_id", "transit_id", "rv_validity_flag", "rv_invalid_reason", "radial_velocity", "radial_velocity_error", "radial_velocity_status", "obs_time_bary_corr", "obs_time_rv", "rad_vel_bary_corr", "rv_outlier_probability", "outlier_status", "grvs_mag", "rv_systematic_corr", "rv_assumed_sb2", "expected_sig_to_noise"]
I = np.sort(pd.read_parquet("data/clusters/ap_ApRvs.parquet", columns=["source_id"]).source_id.values); os.makedirs("data/clusters/rvep", exist_ok=True); S = pa.array(I); fs = fsspec.filesystem("http", block_size=2 ** 22); F = []
for x in re.findall(r"data/\S+?\.parquet", requests.get(U + "_data_file_sizes.txt", timeout=60).text):
    g = re.search(r"region=([0-9a-fA-F]+)", x)[1]; b, q = int(g[0], 16), g[1:]; lv = len(q); pix = b * 4 ** lv + (int(q, 4) if q else 0); lo, hi = pix << (59 - 2 * lv), ((pix + 1) << (59 - 2 * lv)) - 1
    if np.searchsorted(I, hi, "right") > np.searchsorted(I, lo, "left"): F.append(x)
print(len(F), "files", flush=True); t0 = time.time()
def go(x):
    o = "data/clusters/rvep/" + os.path.basename(x)
    if os.path.exists(o): return
    for a in range(6):
        try:
            with fs.open(U + x, cache_type="readahead") as h:
                p = pq.ParquetFile(h); j = p.schema_arrow.names.index("source_id"); O = []
                for r in range(p.metadata.num_row_groups):
                    s = p.metadata.row_group(r).column(j).statistics
                    if np.searchsorted(I, s.max, "right") > np.searchsorted(I, s.min, "left"): d = p.read_row_group(r, K); O.append(d.filter(pc.is_in(d["source_id"], value_set=S)))
                d = pa.concat_tables(O) if O else None; pq.write_table(d, o) if d is not None else None; print(x[-32:], d.num_rows if d else 0, f"{time.time()-t0:.0f}s", flush=True); return
        except Exception as e: err = str(e)[:150]; time.sleep(3 * 2 ** a)
    print("ERR", x, err, flush=True)
with ThreadPoolExecutor(3) as ex: list(ex.map(go, F))
import glob; d = pd.concat(map(pd.read_parquet, glob.glob("data/clusters/rvep/*.parquet"))); d.to_parquet("data/clusters/rvep.parquet"); print(len(d), d.source_id.nunique())
