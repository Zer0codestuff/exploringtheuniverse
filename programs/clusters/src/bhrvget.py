"""Round 13: single DR4 speeds of ALL members (place and sky motion, G < 17.5, no cut on the speed or its error) of the globular clusters, and of 1 in 60 of all other stars in the same files (comparison, chosen by source_id only). One checkpoint per file."""
import sys, os, numpy as np, pandas as pd; sys.path.insert(0, "nodes/star-stream-gd1-calm-sideways"); import bulk; from concurrent.futures import ThreadPoolExecutor
O = "data/clusters/r13/ep/"; P = "Spectroscopy/RvsEpochParametersSingle/"; C = "source_id transit_id rv_validity_flag rv_invalid_reason radial_velocity radial_velocity_error radial_velocity_status obs_time_bary_corr obs_time_rv rv_outlier_probability outlier_status grvs_mag expected_sig_to_noise rv_assumed_sb2 vbroad".split()
s = pd.read_parquet("data/clusters/stars.parquet", columns=["source_id", "mem", "phot_g_mean_mag"]); I = np.sort(s.source_id[s.mem & (s.phot_g_mean_mag < 17.5)].unique()); F = [z for z in bulk.files(P) if np.searchsorted(I, bulk.region(z[0])[1], "right") > np.searchsorted(I, bulk.region(z[0])[0])]; print(len(I), "members,", len(F), "files, GB", sum(n for _, n in F) / 1e9, flush=True)
def get(z):
    o = O + os.path.basename(z[0])
    if os.path.exists(o): return 0
    try: d = bulk.table(*z, ["source_id"])
    except Exception as e: print("ERR", z[0], str(e)[:80], flush=True); return 0
    v = d.source_id.values.astype("int64"); n = np.isin(v, I).sum()
    if n == 0: pd.DataFrame(columns=C + ["member"]).to_parquet(o); return 0
    try: d = bulk.table(*z, C)
    except Exception as e: print("ERR", z[0], str(e)[:80], flush=True); return 0
    v = d.source_id.values.astype("int64"); m = np.isin(v, I); f = (v // 34359738368 * 2654435761 % 4294967296) % 60 == 0; d = d[m | f].assign(member=m[m | f]); d.to_parquet(o + ".tmp"); os.replace(o + ".tmp", o); return len(d)
if __name__ == "__main__":
    import time; t = time.time()
    with ThreadPoolExecutor(3) as ex:
        for i, n in enumerate(ex.map(get, F)):
            if i % 20 == 0: print(i, n, int(time.time() - t), flush=True)
    print("done", int(time.time() - t), flush=True)
