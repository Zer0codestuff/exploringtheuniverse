"""Goal L, DR4 list, step 1: stream gaia_source and keep every star with parallax > 1.25 mas and parallax / error > 5 (within 800 pc). -> data/dynamics/fall/gs/*.parquet    fallscan.py NPROC (THR threads each)"""
import sys, os, time, concurrent.futures as cf, multiprocessing as mp, pandas as pd, polars as pl, pyarrow.parquet as pq, traceback
R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")); sys.path.insert(0, R + "/programs/allsky"); import remote
C = ["source_id", "ra", "dec", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "phot_g_mean_mag", "bp_rp", "ruwe", "radial_velocity", "radial_velocity_error", "phot_bp_mean_flux_over_error", "phot_rp_mean_flux_over_error"]; O = R + "/data/dynamics/fall/gs"


def one(a):
    key, size = a; o = f"{O}/{os.path.basename(key)}"
    if os.path.exists(o) or "GaiaSource_" not in o: return 0
    for k in range(4):
        try:
            u = remote.CDN + key; f, p = remote.footer(u, size, 1 << 19)
            for x, y in remote.spans(p.metadata, set(C), range(p.metadata.num_row_groups), 1 << 16): f.add(x, remote.rng(u, x, y))
            d = pl.from_arrow(pq.ParquetFile(f).read(columns=C, use_threads=False)).filter((pl.col("parallax") > 1.25) & (pl.col("parallax") > 5 * pl.col("parallax_error"))); d.write_parquet(o + ".tmp"); os.replace(o + ".tmp", o); return len(d)
        except Exception: e = traceback.format_exc()[-300:]; time.sleep(3 * 2 ** k)
    print("ERR", key, e, flush=True); return 0
def batch(L):
    with cf.ThreadPoolExecutor(int(os.environ.get("THR", 3))) as ex: return sum(ex.map(one, L))


if __name__ == "__main__":
    d = pd.read_parquet(R + "/data/allsky/files_gs.parquet"); L = [x for x in zip(d.key, d["size"]) if not os.path.exists(f"{O}/{os.path.basename(x[0])}")]; t0 = time.time(); n = 0
    with mp.get_context("spawn").Pool(int(sys.argv[1]), maxtasksperchild=6) as pool:
        for i, r in enumerate(pool.imap_unordered(batch, [L[j:j + 16] for j in range(0, len(L), 16)])):
            n += r; print(time.strftime("%T"), (i + 1) * 16, len(L), f"{n / 1e6:.1f}M eta {(len(L) / 16 - i - 1) * (time.time() - t0) / (i + 1) / 60:.0f} min", flush=True)
    print("DONE", len([x for x in os.listdir(O) if x.endswith(".parquet")]), flush=True)
