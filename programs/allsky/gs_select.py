"""Stream gaia_source: keep astrometrically disturbed stars (RUWE > 1.15, G < 19.4), and histogram every star for exposure.
-> data/allsky/cat/gs_ruwe.parquet and gs_hist.npz [log2-region 192, G bin 0.5 from 9 to 19.5, distance-modulus-like bin of max(plx, 2 sigma)]"""
import sys, os, time, concurrent.futures as cf, multiprocessing as mp, numpy as np, pandas as pd, polars as pl, pyarrow.parquet as pq, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import remote, store
C = ["source_id", "unreliable_astrometry", "parallax", "parallax_error", "astrometric_params", "astrometric_excess_noise", "visibility_periods_used", "astrometric_matched_transits",
     "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak", "ipd_frac_odd_win", "ipd_frac_high_gof", "ruwe", "phot_g_n_obs", "phot_g_mean_flux_over_error", "phot_g_mean_mag", "bp_rp", "blended", "phot_variable_flag"]
GB = np.arange(9, 20, .5); PB = np.r_[0, .1, .15, .2, .3, .5, .7, 1, 1.5, 2, 3, 5, 10, 1e4]; O = store.OUT + "/cat/gs"
def one(a):
    key, size = a; o = f"{O}/{os.path.basename(key)}"; h = o + ".npy"
    if os.path.exists(h): return 0
    try:
        u = remote.CDN + key; f, p = remote.footer(u, size, 1 << 19)
        for a, b in remote.spans(p.metadata, set(C), range(p.metadata.num_row_groups), 1 << 16): f.add(a, remote.rng(u, a, b))
        d = pl.from_arrow(pq.ParquetFile(f).read(columns=C, use_threads=False)); d = d.filter(pl.col("phot_g_mean_mag") < 19.4)
        e = d.filter((pl.col("ruwe") > 1.15) & pl.col("parallax").is_not_null()); e.write_parquet(o)
        g, x, s = d["phot_g_mean_mag"].to_numpy(), d["parallax"].fill_null(np.nan).to_numpy(), d["parallax_error"].fill_null(np.nan).to_numpy()
        k = np.isfinite(x); H, _ = np.histogramdd(np.c_[d["source_id"].to_numpy()[k] >> 55, g[k], np.clip(np.maximum(x[k], 2 * s[k]), 0, 9e3)], [np.arange(193) - .5, GB, PB]); np.save(h, H.astype(np.int32))
        return len(d)
    except Exception: print(key, traceback.format_exc()[-300:], flush=True); return 0
def batch(L):
    with cf.ThreadPoolExecutor(int(os.environ.get("THR", 2))) as ex: return sum(ex.map(one, L))
if __name__ == "__main__":
    os.makedirs(O, exist_ok=True); d = pd.read_parquet(store.OUT + "/files_gs.parquet"); L = list(zip(d.key, d["size"])); t0 = time.time(); n = 0
    with mp.get_context("spawn").Pool(int(sys.argv[1]), maxtasksperchild=6) as pool:
        for i, r in enumerate(pool.imap_unordered(batch, [L[j:j + 16] for j in range(0, len(L), 16)])):
            n += r
            if i % 10 == 9: print(time.strftime("%T"), (i + 1) * 16, len(L), f"{n/1e6:.0f}M eta {(len(L)/16-i-1)*(time.time()-t0)/(i+1)/60:.0f} min", flush=True)
    print("DONE", len([x for x in os.listdir(O) if x.endswith(".npy")]), flush=True)
