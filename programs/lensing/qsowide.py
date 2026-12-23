"""Quasar candidates of Gaia DR4 with an odd image shape (ipd_gof_harmonic_amplitude > 0.4), read in 48 pieces of the sky -> data/lensing/qso/wide.parquet
usage: qsowide.py (all) | qsowide.py redo (pieces that are not in wide.parquet, each split in 6 -> added to it)
Counts of the parent sample from the candidates table alone (its own magnitude)."""
import sys, os; sys.path.insert(0, "."); from gdr4.tap import tap_async; import pandas as pd, time; from concurrent.futures import ThreadPoolExecutor
N = 48; W = (12 << 59) // N
def one(k, m=1):
    a = int(k * W / 1) if m == 1 else (k // m) * W + (k % m) * (W // m); b = a + W // m - 1 if (m == 1 or k % m < m - 1) else (k // m + 1) * W - 1
    q = f"select a.source_id, a.ra, a.dec, a.raw_g_mean_mag, a.ruwe, a.parallax, a.parallax_error, a.pmra, a.pmra_error, a.pmdec, a.pmdec_error, a.ipd_frac_multi_peak, a.ipd_gof_harmonic_amplitude, a.visibility_periods_used, q.classprob_dsc_combmod_quasar, q.redshift_qsoc, q.redshift_qsoc_lower, q.redshift_qsoc_upper, q.zscore_qsoc, q.flags_qsoc, q.gaia_crf_source, q.source_selection_flags, q.fractional_variability_g, q.structure_function_index, q.host_galaxy_detected, q.vari_best_class_name, q.classlabel_dsc_joint from gaiadr4.qso_candidates q join gaiadr4.all_source_astrometry a on a.source_id=q.source_id where q.source_id between {a} and {b} and a.source_id between {a} and {b} and a.ipd_gof_harmonic_amplitude>0.4 and a.raw_g_mean_mag between 16 and 20.7"
    for t in range(4):
        try: d = tap_async(q, verbose=False); print(k, m, len(d), round(time.time() - t0), flush=True); return d
        except Exception as e: print(k, "retry", str(e)[:120], flush=True); time.sleep(40)
if __name__ == "__main__":
    t0 = time.time(); F = "data/lensing/qso/wide.parquet"
    if len(sys.argv) > 1:
        o = pd.read_parquet(F); have = set((o.source_id // W).astype(int)) if len(sys.argv) < 3 else set(); K = [6 * k + j for k in range(N) if k not in have for j in range(6)] if len(sys.argv) < 3 else [int(x) for x in sys.argv[2:]]; print("sub-pieces to do", len(K), flush=True)
        with ThreadPoolExecutor(2) as p: m = 60 if len(sys.argv) > 2 else 6; R = list(p.map(lambda k: one(k, m), K))
        bad = [k for k, d in zip(K, R) if d is None]; d = pd.concat([o] + [x for x in R if x is not None and len(x)]).drop_duplicates("source_id"); d.to_parquet(F); print("rows", len(d), "sub-pieces failed", bad)
    else:
        with ThreadPoolExecutor(3) as p: R = [d for d in p.map(one, range(N)) if d is not None and len(d)]
        d = pd.concat(R); d.to_parquet(F); print("rows", len(d), "pieces", len(R))
