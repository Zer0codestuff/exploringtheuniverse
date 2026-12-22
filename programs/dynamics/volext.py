"""Stars the parallax S/N > 10 cut of the 100 pc sample drops although a heavy companion could be the reason: G < 13, parallax + 3 sigma > 10 mas, S/N <= 10, from bulk AllSourceAstrometry. Output vol/ext.parquet"""
import sys, time, pandas as pd
sys.path[:0] = ["programs/dynamics", "."]
import bulkrows as B
if __name__ == "__main__":
    t = time.time(); P = "All-source/AllSourceAstrometry/"; x = B.index(P); print(len(x), x.n.sum(), "%.0fs" % (time.time() - t), flush=True); c = "source_id ra dec parallax parallax_error pmra pmra_error pmdec pmdec_error raw_g_mean_mag ruwe astrometric_params in_gaia_source ipd_frac_multi_peak ipd_gof_harmonic_amplitude visibility_periods_used spurious_class unreliable_astrometry blended".split(); have = open(B.I + P.strip("/").replace("/", "_") + ".cols").read().split(); print([k for k in c if k not in have]); c = [k for k in c if k in have]
    d = B.scan(P, "raw_g_mean_mag < 13 and parallax + 3 * parallax_error > 10 and parallax <= 10 * parallax_error", c, 2); d.to_parquet("data/dynamics/vol/ext.parquet"); print(len(d), "%.0fs" % (time.time() - t)); print(d.describe().T.to_string())
