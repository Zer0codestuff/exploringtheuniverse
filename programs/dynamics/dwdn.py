import sys, glob, numpy as np, pandas as pd
f = lambda x: x[(x.parallax > 5) & (x.parallax <= 10) & (x.parallax / x.parallax_error > 10) & (x.phot_g_mean_mag < 17.5) & (x.phot_g_mean_mag + 5 * np.log10(x.parallax / 100) > 8.6 + 3.2 * x.bp_rp)]
d = pd.concat([f(pd.read_parquet(p)) for p in sorted(glob.glob("data/dynamics/hw/s5/*.parquet"))]); print(pd.crosstab(pd.cut(d.phot_g_mean_mag, [0, 16, 16.5, 17, 17.5]), pd.cut(d.parallax, [5, 5.7, 6.7, 8, 10])))
