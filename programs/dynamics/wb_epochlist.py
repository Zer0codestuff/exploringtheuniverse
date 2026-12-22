"""Star lists for the raw-epoch companion search, fixed before unblinding: all quality pairs below 1e-9 m/s^2, then a random control subset."""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import cdnraw as C
c = pd.read_parquet("data/dynamics/wb_cat.parquet"); c = c[c.ms1 & c.ms2 & c.iso & (c.sig < .2) & (c.phot_g_mean_mag1 < 16) & (c.phot_g_mean_mag2 < 16) & (c.ruwe1 < 1.4) & (c.ruwe2 < 1.4)]
low = c[c.lg < -9]; hi = c[c.lg >= -8].sample(2500, random_state=1); mid = c[(c.lg >= -9) & (c.lg < -8)].sample(1500, random_state=1)
for n, d in (("low1", low[low.lg < -10]), ("ctrl1", hi.iloc[:1250]), ("low2", low[low.lg.between(-10, -9)]), ("ctrl2", hi.iloc[1250:]), ("mid", mid)):
    i = np.unique(np.r_[d.source_id1, d.source_id2]); print(n, len(d), "pairs", len(i), "stars", flush=True)
    if len(sys.argv) > 1: C.fetch(i, int(sys.argv[1]))
print("EPOCHS DONE")
