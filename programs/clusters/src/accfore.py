"""Round 7 step 2: does any star near a cluster centre have a measurable acceleration from a central mass in the DR4 crowded-field epochs?
Error of the acceleration = 7.75 / T * error of the proper motion (uniform sampling, T = 5.49 yr). Signal at best: projected distance = true distance."""
import numpy as np, pandas as pd
G, YR, KM = 4.30091e-3, 3.15576e7, 3.0857e13; T = 5.49
C = {"NGC_5139": (5.43, (8200, 5e4), 17.0e0), "NGC_104": (4.52, (2300, 5e4), 12.), "NGC_6121": (1.85, (800, 3e3), 4.), "NGC_6656": (3.30, (1000, 1e4), 8.)}
for n, (D, M, _) in C.items():
    d = pd.read_parquet(f"data/clusters/cf/{n}.parquet"); d = d[d.pmra_error.notna()]; r = d.R.values
    if np.nanmedian(r) < 2: r = r * 3600      # degrees to arcsec
    e = np.sqrt((d.pmra_error**2 + d.pmdec_error**2) / 2).values * 7.75 / T
    for m in M + (10.,):
        pc = np.maximum(r, .05) * D * 1e3 / 206265; a = G * m / pc**2 * YR / KM / 4.74047 / D; q = a / e; i = np.argsort(-q)[:3]
        rn = np.sqrt(G * m / 4.74047 / D * YR / KM)
        print(n, f"M {m:7.0f}", "best S/N", np.round(q[i], 4), "at R arcsec", np.round(r[i], 2), "acc mas/yr2", np.round(a[i], 5), "err", np.round(e[i], 3), "G", np.round(d.phot_g_mean_mag.values[i], 1), "stack all", round(np.sqrt(np.nansum(q**2)), 4))
