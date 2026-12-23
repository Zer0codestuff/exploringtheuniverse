"""Round 7: from the DR4 velocity catalogue (bulk) make (1) M2 cone of 6 deg, (2) the fast sample: parallax (bias corrected) > 0.2 and error < 20 percent, RUWE < 1.4, velocity error < 10, V_GSR > 350 km/s. -> data/clusters/r7/"""
import sys, glob, numpy as np, pandas as pd; sys.path.insert(0, "programs/clusters/src"); import ejorb as O
D = "data/clusters/r7/"; A, F = [], []; tot = 0
for f in sorted(glob.glob(D + "rv/*.parquet")):
    d = pd.read_parquet(f); d = d[d.radial_velocity.notna()]; tot += len(d); c = np.sin(np.radians(d.dec)) * np.sin(np.radians(-.82325)) + np.cos(np.radians(d.dec)) * np.cos(np.radians(-.82325)) * np.cos(np.radians(d.ra - 323.36258)); A.append(d[c > np.cos(np.radians(6))])
    d["plx"] = d.parallax - d.tentative_parallax_bias.fillna(-.045); d = d[(d.plx > .2) & (d.parallax_error < .2 * d.plx) & (d.ruwe < 1.4) & (d.radial_velocity_error < 10)]
    if len(d): s = O.cart(d.ra.values, d.dec.values, 1 / d.plx.values, d.pmra.values, d.pmdec.values, d.radial_velocity.values, "huang"); d["vgsr"] = np.sqrt((s[3:]**2).sum(0)); F.append(d[d.vgsr > 350])
a, F = pd.concat(A), pd.concat(F); a.to_parquet(D + "M2_rv6.parquet"); F.to_parquet(D + "fast.parquet"); print("velocity stars", tot, "M2 cone", len(a), "fast > 350:", len(F), "> 400:", (F.vgsr > 400).sum()); print(F[F.vgsr > 400][["phot_g_mean_mag", "plx", "radial_velocity_error", "vgsr"]].describe().round(2))
