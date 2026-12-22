"""Empirical detection limit of the residual images: 95th percentile of the 90 mas aperture flux (fraction of the star) of quiet single stars against radius and magnitude -> data/dynamics/vol/ctrl.npz"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]
import resimg as R, resbulk as B, dark as K, glob
f = pd.read_parquet("data/dynamics/vol/fits.parquet"); v = pd.concat(pd.read_parquet(x) for x in glob.glob("data/dynamics/vol/vol_*_*.parquet")).drop_duplicates("source_id"); d = f[f.n > 30].merge(v, on="source_id"); q = d[(d.l7 - d.l5 < 6) & (d.l9 - d.l5 < 9) & (d.R < 1.6) & (d.ruwe < 1.15) & (d.ipd_frac_multi_peak <= 1) & (d.has_residual_image.astype(str) == "True")]
Ge = np.array([4, 7, 8.5, 9.5, 10.5, 11.5, 12.3, 13.01]); q = q.assign(k=np.digitize(q.raw_g_mean_mag, Ge)); q = q[q.k.between(1, 7)].groupby("k").sample(frac=1, random_state=1).groupby("k").head(130); print(q.k.value_counts().sort_index().to_dict()); B.fetch(q.source_id.tolist(), 3)
r = np.array([30, 60, 90, 120, 150, 200, 250, 300, 400, 500, 700, 900, 1200.]); T = np.full((7, len(r)), np.nan); md = T.copy()
for k, g in q.groupby("k"):
    V = [[] for _ in r]
    for s in g.itertuples():
        m = K.apmap(s.source_id)
        if m is None: continue
        F = 10 ** (.4 * (25.6874 - s.raw_g_mean_mag))
        for i, a in enumerate(r): z = m[np.abs(K.R.RR - a) < max(15, .06 * a)] / F; V[i].append(np.percentile(z, 95)); 
    T[k - 1] = [np.percentile(x, 90) for x in V]; md[k - 1] = [np.median(x) for x in V]
np.savez("data/dynamics/vol/ctrl.npz", Ge=Ge, r=r, q95=np.maximum(T, 1e-6)); print("detection limit in true dG (aperture ratio 0.12) by G bin and radius", r); print(np.round(-2.5 * np.log10(np.maximum(T, 1e-7) / .12), 1))
