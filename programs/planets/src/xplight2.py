"""Third light measure: absolute G from the DR4 XP spectrum alone, Gaussian process trained on quiet stars of all three populations together (population not given), 10-fold. -> data/planets/halo/xplight2.parquet (dX)"""
import numpy as np, pandas as pd
from sklearn.gaussian_process import GaussianProcessRegressor as GP
from sklearn.gaussian_process.kernels import RBF, WhiteKernel as W, ConstantKernel as Ck
from sklearn.decomposition import PCA
d = pd.read_pickle('programs/planets/out/halo_d.pkl'); d = d[d.cls.isin(['halo', 'thick2', 'thin2'])]; d.index.name = 'source_id'; x = pd.read_parquet('data/planets/halo/xp4.parquet').drop_duplicates('source_id').set_index('source_id'); d = d.join(x, how='inner'); d = d[d.bp_coefficients.notna() & d.MG.notna()]
A = np.stack(d.bp_coefficients)[:, :30]; B = np.stack(d.rp_coefficients)[:, :30]; F = np.hstack([A / B[:, :1], B[:, 1:] / B[:, :1]]); F = np.sign(F) * abs(F) ** .5
Z = PCA(14).fit_transform((F - np.median(F, 0)) / (1.48 * np.median(abs(F - np.median(F, 0)), 0) + 1e-3).clip(1e-2)); Z = Z / Z.std(0); y = d.MG.values; q = ((d.S < 12) & (abs(Z) < 6).all(1) & (d.parallax_error / d.parallax < .03)).values; rng = np.random.default_rng(1); fold = rng.integers(0, 10, len(d))
s = rng.choice(np.where(q)[0], 900, False); k = GP(Ck(4.) * RBF(np.full(14, 3.)) + W(.03), normalize_y=True).fit(Z[s], y[s]).kernel_; pr, sd = np.zeros(len(d)), np.zeros(len(d)); cl = np.unique(d.cls)
for f in range(10):
    w = np.where(q & (fold != f))[0]; w = w if len(w) < 3300 else rng.choice(w, 3300, False)
    for it in range(4): G = GP(k, optimizer=None, normalize_y=True).fit(Z[w], y[w]); r = y[w] - G.predict(Z[w]); s0 = 1.48 * np.median(abs(r - np.median(r))); w = w[(r > np.median(r) - 2.2 * s0) & (r < np.median(r) + 3 * s0)]
    t = fold == f; pr[t], sd[t] = G.predict(Z[t], return_std=True)
d['dX'], d['sX'] = y - pr, sd; d['far'] = (abs(Z) > 6).any(1); d[['cls', 'dX', 'sX', 'far', 'S', 'dM', 'm']].to_parquet('data/planets/halo/xplight2.parquet')
for c in cl: u = d[(d.cls == c) & q]; print(c, len(u), 'quiet dX 5 16 50 84 95 %', u.dX.quantile([.05, .16, .5, .84, .95]).round(2).tolist())
