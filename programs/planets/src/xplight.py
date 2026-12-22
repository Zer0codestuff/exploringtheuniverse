"""Absolute G from the shape of the DR4 XP spectrum alone (halo + thick disc dwarfs, BP-RP > 1.2), 10-fold cross-validated Gaussian process with twin clipping.
Residual dX = M_G(true) - M_G(spectrum): 0 for a single star, -0.75 for an equal pair with the same spectrum. -> data/planets/halo/xplight.parquet"""
import numpy as np, pandas as pd
from sklearn.gaussian_process import GaussianProcessRegressor as GP
from sklearn.gaussian_process.kernels import RBF, WhiteKernel as W, ConstantKernel as Ck
from sklearn.decomposition import PCA
g = pd.read_parquet('data/planets/halo/host.parquet').drop_duplicates('source_id'); x = pd.read_parquet('data/planets/halo/xp4.parquet').drop_duplicates('source_id')
d = g.merge(x, on='source_id'); d = d[(d.parallax_error / d.parallax < .03) & d.bp_coefficients.notna()].reset_index(drop=True)
A = np.stack(d.bp_coefficients)[:, :30]; B = np.stack(d.rp_coefficients)[:, :30]; n = B[:, :1]
F = np.hstack([A / n, B[:, 1:] / n]); F = np.sign(F) * np.abs(F) ** .5
Z = PCA(14).fit_transform((F - np.median(F, 0)) / (1.48 * np.median(abs(F - np.median(F, 0)), 0) + 1e-3).clip(1e-2)); Z = Z / Z.std(0)
y = d.MG.values; q = ((d.ruwe < 1.4) & (abs(Z) < 6).all(1)).values; rng = np.random.default_rng(1); fold = rng.integers(0, 10, len(d)); pr = np.zeros(len(d)); sd = np.zeros(len(d))
k = Ck(4.) * RBF(np.full(Z.shape[1], 3.)) + W(.03)
s = rng.choice(np.where(q)[0], min(1000, q.sum()), False); k = GP(k, normalize_y=True).fit(Z[s], y[s]).kernel_; print(k)
for f in range(10):
    m = q & (fold != f); w = np.where(m)[0]; r0 = None
    for it in range(4):
        G = GP(k, optimizer=None, normalize_y=True).fit(Z[w], y[w]); r = y[w] - G.predict(Z[w]); s0 = 1.48 * np.median(abs(r - np.median(r))); w = w[(r > np.median(r) - 2.2 * s0) & (r < np.median(r) + 3 * s0)]
    t = fold == f; pr[t], sd[t] = G.predict(Z[t], return_std=True)
d['dX'] = y - pr; d['sX'] = sd; d['far'] = (abs(Z) > 6).any(1); d[['source_id', 'cls', 'dX', 'sX', 'far', 'MG', 'bp_rp', 'feh', 'v', 'M', 'ruwe', 'phot_g_mean_mag', 'parallax']].to_parquet('data/planets/halo/xplight.parquet')
for c in ('halo', 'mpoor', 'thick2'):
    u = d[(d.cls == c) & q]; print(c, len(u), 'dX percentiles 5 16 50 84 95', u.dX.quantile([.05, .16, .5, .84, .95]).round(2).tolist())
print(d[d.source_id.isin([1732989587058316800, 2198082215349388160, 4354390509300721536, 6423042162885872768])][['source_id', 'dX', 'sX', 'MG', 'bp_rp', 'feh', 'far']].to_string())
