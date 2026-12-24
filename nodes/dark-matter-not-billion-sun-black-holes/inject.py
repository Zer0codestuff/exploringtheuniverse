"""Put a second point into the real images of an ordinary quasar, and measure the scan-angle amplitude that Gaia's table column ipd_gof_harmonic_amplitude holds."""
import numpy as np, pandas as pd
def inject(d, q, D, f, pa):
    """the share f of the source's own light is moved by D mas in direction pa: total light and noise stay the same"""
    Y, X, M = d; two = q.shape(("p", D * np.sin(pa), D * np.cos(pa), f, q.th), q.x0)[0]; one = q.shape(None, q.x0)[0]; return np.maximum(Y + q.F[q.tr][:, None] * (two - one), 1.), X, M
def amplitude(q):
    p, _ = q.shape(None, q.x0); W = 1 / (q.Y + 20); sw = W.sum(1)[:, None]; C = lambda a: a - (W * a).sum(1)[:, None] / sw; p, y = C(p), C(q.Y); F = np.bincount(q.tr, (W * p * y).sum(1), q.nt) / np.maximum(np.bincount(q.tr, (W * p * p).sum(1), q.nt), 1e-9); c = (W * (y - F[q.tr][:, None] * p) ** 2).sum(1) / 9.5
    v = pd.Series(np.log(np.clip(c, .05, 1e5))).groupby(q.tr).agg("median").values; A = np.column_stack([np.ones(q.nt), np.sin(2 * q.th), np.cos(2 * q.th)]); k = np.ones(q.nt, bool)
    for _ in range(3): b = np.linalg.lstsq(A[k], v[k], rcond=None)[0]; r = v - A @ b; k = np.abs(r) < 4 * 1.4826 * np.median(np.abs(r[k])) + 1e-9
    return np.hypot(b[1], b[2])
