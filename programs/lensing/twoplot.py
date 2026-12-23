"""Plot of the quasar + galaxy decomposition. usage: twoplot.py <csv> <zq> <zg> <out.png>"""
import sys; sys.path.insert(0, "programs/lensing"); import warnings; warnings.simplefilter("ignore")
import numpy as np, pandas as pd, twofit as T, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = pd.read_csv(sys.argv[1]); zq, zg = float(sys.argv[2]), float(sys.argv[3]); lq, Q, lg, A = T.load(zq < 1.6); w, y, iv = T.rebin(d, 6); r = w / (1 + zq); ok = r > 1230; w, y, iv, r = w[ok], y[ok], iv[ok], r[ok]; s = iv ** .5; x = (w - w.mean()) / np.ptp(w)
M = np.array([np.interp(r, lq, q) * p for q in Q for p in (1, x)]).T; b = None
for k, a in enumerate(A):
    N = np.c_[M, np.interp(w / (1 + zg), lg, a)]; c, *_ = np.linalg.lstsq(N * s[:, None], y * s, rcond=1e-10); q = (((y - N @ c) * s) ** 2).sum()
    if c[-1] > 0 and (b is None or q < b[0]): b = (q, c, N, k)
q, c, N, k = b; qso = N[:, :-1] @ c[:-1]; g = N[:, -1] * c[-1]; print("chi2/n", q / len(y), "archetype", k, "galaxy share at 6500/9000 A", (g / (g + qso))[np.searchsorted(w, [6500, 9000])], "galaxy flux 6200:", np.interp(6200, w, g))
f, ax = plt.subplots(2, 1, figsize=(15, 9)); ax[0].step(w, y, lw=.5, c="0.5"); ax[0].plot(w, qso + g, "r", lw=.8); ax[0].plot(w, qso, "b", lw=.8); ax[0].plot(w, g, "g", lw=.8); ax[0].set_ylim(-1, np.percentile(y, 99.7) * 1.2)
ax[1].step(w, y - qso, lw=.6, c="0.3"); ax[1].plot(w, g, "g"); ax[1].set_ylim(-1, np.percentile(g, 99) * 1.8)
for n, v in {"K": 3934.8, "H": 3969.6, "Hd": 4102.9, "G": 4305.6, "Hb": 4862.7, "Mgb": 5176.6, "NaD": 5895.6}.items(): ax[1].axvline(v * (1 + zg), c="r", lw=.4); ax[1].text(v * (1 + zg), 0, n)
f.tight_layout(); f.savefig(sys.argv[4], dpi=65)
