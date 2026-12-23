"""Largest further point allowed anywhere around J1600+3448: F160W (after quasar, host, galaxy) and stacked F475W+F625W."""
import sys; sys.path.insert(0, "programs/lensing"); import numpy as np, irfit as I
src = open("programs/lensing/j1600ir.py").read().split("M = []")[0]; exec(src); s.run(pair=P, host=False, gal=[(.9, 1.), (.05, .1)]); r, F, eF, A = s.model(s.X, True); W = np.concatenate([1 / np.sqrt(D["e"] ** 2)[D["m"]] for D in s.D]); sh = s.X[:8].reshape(-1, 2); q, _ = np.linalg.qr((A * W).T); O = []
g = np.arange(-3, 3.01, .1); M = np.zeros((len(g), len(g))); Sg = M.copy(); w0 = s.run.__self__
Y = np.concatenate([D["d"][D["m"]] for D in s.D]); rr = (Y - F @ A) * W
for i, N in enumerate(g):
    for j, E in enumerate(g): p = s.J @ [E, N]; t = np.concatenate([s.pt(D, *(sh[k] + p))[D["m"]] for k, D in enumerate(s.D)]) * W; t = t - q @ (q.T @ t); n = (t ** 2).sum(); M[i, j] = (t @ rr) / n / F[0]; Sg[i, j] = 1 / np.sqrt(n) / F[0]
R = np.hypot(*np.meshgrid(g, g)); k = R > .35; print("noise of a point, share of the quasar pair: median %.4f" % np.median(Sg[k])); L = sorted(((M[i, j] / Sg[i, j], M[i, j], g[j], g[i]) for i in range(len(g)) for j in range(len(g)) if k[i, j]), reverse=True); T = []
for z in L:
    if all(np.hypot(z[2] - t[2], z[3] - t[3]) > .35 for t in T): T.append(z)
    if len(T) == 10: break
for t in T: print("  sigma %.1f share %.4f at E %.1f N %.1f" % t)
np.savez(I.H + "j1600scan.npz", g=g, M=M, S=Sg)
import pandas as pd; from scipy.interpolate import RegularGridInterpolator as G; d = pd.read_csv("data/lensing/qso/fold1600.csv"); m, e = G((g, g), M, bounds_error=False, fill_value=0), G((g, g), Sg, bounds_error=False, fill_value=1); tot = d.muA.abs() + d.muB.abs(); d["f3"] = d.mu3.abs() / tot; d["f4"] = d.mu4.abs() / tot; x3, x4 = np.c_[d.N3, d.E3], np.c_[d.N4, d.E4]; ch = np.nan_to_num((np.maximum(d.f3.values - m(x3), 0) / np.hypot(e(x3), .3 * d.f3.values * 0 + .002)) ** 2) + np.nan_to_num((np.maximum(d.f4.values - m(x4), 0) / np.hypot(e(x4), .002)) ** 2)
print("models", len(d), "weight with further images", (d.w * (d.nim > 2)).sum() / d.w.sum(), "expected share of image 3 (5, 50, 95%)", np.nanpercentile(d.f3, [5, 50, 95]).round(3), "image 4", np.nanpercentile(d.f4, [5, 50, 95]).round(3)); print("weight of models not excluded at 5 sigma", (d.w * (ch < 25)).sum() / d.w.sum()); a = d[ch < 25].sort_values("w", ascending=False).head(8); print(a[["w", "thE", "q", "shear", "nim", "E3", "N3", "f3", "E4", "N4", "f4"]].round(3).to_string())
