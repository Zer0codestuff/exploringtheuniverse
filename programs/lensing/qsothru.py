"""Throughput of the raw window counts against time: per field of view, ln(F / calibrated G flux of the same transit) of ordinary quasars, median in steps of 0.05 yr -> data/lensing/qso/thru.npy (t, fov0, fov1)."""
import sys, os; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, pandas as pd, qsoimg as Q
T = np.load("data/lensing/qso/lsf.npz")["T"]; L = pd.read_csv("data/lensing/qso/list2.csv"); R = []
for s in L[L.kind == "c"].source_id:
    d = Q.read(s)
    if not d: continue
    q = Q.Src(d, T); M = d[2]; t = np.array([M[q.tr == i, 4].mean() for i in range(q.nt)]); fv = np.array([M[q.tr == i, 1][0] for i in range(q.nt)]); R += [(s, a, b, c) for a, b, c in zip(t, fv, np.log(q.F))]
R = pd.DataFrame(R, columns="s t f y".split()); R["y"] -= R.groupby("s").y.transform("median"); g = np.arange(-2.8, 2.7, .05); O = [g]
for f in (0, 1):
    x = R[R.f == f]; O.append([np.median(x.y[np.abs(x.t - u) < (.04 if (np.abs(x.t - u) < .04).sum() > 12 else .12)]) if (np.abs(x.t - u) < .12).sum() > 5 else np.nan for u in g])
O = np.array(O); np.save("data/lensing/qso/thru.npy", O); print(R.s.nunique()); print(np.round(O[:, ::4].T, 3).tolist())
