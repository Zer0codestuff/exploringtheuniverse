"""Round 5 side goal: noise bias per period and matched long-period comparison. zpper2.py"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import zpper as Z, zp as Q
from scipy.spatial import cKDTree
g = pd.read_parquet("data/clusters/r5/zpg.parquet"); B = [.1, .3, .5, .8, .95, 1.05, 1.2, 1.6, 2, 3, 4, 5, 9]
r = g.r.copy(); S = []
for s in range(12):
    x = g.copy(); x["r"] = Q.sim(g, 300 + s, Zp=0., lns=0., tail=0., cdim=.9) - (np.log(1.)); x["zp"] = 0.; S.append([Z.fixed(x[x.yr.between(a, b)], 0., .9)[0] for a, b in zip(B[:-1], B[1:])])
S = np.array(S); L = g[g.yr.between(2, 5)].reset_index(drop=True); f = lambda d: np.c_[d.g / .5, d.nueff / .02, np.log(d.parallax) / .15, d.dim.clip(0, .02) / .005]; T = cKDTree(f(L))
print("P range | n | Z | noise bias (sim, true 0) | Z of matched 2 to 5 yr stars (5 each)")
for j, (a, b) in enumerate(zip(B[:-1], B[1:])):
    q = g[g.yr.between(a, b)]; z = Z.fixed(q, .0008, .9); dd, ii = T.query(f(q), 5, distance_upper_bound=2); ii = ii[np.isfinite(dd)]; m = L.iloc[ii]; zm = Z.fixed(m, .0008, .9); print(f"{a}-{b} | {len(q)} | {z[0]:.1f} +- {z[1]:.1f} | {S[:, j].mean():.1f} +- {S[:, j].std() / 12 ** .5:.1f} | {zm[0]:.1f} +- {1000 / np.sqrt(len(np.unique(ii)) / len(ii)) * zm[1] / 1000 :.1f} | corrected difference {z[0] - S[:, j].mean() - zm[0]:.1f}")
