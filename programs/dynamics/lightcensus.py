"""Recount of dark companions within 200 pc (public node dark-companions-100pc) with the full family test: all measured orbits, shares by EM in bins of the mass if dark"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/dynamics", "."]; import lightopen as L, lightfam as F
M = L.mine(); M = M[M.vol.isin([100, 200]) & (M.sg > 15)].reset_index(drop=True); u = L.usable(M); print("measured orbits", len(M), "usable photometry", u.sum()); M = M[u].reset_index(drop=True); T = L.fam(M); M["pdark"] = np.nan; B = [.45, .5, .55, .6, .7, .85, 1., 1.2, 1.4, 2.3, 5]
for v in (100, 200):
    for (P0, P1) in ((5, 20), (3, 20)):
        print(f"== {v} pc, P {P0} to {P1} yr")
        for lo, hi in zip(B[:-1], B[1:]):
            k = ((M.vol == v) & M.P.between(P0, P1) & (M.m2 >= lo) & (M.m2 < hi)).values
            if k.sum() == 0: continue
            f, b, p = F.share(T[k], n=300); M.loc[k, "pdark"] = np.where(M.pdark[k].isna() | (P0 == 5), p, M.pdark[k]); n = k.sum(); print(f"  {lo} to {hi}: measured {n:4d}, old dark {M.dark[k].sum():4d} | dark now {f[0] * n:6.1f} ({np.percentile(b[:, 0], 2.5) * n:.1f} to {np.percentile(b[:, 0], 97.5) * n:.1f}), p > 0.8: {(p > .8).sum()}, old dark now p < 0.2: {(M.dark[k].values & (p < .2)).sum()} | dwarf {f[1]:.2f} pair {f[2]:.2f} wd+dwarf {f[3]:.2f}")
r = L.exc(M); M = pd.concat([M, pd.DataFrame(T, columns=["L0", "Ls", "Lp", "Lw", "rs", "rp", "rw"])], axis=1); [M.__setitem__("x" + n, r[:, i]) for i, n in enumerate(("J", "H", "K", "W1", "W2"))]; M.to_parquet(L.O + f"census{F.VT}.parquet")
