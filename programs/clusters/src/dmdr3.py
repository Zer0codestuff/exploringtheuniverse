"""Same pipeline on DR3 and DR4 for NGC 3201: does the flat dispersion of Bianchini+ 2019 disappear?"""
import sys; sys.path[:0] = ["programs/clusters/src"]; import dmjeans as J, dmprof as M, numpy as np
b = np.array([8.7, 13, 17.4, 26, 34, 43, 60, 86., 115])
for nm, pre, g, dp in (("DR4", "", 18, True), ("DR4, no depth", "", 18, False), ("DR3", "DR3_", 18, True), ("DR3, no depth", "DR3_", 18, False)):
    d, q = M.load("NGC_3201", g, pre=pre); pn, tab, dens = J.density(d, q); p = J.profile(d, q, 1.15, dens, tab, bins=b, depth=dp); print(nm); print(p[["r", "n", "nfe", "err", "dep", "f", "sr", "esr", "st", "est", "mt"]].round(2).to_string(index=False), flush=True)
