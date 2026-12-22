"""Does the tracer density (quality cuts, double power law) drive the proper motion result? Same fit as round 3 with the complete, smooth density. losdenspm.py cluster k gmax old|new"""
import sys, numpy as np, pandas as pd; sys.path[:0] = ["programs/clusters/src"]; import dmprof as M, dmjeans as J, losdens as L
n, k, gm, how = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]; old = J.density
def dens(d, q):
    p, tab, de = old(d, q)
    if how == "old": return p, tab, de
    g, _ = L.counts(n, 16.5); p = L.fitden(g, q, np.r_[2.5, 4, 5, 6.5, 8, 10, 13, 17, 22, 28, 35, 43, 52, 62, 75, 95])[0]; s, sz = J.project(J.nu(p, J.rg, q.rJnow), tab.R.values); tab = tab.copy(); tab["sz"] = sz; return p, tab, de
J.density = dens; O, p, tab, pn = J.run(n, gmax=gm, k=k, verbose=False, steps=1500); a = O["darkfree"]; print(n, how, "k", k, "G <", gm, "chi2 stars %.1f/%d dark %.1f" % (O["stars"]["chi2"], O["ndata"], a["chi2"]), "M %.2e Md50 %.0f [%.0f, %.0f]" % (a["M"][1], a["Md50"][2] / 1e3, a["Md50"][1] / 1e3, a["Md50"][3] / 1e3), "beta %.2f" % a["beta"][1], "\n", p[["r", "n", "sr", "st", "mt", "sz", "dep"]].round(2).T.to_string(header=False), flush=True)
