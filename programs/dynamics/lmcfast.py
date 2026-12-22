"""Plain counts of fast outward stars near the LMC against a central source that made the survey stars"""
import os, sys; os.environ["NUMBA_NUM_THREADS"] = "3"; H = "nodes/lmc-hypervelocity-stars-from-disc"; sys.path.insert(0, H + "/lib"); import numpy as np, pandas as pd, lmcsim as L, model as M, direct as X
from scipy.stats import poisson; from scipy.optimize import brentq
g = np.random.default_rng(8); st = M.sample(); runs = M.Runs(st, M.dust()); F = {k: st[st.field == k] for k in ("lmc", "mir")}; V = {k: X.vectors(d) for k, d in F.items()}; S = {k: X.smcdist(v[0]) for k, v in V.items()}
def ul(n, b): return brentq(lambda s: poisson.cdf(n, s + b) / poisson.cdf(n, b) - .05, 0, 200)
for nm, kw in {"Gaia": {}, "HST+v": dict(cen=(80.05, -69.30), pm=(1.891, .328)), "HST": dict(cen=(78.76, -69.19), pm=(1.910, .229))}.items():
    c = X.Centre(**kw); s = L.Sim(**kw)
    for law in ((500, 1200, -1), (400, 1500, -3), (437, 537, 0), (300, 700, 0)):
        d, sv = runs(s, "centre", *law[:2], 400000, g, pw=law[2]); d = d[(d.bp_rp < .03) & d.G.between(12.5, 19.5) & (d.ds > 7)]; t, v, f = c.angles(*X.vectors(d)); out = []
        for lo, ph in ((350, 10), (400, 10), (400, 20), (450, 10), (500, 10)):
            q = lambda t, v, f: (t > 4) & (t < 30) & (v > lo) & (v < 1500) & (np.abs(f) < ph); a, b = (int((q(*c.angles(*V[k])) & (S[k] > 7)).sum()) for k in ("lmc", "mir")); e = 9.5 / len(sv) * .92 * q(t, v, f); ll = d.m.between(2.5, 4.2).values; out.append("v>%d phi<%d: LMC %d mirror %d, needed %.0f (%.0f)" % (lo, ph, a, b, e.sum(), e[ll].sum()))
        print(nm, law, "| " + " | ".join(out), flush=True)
