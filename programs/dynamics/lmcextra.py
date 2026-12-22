"""How compact may the birthplace be? Does the result depend on the surroundings of the SMC? What does the HST centre allow?"""
import os; os.environ.setdefault("NUMBA_NUM_THREADS", "4")
import sys, numpy as np; H = "nodes/lmc-hypervelocity-stars-from-disc"; sys.path.insert(0, H + "/lib")
import lmcsim as L, model as M
st = M.sample(); runs = M.Runs(st, M.dust()); ref = None; HST = dict(cen=(78.76, -69.19), pm=(1.910, .229))
def go(nm, seed=5, **kw):
    f = M.Fit(L.Sim(**kw), st, runs, n=400000, seed=seed); w, l = f.fit(); a, up = f.limit(f.C[0]); print("%-34s -2lnL %.1f | supply %.1f | classes %s SMC %.0f | centre %.0f, < %.1f, needed %.0f, gain %.1f" % (nm, l, (w[:5] * f.rate).sum(), w[:5].round(0).tolist(), w[5], a, up, f.need, f.gain), flush=True)
for r in (.3, .5, .7, 1., 1.5): go(f"disc scale {r} kpc", RD=r)
for r in (.5, 1.): go(f"disc scale {r} kpc, HST centre", RD=r, **HST)
go("disc 1.0, other random seed", seed=9, RD=1.)
for m in (10., 14.): M.SMC = m; go(f"SMC mask {m} deg"); go(f"SMC mask {m} deg, HST centre", **HST)
