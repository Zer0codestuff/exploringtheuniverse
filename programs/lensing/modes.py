"""Distinct minima of one event under a blend mode, visit noise fixed at its best value. modes.py ev mode"""
import sys, os, numpy as np
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import mc, ofit
def modes(ev, mode, g=np.random.default_rng(0)):
    D, S, m = mc.setup(ev); q0 = ofit.fit(D, S, 1, m, mode=mode)["q"]; L = []
    for s in (1, -1):
        for f in np.arange(12) * np.pi / 6:
            for pi in (.03, .1, .2, .4): p = ofit.fit(D, [[q0[0], q0[1], s * abs(q0[2]), f, np.log(pi)]], 1, m, mode=mode, nit=200); L.append(p)
    L.sort(key=lambda p: p["chi2"]); out = []
    for p in L:
        if all(abs(p["u0"] - r["u0"]) > .03 or abs(np.exp(p["q"][4]) - np.exp(r["q"][4])) > .015 for r in out) and p["chi2"] < L[0]["chi2"] + 25: out.append(p)
    return out, D, m
if __name__ == "__main__":
    for p in modes(sys.argv[1], float(sys.argv[2]))[0]: print(*["%s=%.3f" % (k, p[k]) for k in "chi2 co cg ca t0 tE u0 phi piE epiE thE ethE plx gs".split()], "M=%.2f" % (p["thE"] / 8.144 / p["piE"]))
