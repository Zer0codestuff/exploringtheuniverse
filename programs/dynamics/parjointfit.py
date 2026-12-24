"""Goal G: recipes against separations (8 bins, 15% free error) AND the masses of the younger star of the 80 pairs inside 2.85 AU (chains; model smeared by 0.03 Msun, free zero point -0.02 +- 0.02). Also the order-preserving map and the map "contact inside x AU only". -> jointfit.out"""
import sys, itertools; sys.path[:0] = ["programs/dynamics", "."]; import os, numpy as np, pandas as pd, dwdrecipe as W0; BO = float(os.environ.get("BOOST", "1")); _a = W0.agb; W0.agb = lambda m, M: BO * _a(m, M)      # radius on the asymptotic branch times BOOST (thermal pulses, other stellar models)
import parfinal as F, parfinal2 as F2, parmodel as P; m = F2.m; X = np.arange(.2, 1.345, .01); xc = X[:-1] + .005 if False else (X + np.r_[X[1:], X[-1] + .01]) / 2; CH = {}
def younger(i): c = pd.read_parquet(f"data/dynamics/dwd/mass/{i}.parquet"); return np.where(c.tb < c.tf, c.mb, c.mf)
MB = [.1, .35, .85, 2.85]; Lc = np.array([np.histogram(younger(i), np.r_[X, X[-1] + .01])[0] for i in m.source_id]).astype(float); Lc = Lc / Lc.sum(1, keepdims=True) + 1e-4; IG = [np.where(m.a.between(a, b))[0] for a, b in zip(MB[:-1], MB[1:])]; ZP = np.arange(-.06, .031, .01); K = {z: np.exp(-.5 * ((X[:, None] + z - X[None]) / .03)**2) for z in ZP}
for z in K: K[z] /= np.maximum(K[z].sum(1, keepdims=True), 1e-9)
def h(v): return np.histogram(np.clip(v, .201, 1.33), np.r_[X, X[-1] + .01])[0].astype(float)
def mass2(mc, af):
    """-2 ln L of the masses, best zero point; groups without model stars get a flat law"""
    H = [h(mc[(af > a) & (af < b)]) for a, b in zip(MB[:-1], MB[1:])]; b = 1e9
    for z in ZP: v = -2 * sum(np.log(Lc[j] @ ((x @ K[z]) / x.sum() * .97 + .03 / len(X))).sum() if x.sum() > 20 else np.log(Lc[j].mean(1)).sum() for x, j in zip(H, IG)) + ((z + .02) / .02)**2; b = min(b, v)
    return b
if __name__ == "__main__":
    np.set_printoptions(precision=2, suppress=True, linewidth=180); B = 0
    for j in IG: B += min(-2 * np.log(Lc[j] @ (lambda d: d / d.sum() * .97 + .03 / len(X))(np.exp(-.5 * ((X - mu) / s)**2))).sum() for mu in np.arange(.44, .6, .01) for s in (.03, .05, .07))
    print("masses: free Gaussian in each range = 0 (reference)"); R = {}
    for V, my, sh, rad, wi in itertools.product("A", F2.DY, (.7, 1., 1.4), (1., 1.4), (0., .3, .6)):
        F.g = np.random.default_rng(11); s = F.setup(*F.parents(V), F2.DY[my], sh, rad, wi); mf = np.where(s["no"], P.ifmr(s["Mg0"]), s["mc"])
        def one(name, rec, p, qc=None):
            af = F.final(s, rec, p, qc); L = F.dens(s, af); d = F2.dev(F.n, L[None])[0][0]; mm = mass2(mf, af) - B
            if d + mm < R.get(name, (1e9,))[0]: R[name] = (d + mm, d, mm, p, qc, (V, my, sh, rad, wi), (L * F.RC).round(1), [round(float(np.median(mf[(af > a) & (af < b)])), 2) if ((af > a) & (af < b)).sum() > 20 else None for a, b in zip(MB[:-1], MB[1:])])
        for p in F2.AL: one("alpha", "alpha", p)
        for p in np.arange(1., 2.41, .1): one("gamma", "gamma", p)
        for p in (1., .85, .7, .55, .4, .3): one("stable", "stable", p)
        for q in np.arange(1., 4.1, .5):
            for p in F2.AL: one("two channels, alpha lambda %s" % ("up to 1" if p <= 1 else "above 1"), "mix", p, q)
    for k, v in R.items(): print("%-34s total %.1f = separations %.1f + masses %.1f | parameter %.2f qc %s %s | model counts %s | younger %s" % (k, *v[:3], v[3], v[4], v[5], v[6], v[7]))
