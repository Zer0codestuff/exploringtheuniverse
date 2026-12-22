"""Goal 1, physics: (1) share of first generation stars (Milone+ 2017) against mass as predictor; (2) exposure X = n t needed on both sides of the step from the three-body runs."""
import sys, re, glob, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import ocstep as S, ocfit as Q, b1read as B1; from scipy.optimize import minimize; from scipy.stats import poisson, gamma, spearmanr
def milone():
    t = open("data/clusters/lit/milone17/paper9.tex", errors="ignore").read(); O = {}
    for l in t.split("\n"):
        m = re.match(r"\s*NGC\\,(\d+)\s*&(.*)", l); q = re.findall(r"([-\d.]+)\s*\$\\pm\$\s*([\d.]+)", l)
        if m and len(q) == 5: O["NGC_" + m.group(1).lstrip("0")] = float(q[4][0])
    return pd.Series(O)
if __name__ == "__main__":
    o, g, rf = S.tables(); g["exp"] = g.ec * rf; g["f1"] = g.name.str.replace("NGC_0", "NGC_").map(milone()); h = g[g.f1.notna()]; print("clusters with f1", len(h), "found", h.kc.sum(), "expected", h.exp.sum().round(1))
    L = lambda r, z: poisson.logpmf(z.kc, z.exp * np.maximum(r, 1e-4) + z.bc).sum(); mn = lambda f, x: min((minimize(f, y, method="Nelder-Mead") for y in x), key=lambda r: r.fun)
    print("constant", -L(h.kc.sum() / h.exp.sum(), h)); r = mn(lambda p: -L(p[0] * h.f1 + p[1] * (1 - h.f1), h) + 1e3 * (min(p[0], 0) ** 2 + min(p[1], 0) ** 2), [[.4, .05], [1, .01]]); print("mix f1 R1 + (1-f1) R2:", r.x.round(3), r.fun)
    r = mn(lambda p: -L(np.exp(p[0]) * h.f1 ** p[1], h), [[0, 2], [-1, 1]]); print("power of f1:", np.exp(r.x[0]).round(2), r.x[1].round(2), r.fun)
    for s in (2e5, 4.2e5, 5e5): a = h.mini < s; k = h[a], h[~a]; R = [z.kc.sum() / z.exp.sum() for z in k]; print(f"mass step at {s:.0e}:", np.round(R, 3), -L(np.where(a, *R), h))
    r = mn(lambda p: -L(np.exp(p[0]) * (h.mini / 1e6) ** p[1], h), [[-2, 0], [-2, -1]]); print("power of Mini", np.exp(r.x[0]).round(3), r.x[1].round(2), r.fun); x = h[h.name != "NGC_6838"]; r = mn(lambda p: -L_(p) if 0 else -(poisson.logpmf(x.kc, x.exp * np.exp(p[0]) * x.f1 ** p[1] + x.bc).sum()), [[0, 2], [-1, 1]]); print("without M71: constant", -L(x.kc.sum() / x.exp.sum(), x), "power of f1", r.x.round(2), r.fun)
    print(h[h.exp > 2].sort_values("f1")[["name", "f1", "mini", "kc", "exp"]].round(2).to_string(index=False))
    # exposure
    m71 = g[g.name == "NGC_6838"].iloc[0]; lo = gamma.ppf(.05, m71.kc) / m71.exp; e = g[g.mini.between(2e5, 3.5e5)]; hi = gamma.ppf(.95, e.kc.sum() + 1) / e.exp.sum(); print(f"M71 keeps at least {lo:.2f} (95%), 2.0 to 3.5e5 Msun keep at most {hi:.2f}")
    X = np.geomspace(1e12, 1e15, 61); 
    for f in sorted(glob.glob("data/clusters/b1/s*.parquet"), key=lambda s: float(s.split("/s")[-1].split("_")[0])): O, N = B1.read(f, X); k = 1 / O[:, 0]; a, b = np.interp(-lo, -k, X), np.interp(-hi, -k, X); print(f.split("/")[-1], f"X(M71) < {a:.1e}, X(next) > {b:.1e}, factor {b/a:.1f}, needs X ~ M^{np.log(b/a)/np.log(e.mini.median()/m71.mini):.1f}")
