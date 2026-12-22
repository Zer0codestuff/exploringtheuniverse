"""Goal A, joint fit: line-of-sight likelihood plus proper motion moments with a free error factor. losjoint.py mock NAME seeds | real NAME [vk: fixed k]"""
import sys, os, json, numpy as np, pandas as pd, emcee; sys.path[:0] = ["programs/clusters/src"]; import losfit as F, dmjeans as J, dmprof as M; from scipy.optimize import minimize
PE = np.array([13, 17, 22, 28, 35, 43, 52, 62, 75, 95.]); K0, K1 = 1.15, 2.1
def pmprof(d, q, pn, dens):
    R = np.geomspace(10, 180, 40); sz = J.project(J.nu(pn, J.rg, q.rJnow), R)[1]; tab = pd.DataFrame(dict(R=R, sz=sz)); q = q.copy(); q["rJnow"] = 1.  # the shared profile() merges bins narrower than 5 percent of rJnow: switched off, the fixed edges are used
    return [J.profile(d, q, k, dens, tab, bins=PE) for k in (K0, K1)]
def fit(name, x, P, pn, nring=0, steps=2500, use=("los", "pm"), spr=.15, kfix=None):
    q = M.T.loc[name]; rt = q.rJnow; p, L, g0 = F.los_profile(x, nring=nring); ok = p.n >= 6; R1 = p.r.values[ok]; Lk = L[:, ok]; A2 = p.A2.values[ok]; lS = np.log(F.SG); dl = lS[1] - lS[0]; a, b = P; R2 = a.r.values; R = np.r_[R1, R2]; n1 = len(R1)
    mr = [z.sr.values ** 2 for z in P]; mt = [z.st.values ** 2 + z.mt.values ** 2 for z in P]; er = 2 * a.sr.values * np.hypot(a.esr, .02 * a.sr).values; et = np.hypot(2 * a.st * np.hypot(a.est, .02 * a.st), 2 * a.mt * a.est).values
    def lp(t):
        lm, ls, b0, lra, mc, md, k = t
        if abs(b0) > .9 or not 0 < lra < 5 or not 0 <= mc <= 3e5 or abs(lm - np.log(q.M)) > 1.2 or abs(md) > 6e6 or not 1 <= k <= 3: return -np.inf
        o = F.moments(pn, rt, np.exp(lm) * J.mstar(q, pn, np.exp(ls), rt) + mc + md * (np.minimum(J.rg, rt) / 50) ** 2, b0, np.exp(lra), R); r = -.5 * (ls / spr) ** 2 - .5 * (b0 / .3) ** 2 - .5 * ((lra - np.log(3 * q.rhm)) / .7) ** 2
        if "los" in use:
            s2 = o[0, :n1] - A2
            if not np.all(s2 > .4): return -np.inf
            u = np.clip((.5 * np.log(s2) - lS[0]) / dl, 0, len(lS) - 1.001); i = u.astype(int); f = u - i; h = np.arange(n1); r += (Lk[i, h] * (1 - f) + Lk[i + 1, h] * f).sum()
        if not np.all(np.isfinite(o)) or not np.all(o > 0): return -np.inf
        if "pm" in use: w = ((kfix or k) ** 2 - K0 ** 2) / (K1 ** 2 - K0 ** 2); r += -.5 * (((o[1, n1:] - mr[0] - w * (mr[1] - mr[0])) / er) ** 2 + ((o[2, n1:] - mt[0] - w * (mt[1] - mt[0])) / et) ** 2).sum()
        return r
    g = lambda t: -lp(t) if np.isfinite(lp(t)) else 1e9; x0 = np.array([np.log(q.M), 0, .05, np.log(3 * q.rhm), 3e4, 1e4, 1.5]); st = [.2, .1, .2, .3, 3e4, 1e5, .3]; sx = lambda x, s: np.vstack([x] + [x + np.eye(len(x))[i] * s[i] for i in range(len(x))]); op = dict(maxiter=9000, maxfev=9000, xatol=1e-3, fatol=1e-3)
    B = minimize(g, x0, method="Nelder-Mead", options=op | dict(initial_simplex=sx(x0, st))); y0 = np.delete(x0, 5); S = minimize(lambda t: g(np.insert(t, 5, 0.)), y0, method="Nelder-Mead", options=op | dict(initial_simplex=sx(y0, np.delete(st, 5))))
    rg = np.random.default_rng(1); e = emcee.EnsembleSampler(28, 7, lp); p0 = B.x + rg.normal(size=(28, 7)) * [.04, .04, .05, .1, 0, 3e4, 0]; p0[:, 4] = rg.uniform(1e3, 1.5e5, 28); p0[:, 6] = rg.uniform(1.1, 2, 28); e.run_mcmc(p0, steps); c = e.get_chain(discard=steps // 3, flat=True); return dict(Md=np.percentile(c[:, 5], [5, 16, 50, 84, 95]) / 1e3, d=2 * (S.fun - B.fun), Ms=np.exp(np.median(c[:, 0])), b0=np.median(c[:, 2]), k=np.median(c[:, 6]), S=S, chain=c, p=p)
def line(r): w = r["Md"]; return "Md50 %.0f [%.0f, %.0f] 90%% [%.0f, %.0f] 2dlnL %.1f M %.2e b0 %.2f k %.2f" % (w[2], w[1], w[3], w[0], w[4], r["d"], r["Ms"], r["b0"], r["k"])
if __name__ == "__main__":
    name = sys.argv[2]; q = M.T.loc[name]; pn = json.load(open(f"data/clusters/ocen/pn_{name}.json")); D = "data/clusters/ocen/"
    if sys.argv[1] == "real":
        d, _ = M.load(name, 18.); dens = J.density(d, q)[2]; P = pmprof(d, q, pn, dens); x = F.real(name); print(P[0][["r", "n", "sr", "st", "mt", "esr"]].round(2).T.to_string(header=False))
        for u in (("los", "pm"), ("pm",), ("los",)): print(name, u, line(fit(name, x, P, pn, 1, use=u)), flush=True)
    else:
        for s in sys.argv[3].split(","):
            f = D + f"mock/{name}_{s}"; P = pmprof(pd.read_parquet(f + "_pm.parquet"), q, pn, 1e-9); x = pd.read_parquet(f + ".parquet"); K = json.load(open(f + ".key"))
            for u in (("los", "pm"), ("pm",)): r = fit(name, x, P, pn, 0, use=u); print(s, "+".join(u), "true %.0f k %.2f |" % (K["Md50"] / 1e3, K["k"]), line(r), flush=True)
