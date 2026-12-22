"""Goal A: dispersion profile from line-of-sight velocities and Jeans fit with a central mass and a dark mass Md50 (r/50 pc)^2.
losfit.py mock NAME seeds | losfit.py real NAME   (real only after the mocks: protocol in LOG.md)"""
import sys, os, json, numpy as np, pandas as pd, emcee; sys.path[:0] = ["programs/clusters/src"]; import dmjeans as J, dmprof as M, losdens
from numba import njit; from scipy.optimize import minimize
EDGE = np.array([10, 13, 17, 22, 28, 35, 43, 52, 62, 75.]); SG = np.geomspace(.6, 25, 160)
@njit(cache=True, fastmath=True)
def proj(v, g, be, I, R, rmax, l0, dl):                                    # second moments: line of sight, radial, tangential
    n = len(v); s2 = np.zeros(n); c = 0.
    for i in range(n - 2, -1, -1): r0, r1 = np.exp(l0 + i * dl), np.exp(l0 + (i + 1) * dl); c += .5 * (I[i] * v[i] * g[i] + I[i + 1] * v[i + 1] * g[i + 1]) * (r1 - r0); s2[i] = c / I[i]
    o = np.zeros((3, len(R))); m = 120
    for k in range(len(R)):
        N = 0.
        for h in range(m):
            u = (h + .5) / m; z = u * u * rmax; w = 2 * u; r2 = R[k] ** 2 + z * z; x = (.5 * np.log(r2) - l0) / dl; i = int(x)
            if i >= n - 1: break
            f = x - i; V = s2[i] * (1 - f) + s2[i + 1] * f; B = be[i] * (1 - f) + be[i + 1] * f; q = R[k] ** 2 / r2; N += w * (v[i] * (1 - f) + v[i + 1] * f); o[0, k] += w * V * (1 - B * q); o[1, k] += w * V * (1 - B + B * q); o[2, k] += w * V * (1 - B)
        o[:, k] /= N
    return o
def moments(pn, rt, Menc, b0, ra, R): v = J.nu(pn, J.rg, rt) + 1e-30; return proj(v, J.G * Menc / J.rg ** 2, b0 * J.rg ** 2 / (J.rg ** 2 + ra ** 2), (J.rg ** 2 + ra ** 2) ** b0, R, 1.6 * rt, J.LG[0], J.LG[1] - J.LG[0])
def los_profile(x, edge=EDGE, nring=1, win=40.):
    """x: r, ph, v, e of members. Common mean and axis, rotation amplitude per bin; returns lnL of the second moment per bin"""
    x = x[x.r.between(edge[0], edge[-1]) & (x.v.abs() < win)]; j = np.digitize(x.r, edge) - 1; nb = len(edge) - 1; v, e, ph = x.v.values, x.e.values, x.ph.values; nj = np.bincount(j, minlength=nb); fe = (nring + .3) / 120 * 80 / max(len(x), 1); lf = np.log(fe / 80)
    def ll(v0, p0, A, s2): d = v - v0 - A[j] * np.sin(ph - p0); S = s2[j] + e * e; return np.bincount(j, np.logaddexp(np.log1p(-fe) - .5 * (np.log(2 * np.pi * S) + d * d / S), lf), nb)
    f = lambda t: -ll(t[0], t[1], t[2:2 + nb], np.exp(2 * t[2 + nb:])).sum() + .5 * (t[2:2 + nb] ** 2).sum() / 64; b = min((minimize(f, np.r_[0, p0, np.ones(nb) * 2, np.ones(nb) * np.log(8)], method="L-BFGS-B") for p0 in (0, 1.6, 3.1, 4.7)), key=lambda z: z.fun); A = b.x[2:2 + nb]
    eA = np.sqrt(2 / np.maximum(nj, 1)) * np.exp(b.x[2 + nb:]); A2 = np.maximum(A ** 2 - eA ** 2, 0) / 2                                      # rotation power without the noise bias
    L = np.array([ll(b.x[0], b.x[1], A, np.full(nb, max(s, 0.) ** 2)) for s in SG]); L -= L.max(0); w = np.exp(L); w /= w.sum(0); m = (w * SG[:, None]).sum(0); sd = np.sqrt((w * (SG[:, None] - m) ** 2).sum(0))
    return pd.DataFrame(dict(r=pd.Series(x.r.values).groupby(j).median().reindex(range(nb)).values, n=nj, s=m * np.sqrt(nj / np.maximum(nj - 1, 1)), es=sd, A=A, A2=A2)), L, b.x[:2]
def fit(name, x, pn=None, rt=None, steps=2500, nring=1, edge=EDGE, spr=.15, sb=.3, extra=None, prt=False):
    q = M.T.loc[name]; rt = rt or q.rJnow; p, L, g0 = los_profile(x, edge, nring); ok = p.n >= 6; R = p.r.values[ok]; Lk = L[:, ok]; A2 = p.A2.values[ok]; lS = np.log(SG); dl = lS[1] - lS[0]
    def lp(t):
        lm, ls, b0, lra, mc, md = t[:6]
        if abs(b0) > .9 or not 0 < lra < 5 or not 0 <= mc <= 3e5 or abs(lm - np.log(q.M)) > 1.2 or abs(md) > 6e6: return -np.inf
        Me = np.exp(lm) * J.mstar(q, pn, np.exp(ls), rt) + mc + md * (np.minimum(J.rg, rt) / 50) ** 2
        o = moments(pn, rt, Me, b0, np.exp(lra), R); s2 = o[0] - A2
        if not np.all(s2 > .4): return -np.inf
        u = np.clip((.5 * np.log(s2) - lS[0]) / dl, 0, len(SG) - 1.001); i = u.astype(int); f = u - i; k = np.arange(len(R)); r = (Lk[i, k] * (1 - f) + Lk[i + 1, k] * f).sum() - .5 * (ls / spr) ** 2 - .5 * (b0 / sb) ** 2 - .5 * ((lra - np.log(3 * q.rhm)) / .7) ** 2
        return r + (extra(t, o, R) if extra else 0)
    f = lambda t: -lp(t) if np.isfinite(lp(t)) else 1e9; O = {}
    for kind in ("stars", "dark"):
        h = (lambda t: f(np.r_[t, 0.])) if kind == "stars" else f; x0 = [np.log(q.M), 0, .05, np.log(3 * q.rhm), 3e4] + ([] if kind == "stars" else [1e4]); st = [.2, .1, .2, .3, 3e4, 1e5][:len(x0)]; r = min((minimize(h, np.array(x0) + d, method="Nelder-Mead", options=dict(maxiter=8000, maxfev=8000, xatol=1e-3, fatol=1e-3, initial_simplex=np.vstack([x0] + [np.array(x0) + np.eye(len(x0))[i] * st[i] for i in range(len(x0))]))) for d in (0, .01)), key=lambda z: z.fun); O[kind] = r
    e = emcee.EnsembleSampler(28, 6, lp); rg = np.random.default_rng(1); p0 = np.array(O["dark"].x) + rg.normal(size=(28, 6)) * [.05, .05, .05, .1, 2e3, 3e4]; p0[:, 4] = rg.uniform(1e3, 1.5e5, 28); e.run_mcmc(p0, steps); c = e.get_chain(discard=steps // 3, flat=True); w = np.percentile(c[:, 5], [5, 16, 50, 84, 95]); k = O["stars"].x; mod = moments(pn, rt, np.exp(k[0]) * J.mstar(q, pn, np.exp(k[1]), rt) + k[4], k[2], np.exp(k[3]), R)[0]
    return dict(Md=w, dl=O["stars"].fun - O["dark"].fun, Ms=np.exp(np.median(c[:, 0])), Mstars=np.exp(k[0]), b0=np.median(c[:, 2]), p=p, mod=np.sqrt(np.maximum(mod - A2, 0)), goodness=2 * O["stars"].fun, chain=c, best=O["dark"].x)
def real(name, srcs=None):
    x = pd.read_parquet(f"data/clusters/ocen/los_{name}.parquet"); x = x[x.member & ~x["var"] & (x.e < 4)]; return x if srcs is None else x[x.src.isin(srcs)]
if __name__ == "__main__":
    name = sys.argv[2]; q = M.T.loc[name]; pn = json.load(open(f"data/clusters/ocen/pn_{name}.json"))
    if sys.argv[1] == "real":
        r = fit(name, real(name), pn, nring=1); w = r["Md"] / 1e3; print(name, "\n", r["p"].round(2).T.to_string(header=False), "\n stars-only model", r["mod"].round(1).tolist(), "\n Md50 %.0f [%.0f, %.0f] 90%% [%.0f, %.0f]  2dlnL %.1f  M stars-only %.2e, with dark %.2e b0 %.2f" % (w[2], w[1], w[3], w[0], w[4], 2 * r["dl"], r["Mstars"], r["Ms"], r["b0"])); sys.exit()
    for s in sys.argv[3].split(","):
        x = pd.read_parquet(f"data/clusters/ocen/mock/{name}_{s}.parquet"); r = fit(name, x, pn, nring=0); w = r["Md"] / 1e3; key = json.load(open(f"data/clusters/ocen/mock/{name}_{s}.key")) if "OPEN" in os.environ else {}
        print(s, name, "s", r["p"].s.round(1).tolist(), "Md50 %.0f [%.0f, %.0f] 90%% [%.0f, %.0f]  2dlnL %.1f  M %.2e b0 %.2f" % (w[2], w[1], w[3], w[0], w[4], 2 * r["dl"], r["Ms"], r["b0"]), key, flush=True)
