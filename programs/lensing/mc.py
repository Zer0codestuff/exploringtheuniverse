"""Posterior of one event under a blend mode (see ofit.fit). mc.py ev|source_id mode [nstep]
Flat priors in t0, ln tE, u0, piE_E, piE_N; linear parameters (fluxes, astrometry, theta_E > 0, blend offset) profiled with the theta_E scatter added back. Errors of each data set scaled so that the best blend model has reduced chi2 of 1 (never reduced below the input)."""
import sys, os, numpy as np, pandas as pd, emcee
from numba import njit
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import ofit, variants
from scan import qr
def setup(ev):
    """Visit noise sv from its maximum-likelihood value under the free-blend model with deflection."""
    import mlsv; A, S = mlsv.args(ev); m = mlsv.masks(A, S); L, sv, p, D = mlsv.prof(A, S, 0., 1, m=m); print(ev, "sv %.2f mas" % sv); return D, S + [p["q"]], m
def arrays(D, m, sc):
    o = tuple(np.ascontiguousarray(z[m["o"]]) for z in D["O"]); g = tuple(np.ascontiguousarray(z[m["g"]]) for z in D["G"]); v = tuple(np.ascontiguousarray(z[m["a"]]) for z in D["V"]); o = (o[0], o[1], o[2] / m["so"][o[5]] / sc[0], o[3], o[4], o[5]); g = (g[0], g[1], g[2] / m["sg"] / sc[1], g[3], g[4])
    w = np.ascontiguousarray(D["W"][m["a"]]) / sc[2]; X = np.ascontiguousarray(D["X"][:, m["a"]]); n = len(w); Q = qr(X, w, np.ones(n, bool), n, 5); yp = D["y"][m["a"]] * w
    for a in range(5): yp = yp - (Q[a] @ yp) * Q[a]
    return v, Q, yp, w, o, g
def sample(ev, mode, nstep=3000, seed=1):
    D, S, m = setup(ev); b = ofit.fit(D, S, 1, m, mode=0.); sc = [max(1, np.sqrt(b[c] / max(b[n] - k, 1))) if b[n] else 1. for c, n, k in (("co", "nO", 7), ("cg", "nG", 2), ("ca", "nA", 8))]; p = ofit.fit(D, S + [b["q"]], 1, m, mode=mode); A = arrays(D, m, sc); N = len(A[4][0]) + len(A[5][0]) + len(A[3])
    def lp(x):
        if not (-9 < x[0] < 7 and np.log(.02) < x[1] < np.log(8) and abs(x[2]) < 4): return -np.inf, 0, 0, 0, 0, 0, 0
        pi = np.hypot(x[3], x[4]); q = np.array([x[0], x[1], x[2], np.arctan2(x[3], x[4]), np.log(max(pi, 1e-4))]); r = np.empty(N); vm = np.zeros(3); vm[2] = mode; f = ofit.res(q, *A, 1., r, vm); c = (r * r).sum()
        if not np.isfinite(c): return -np.inf, 0, 0, 0, 0, 0, 0
        return -.5 * c, f[4], f[5], f[0] / (f[0] + f[1]), f[2] / (f[2] + f[3] + 1e-30), vm[0], vm[1]
    q = p["q"]; x0 = np.array([q[0], q[1], q[2], np.exp(q[4]) * np.sin(q[3]), np.exp(q[4]) * np.cos(q[3])]); g = np.random.default_rng(seed); W0 = x0 + g.normal(size=(32, 5)) * np.array([1e-3, .02, .02, .01, .01]); W0[::2] *= np.array([1, 1, -1, 1, 1]) if abs(x0[2]) > .05 else 1.
    s = emcee.EnsembleSampler(32, 5, lp, blobs_dtype=[(k, float) for k in ("th", "eth", "fs", "gs", "vE", "vN")], moves=[(emcee.moves.StretchMove(), .5), (emcee.moves.DEMove(), .4), (emcee.moves.DESnookerMove(), .1)]); s.random_state = np.random.RandomState(seed).get_state(); s.run_mcmc(W0, nstep); k = nstep // 3; X = s.get_chain(discard=k, thin=10, flat=True); B = s.get_blobs(discard=k, thin=10, flat=True)
    from scipy.stats import truncnorm
    th = truncnorm.rvs((0 - B["th"]) / B["eth"], np.inf, loc=B["th"], scale=B["eth"], random_state=seed); pi = np.hypot(X[:, 3], X[:, 4]); d = pd.DataFrame(dict(t0=X[:, 0], tE=np.exp(X[:, 1]) * 365.25, u0=X[:, 2], piE=pi, thE=th, M=th / 8.144 / pi, fsO=B["fs"], fsG=B["gs"], vimE=B["vE"], vimN=B["vN"])); d["pirel"] = d.thE * d.piE; d["mu"] = d.thE / d.tE * 365.25
    try: tau = s.get_autocorr_time(tol=0).max()
    except Exception: tau = np.nan
    return d, dict(chi2=-2 * s.get_log_prob(discard=k, flat=True).max(), chi2_fit=p["chi2"], sc=sc, tau=tau, acc=s.acceptance_fraction.mean(), plx=p["plx"], q=q)
if __name__ == "__main__":
    ev, mode = sys.argv[1], float(sys.argv[2]); d, i = sample(ev, mode, int(sys.argv[3]) if len(sys.argv) > 3 else 3000); os.makedirs(R + "/data/ogle/mc", exist_ok=True); d.to_parquet(f"{R}/data/ogle/mc/{ev}_{int(mode)}.parquet"); q = d.quantile([.025, .16, .5, .84, .975]); print(ev, "mode", int(mode), "chi2 %.1f" % i["chi2"], "scales", np.round(i["sc"], 2), "tau %.0f acc %.2f plx %.3f" % (i["tau"], i["acc"], i["plx"])); print(q.round(4).to_string()); print("P(M>3) = %.3f  P(M>5) = %.3f" % ((d.M > 3).mean(), (d.M > 5).mean()))
