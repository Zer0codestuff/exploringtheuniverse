"""Nested sampling posterior (multi-modal safe) of one event under a blend mode: nest.py ev|source_id mode [nlive]. Replaces mc.py, whose walkers do not mix between the u0 > 0 and u0 < 0 solutions.
Flat priors: t0 within 0.25 yr and ln tE within 1 of the best fit, u0 in +-2 (+-5 when the best fit has |u0| > 1.2), piE_E and piE_N in +-1. theta_E (flat, positive) and the blend offset (normal prior, 200 mas) are marginalised analytically, fluxes and the five astrometric terms profiled. Errors scaled to reduced chi2 >= 1, visit noise at its best value."""
import sys, os, numpy as np, pandas as pd
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import mc, ofit
def sample(ev, mode, nlive=500, seed=1):
    import dynesty; from scipy.stats import truncnorm
    D, S, m = mc.setup(ev); b = ofit.fit(D, S, 1, m, mode=0.); sc = [max(1, np.sqrt(b[c] / max(b[n] - k, 1))) if b[n] else 1. for c, n, k in (("co", "nO", 7), ("cg", "nG", 2), ("ca", "nA", 8))]; p = ofit.fit(D, S + [b["q"]], 1, m, mode=mode); A = mc.arrays(D, m, sc); N = len(A[4][0]) + len(A[5][0]) + len(A[3]); q0 = p["q"]; UM = 2. if abs(q0[2]) < 1.2 else 5.                 # prior half width of u0, wider for weak events
    def pt(u): return np.array([q0[0] + .5 * (u[0] - .5), q0[1] + 2 * (u[1] - .5), 2 * UM * (u[2] - .5), 2 * u[3] - 1, 2 * u[4] - 1])
    def ll(x):
        q = np.array([x[0], x[1], x[2], np.arctan2(x[3], x[4]), np.log(max(np.hypot(x[3], x[4]), 1e-4))]); r = np.empty(N); vm = np.zeros(4); vm[2] = mode; f = ofit.res(q, *A, 1., r, vm); c = (r * r).sum(); return (-.5 * c + vm[3], np.array([f[4], f[5], f[0] / (f[0] + f[1]), f[2] / (f[2] + f[3] + 1e-30), vm[0], vm[1]])) if np.isfinite(c) else (-1e10, np.zeros(6))
    s = dynesty.NestedSampler(ll, pt, 5, nlive=nlive, sample="rwalk", walks=40, bound="multi", blob=True, rstate=np.random.default_rng(seed)); s.run_nested(dlogz=.1, print_progress=False); r = s.results; g = np.random.default_rng(seed); w = np.exp(r.logwt - r.logz[-1]); i = g.choice(len(w), 20000, p=w / w.sum()); X = r.samples[i]; B = r.blob[i]
    th = truncnorm.rvs((0 - B[:, 0]) / B[:, 1], np.inf, loc=B[:, 0], scale=B[:, 1], random_state=seed); pi = np.hypot(X[:, 3], X[:, 4]); d = pd.DataFrame(dict(t0=X[:, 0], tE=np.exp(X[:, 1]) * 365.25, u0=X[:, 2], piE=pi, thE=th, M=th / 8.144 / pi, fsO=B[:, 2], fsG=B[:, 3], vimE=B[:, 4], vimN=B[:, 5], lnL=r.logl[i], pE=X[:, 3], pN=X[:, 4])); d["pirel"] = d.thE * d.piE; d["mu"] = d.thE / d.tE * 365.25; return d, dict(logz=r.logz[-1], elogz=r.logzerr[-1], sc=sc)
if __name__ == "__main__":
    ev, mode = sys.argv[1], float(sys.argv[2]); d, i = sample(ev, mode, int(sys.argv[3]) if len(sys.argv) > 3 else 500); os.makedirs(R + "/data/ogle/nest", exist_ok=True); tag = "_pub" if os.environ.get("PUB") == "1" else ""; d.to_parquet(f"{R}/data/ogle/nest/{ev}_{int(mode)}{tag}.parquet")
    print(ev, "mode", int(mode), "lnZ %.1f +- %.1f" % (i["logz"], i["elogz"]), "scales", np.round(i["sc"], 2)); print(d.quantile([.025, .16, .5, .84, .975]).round(3).to_string()); neg = d.u0 < 0
    for n, z in (("u0<0", d[neg]), ("u0>0", d[~neg])): print(n, "weight %.3f" % (len(z) / len(d)), "M", np.round(z.M.quantile([.16, .5, .84]).values, 2) if len(z) > 20 else "", "max lnL %.1f" % z.lnL.max() if len(z) else "")
    print("P(M>1.4) %.4f P(M>3) %.4f P(M>5) %.4f" % ((d.M > 1.4).mean(), (d.M > 3).mean(), (d.M > 5).mean()))
