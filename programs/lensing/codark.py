"""Limit on dark matter in compact objects of 1e7.5 to 1e11 solar masses from the number of tight quasar pairs. Point lenses of one mass, constant comoving density, real redshifts and magnitudes of the quasars.
Plan frozen in LOG.md (2026-12-24). usage: codark.py [draws] -> data/lensing/qso/codark.csv, .out"""
import sys; sys.path.insert(0, "programs/lensing"); import numpy as np, pandas as pd; from scipy.stats import poisson; from scipy.optimize import brentq; from astropy.cosmology import Planck18 as C; from lenscast import counts
D = "data/lensing/qso/"; n = int(sys.argv[1]) if len(sys.argv) > 1 else 400000; R = np.random.default_rng(11); UM = 4.; c = 299792.458; AS = 206264.806
S = pd.read_parquet(D + "S.parquet", columns=["G", "z"]); W = pd.read_parquet(D + "parentw.parquet", columns=["G", "z"]); W = W[W.z > .8]
zg = np.linspace(0, 7, 3000); dc = C.comoving_distance(zg).value; Odm = C.Odm0; rho = 1.05371e-5 * 0 + C.critical_density0.to("Msun/Mpc3").value * Odm     # dark matter, solar masses per comoving Mpc3
def tau_exact(z):      # optical depth (u < 1) for f = 1: sum over shells
    x = np.linspace(1e-4, z, 4000); Dl = np.interp(x, zg, dc) / (1 + x); Ds = np.interp(z, zg, dc) / (1 + z); Dls = (np.interp(z, zg, dc) - np.interp(x, zg, dc)) / (1 + z); return np.trapezoid(1.5 * Odm * (C.H0.value / c) * (1 + x) ** 2 / np.sqrt(C.efunc(x) ** 2) * Dl * Dls / Ds, x)
def draw(P, N):
    """one lens per draw inside u < UM of a random quasar; weight = expected number of lenses per quasar for f = 1 (independent of the lens mass)"""
    j = R.integers(len(P), size=n); z, G = P.z.values[j].clip(.8, 6.5), P.G.values[j]; X = np.interp(z, zg, dc); x = R.random(n); chi = x * X; zl = np.interp(chi, dc, zg); u = UM * np.sqrt(R.random(n))
    t2 = 4 * 4.30091e-9 / c ** 2 * (1 - x) / chi * (1 + zl)       # theta_E^2 / M in rad^2 per solar mass: 4G/c2 * Dls/(Dl Ds), angular diameter distances
    w = rho * X * chi ** 2 * np.pi * UM ** 2 * t2                 # n0 * dV_comoving inside the cone, times M cancels: per solar mass
    r = np.sqrt(u * u + 4); mt = (u * u + 2) / (u * r); share = .5 * (1 - 1 / mt); return dict(z=z, G=G, zl=zl, u=u, w=w / n * N, t=np.sqrt(t2) * AS * 1000 * r, mt=mt, share=share)
def feat(D_, f, G):
    x, y, g = (np.asarray(D_) - 130) / 50, (np.asarray(f) - .35) / .1, (np.asarray(G) - 19) / .7; return np.c_[np.ones(len(x)), x, x * x, x ** 3, y, y * y, g, g * g, x * g, x * y]
class Eff:
    """logistic model of the end-to-end chance (paireff.csv): measured separation 60 to 200 mas, share > 0.2, all rules"""
    def __init__(s, d, lo=60, hi=200, boot=None):
        k = d.D.between(lo - 25, hi + 40) & (d.f > .12); d = d[k]; ok = (d.amp > .5) & (d.pair > 150) & (d.pair - d.blur > 50) & (d.rchi < 2) & d.sep.between(lo, hi) & (d.fit_f > .2)
        from scipy.optimize import minimize
        if boot is not None: ids = boot.choice(d.source_id.unique(), d.source_id.nunique()); j = np.concatenate([np.flatnonzero(d.source_id.values == q) for q in ids]); d, ok = d.iloc[j], ok.iloc[j]
        s.edge = (lo, hi); y = ok.values.astype(float); inw = d.D.between(lo, hi).values & (d.f.values > .2); d, y = d[inw], y[inw]; X = feat(d.D, d.f, d.G); nll = lambda b: np.logaddexp(0, X @ b).sum() - (y * (X @ b)).sum() + .05 * (b[1:] ** 2).sum()
        s.b = minimize(nll, np.zeros(X.shape[1])).x; s.n, s.mean = len(y), y.mean(); s.d, s.y = d, y
    def __call__(s, D_, f, G): return np.where((D_ > s.edge[0]) & (D_ < s.edge[1]) & (f > .2), 1 / (1 + np.exp(-np.clip(feat(D_, f, np.clip(G, 17.4, 20)) @ s.b, -30, 30))), 0)
def upper(N, sig=.30, cl=.95):
    """largest mean allowed when the predicted mean has a lognormal error sig (marginalised)"""
    e = np.exp(sig * np.linspace(-4, 4, 161)); w = np.exp(-.5 * np.linspace(-4, 4, 161) ** 2); w /= w.sum(); return brentq(lambda m: (w * poisson.cdf(N, m * e)).sum() - (1 - cl), .01, 1000)
if __name__ == "__main__":
    for z in (1., 2., 3.): print("optical depth, f = 1, source at", z, round(tau_exact(z), 4))
    q = draw(pd.DataFrame(dict(z=np.full(9, 2.), G=19.)), 1); print("same from the draws, z = 2:", (q["w"] * (q["u"] < 1)).sum().round(4))
    d = pd.concat([pd.read_csv(D + f) for f in ("paireff.csv", "paireff_faint.csv")]); E = Eff(d); print("injections in the window", E.n, "recovered", round(E.mean, 3)); x = E.d.assign(ok=E.y, g=pd.cut(E.d.G, [0, 18.5, 19, 19.5, 20.1]), s=pd.cut(E.d.D, [60, 80, 110, 150, 200])); x["model"] = E(x.D.values, x.f.values, x.G.values); print(x.pivot_table(index="g", columns="s", values=["ok", "model"], observed=True).round(2).to_string()); print(x.groupby(pd.cut(x.f, [.2, .3, .4, .5]), observed=True)[["ok", "model"]].mean().round(2).to_string())
    B = [Eff(d, boot=np.random.default_rng(b)) for b in range(12)]; qs, qw = draw(S, len(S)), draw(W, 305338); O = []
    for lm in np.arange(7.25, 11.01, .125):
        r = dict(lgM=lm)
        for n_, q, a in (("S", qs, 1.), ("W", qw, .83)):
            Dm = q["t"] * 10 ** (lm / 2); one = np.interp(Dm, [150, 200], [1, .75]); e = one * E(Dm, q["share"], q["G"]); bias = counts(q["G"] + 2.5 * np.log10(q["mt"])) / counts(q["G"]); r[n_ + "_ideal"] = (q["w"] * ((q["share"] > .2) & (Dm > 60) & (Dm < 200))).sum() * a; r[n_ + "_nobias"] = (q["w"] * e).sum() * a; r[n_] = (q["w"] * e * bias).sum() * a
            r[n_ + "_err"] = np.std([(q["w"] * b(Dm, q["share"], q["G"]) * bias).sum() * a for b in B]) / max(r[n_], 1e-9)
        O.append(r)
    o = pd.DataFrame(O); U8, U5, UN = upper(9), upper(6), upper(5) / .96; print("upper limits on the mean: N = 9: %.1f (without error %.1f), N = 6: %.1f, N = 5 (naked) %.1f, N = 0: %.1f" % (U8, upper(9, 1e-4), U5, UN, upper(0)))
    o["f95"] = U8 / (o.S + o.W); o["f95_nobias"] = U8 / (o.S_nobias + o.W_nobias); o["f95_Sonly"] = U5 / o.S; o["f95_naked"] = UN / (o.S + o.W); o.to_csv(D + "codark.csv", index=False); print(o.round(6).to_string()); k = o.f95.idxmin(); print("best: 10^%.2f suns, f < %.2e; density %.2e suns per Mpc3" % (o.lgM[k], o.f95[k], o.f95[k] * rho))
