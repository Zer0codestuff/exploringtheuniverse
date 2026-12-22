"""B2: exposure of every cluster giant to encounters along its orbit instead of at its projected place.
Density: rho = rho0 / ((1 + r^2/rc^2)^((3-g)/2... see dens()) with core radius rc and central density from the Baumgardt catalogue, outer scale solved so that the three-dimensional half-mass radius and mass are the catalogue values. Isotropic distribution function by Eddington inversion; for each star
positions along the line of sight are drawn from the density, velocities from f(E), and n(r) is averaged over the radial orbit (weight dr/v_r). Exposures are given as time-averaged number density n [pc^-3] with <m> = 0.5 Msun, for four assumptions:
 loc = projected radius taken as true radius (round 1), orb = orbit average, mix = every star has the cluster mean (complete mixing over 12 Gyr), core = 10 percent of the time at the central density (extreme).
-> data/clusters/b2_expo.parquet"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "programs/clusters/src"); import compare as C, gctab as gt
from scipy.optimize import brentq
G = 4.30091e-3; r = np.logspace(-3, 2.3, 900)
def dens(rc, a, p): return (1 + r ** 2 / rc ** 2) ** (-p / 2) * (1 + r ** 2 / a ** 2) ** (-(5 - p) / 2)
def cum(y): return np.r_[0, np.cumsum(.5 * (y[1:] + y[:-1]) * np.diff(r))]
def model(M, rc, rh, rho_c):
    """inner slope p between core and scale a solved from the central density, a from the half-mass radius"""
    def ahalf(p):
        def f(la): d = dens(rc, np.exp(la), p); m = cum(4 * np.pi * r ** 2 * d); return np.interp(rh, r, m) / m[-1] - .5
        lo, hi = np.log(rh * .15), np.log(rh * 40)
        if f(lo) * f(hi) > 0: return None
        return np.exp(brentq(f, lo, hi))
    best = None
    for p in np.arange(0, 3.01, .1):
        a = ahalf(p)
        if a is None: continue
        d = dens(rc, a, p); k = M / np.trapezoid(4 * np.pi * r ** 2 * d, r); s = abs(np.log10(k) - rho_c)
        if best is None or s < best[0]: best = (s, p, a, k * d)
    return best
def orbits(rho, R, rng, ns=60):
    m = cum(4 * np.pi * r ** 2 * rho) + 4 / 3 * np.pi * r[0] ** 3 * rho[0]; psi = G * m / r + np.r_[(cum(4 * np.pi * G * r * rho)[-1] - cum(4 * np.pi * G * r * rho))]; o = np.argsort(psi); ps, rh = psi[o], rho[o]
    d1 = np.gradient(rh, ps); E = np.linspace(ps[0] * 1.001, ps[-1] * .9995, 500); th = np.linspace(0, np.pi / 2, 200)[1:]; I = np.array([np.trapezoid(np.interp(e * np.sin(th) ** 2, ps, d1) * np.sqrt(e) * np.sin(th) * 2, th) for e in E]); fE = np.maximum(np.gradient(I, E), 0); fE = np.convolve(fE, np.ones(5) / 5, "same"); out = np.zeros((len(R), ns)); sg = np.sqrt(np.interp(r, r, (cum(rho * G * m / r ** 2)[-1] - cum(rho * G * m / r ** 2)) / rho))
    for j, Rp in enumerate(R):
        z = np.r_[0, np.logspace(-3, np.log10(150), 400)]; rr = np.sqrt(Rp ** 2 + z ** 2); q = np.interp(rr, r, rho); cz = np.r_[0, np.cumsum(.5 * (q[1:] + q[:-1]) * np.diff(z))]; zz = np.interp(rng.random(ns) * cz[-1], cz, z); r0 = np.sqrt(Rp ** 2 + zz ** 2)
        for k, x in enumerate(r0):
            P = np.interp(x, r, psi); v = np.linspace(0, np.sqrt(2 * P), 200); pv = v ** 2 * np.interp(P - v ** 2 / 2, E, fE, left=0); cv = np.cumsum(pv)
            if cv[-1] <= 0: out[j, k] = np.interp(x, r, rho); continue
            vv = np.interp(rng.random() * cv[-1], cv, v); mu = rng.uniform(-1, 1); L2 = (x * vv) ** 2 * (1 - mu * mu); Eb = P - vv ** 2 / 2; vr2 = 2 * (psi - Eb) - L2 / r ** 2; w = np.where(vr2 > 0, 1 / np.sqrt(np.maximum(vr2, 1e-3)), 0) * np.gradient(r); out[j, k] = (w * rho).sum() / w.sum() if w.sum() > 0 else np.interp(x, r, rho)
    return out, sg, m
if __name__ == "__main__":
    c, _ = C.load(); d = c[c.kind == "data"].drop_duplicates("source_id"); t = gt.load().set_index("name"); rng = np.random.default_rng(2); O = []
    for n, g in d.groupby("cluster"):
        q = t.loc[n]; b = model(q.M, q.rc, q.rhm, q.lrhoc)
        if b is None: print("no model", n); continue
        rho = b[3]; R = np.maximum(g.rrh.values * q.rhl, 1e-2); grid = np.unique(np.quantile(R, np.linspace(0, 1, min(40, len(R))))); o, sg, m = orbits(rho, grid, rng); mean = np.trapezoid(4 * np.pi * r ** 2 * rho ** 2, r) / np.trapezoid(4 * np.pi * r ** 2 * rho, r); i = np.abs(R[:, None] - grid[None]).argmin(1); cen = np.interp(.0, r, rho)
        O.append(pd.DataFrame(dict(source_id=g.source_id.values, cluster=n, n_loc=np.interp(R, r, rho) / .5, n_orb=o.mean(1)[i] / .5, n_orb84=np.quantile(o, .84, axis=1)[i] / .5, n_mix=mean / .5, n_core=.1 * cen / .5, sig_mean=np.sqrt(np.trapezoid(r ** 2 * rho * sg ** 2, r) / np.trapezoid(r ** 2 * rho, r)), s0m=sg[0], p=b[1], miss=b[0])))
        if len(g) > 150: print(f"{n:9s} stars {len(g):5d} slope {b[1]:.1f} central density error {b[0]:.2f} dex, sigma model centre {sg[0]:.1f} catalogue {q.sig0:.1f} | n [pc-3] median: local {O[-1].n_loc.median():9.1f} orbit {O[-1].n_orb.median():9.1f} mean {mean/.5:9.1f} core/10 {.1*cen/.5:9.0f}", flush=True)
    e = pd.concat(O); e.to_parquet("data/clusters/b2_expo.parquet"); print(e[["n_loc", "n_orb", "n_orb84", "n_mix", "n_core"]].describe().round(1).to_string())
