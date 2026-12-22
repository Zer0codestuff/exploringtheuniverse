"""How robust is a predicted close encounter against an unseen companion? Raw Gaia DR4 epochs, plus the Hipparcos 1991.25 position when given.
Companions are drawn from the prior (log-normal period, uniform e and q, isotropic); position, parallax and systemic proper motion are marginalised with flat priors;
every draw is weighted by its exact likelihood. Prints the perihelion for a single star, for a star with a companion, and the odds that a companion is allowed at all."""
import os, sys, time, numpy as np, pandas as pd
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../.."))]
from numba import njit, prange
import galorb, epinj as I, mlr, cdnraw as C; from gdr4 import fit; from hd7977 import ecc_anom


@njit(parallel=True, cache=True)
def orbit_ll(P, e, ph, ci, om, Om, a1, t, s, c, w, sig, Q, R):
    """Residual chi2 after projecting out the linear model (Q whitened basis) and the 5 fitted parameters (R = pseudo-inverse) for each draw."""
    n, m = len(P), len(t); L = np.empty(n); p = np.empty((n, 6))
    for i in prange(n):
        co, so, cO, sO = np.cos(om[i]), np.sin(om[i]), np.cos(Om[i]), np.sin(Om[i]); A = co * cO - so * sO * ci[i]; B = co * sO + so * cO * ci[i]; F = -so * cO - co * sO * ci[i]; G = -so * sO + co * cO * ci[i]; k = np.sqrt(1 - e[i] ** 2); r = np.empty(m); r2 = 0.0
        for j in range(m): E = ecc_anom(2 * np.pi * t[j] / P[i] + ph[i], e[i]); X = np.cos(E) - e[i]; Y = k * np.sin(E); r[j] = (w[j] - a1[i] * ((B * X + G * Y) * s[j] + (A * X + F * Y) * c[j])) / sig[j]; r2 += r[j] ** 2
        for q in range(5):
            d = 0.0; u = 0.0
            for j in range(m): d += Q[j, q] * r[j]; u += R[q, j] * r[j]
            r2 -= d * d; p[i, q] = u
        E = ecc_anom(ph[i], e[i]); X = np.cos(E) - e[i]; Y = k * np.sin(E); p[i, 5] = np.hypot(B * X + G * Y, A * X + F * Y); L[i] = -.5 * r2        # p[5]: projected separation at J2017.5 in units of a
    return L, p


def run(sid, ra, dec, G, zp, rv, erv, hip=None, n=3_000_000, seed=1, prior=(5.03, 2.28), pmin=.1, pmax=1e5, qmin=.02, load=C.load, jit=None, nout=20000, verbose=True):
    b = load(sid); f = fit.linear(b, 1); f7 = fit.linear(b, 2); jit = max(f["jitter"], .02) if jit is None else jit; X = fit.design(b, 1); w, sg, t, th = b.w.values, np.hypot(b.s.values, jit), b.t.values, b.th.values; z0 = dict(acc=np.hypot(f7["p"]["accra"] / f7["err"]["accra"], f7["p"]["accdec"] / f7["err"]["accdec"]))
    if hip: tt, dra, dde, ea, ed = hip; X = np.vstack([X, [1, 0, 0, tt, 0], [0, 1, 0, 0, tt]]); w = np.append(w, [dra, dde]); sg = np.append(sg, [ea, ed]); t = np.append(t, [tt, tt]); th = np.append(th, [np.pi / 2, 0.])
    Xw = X / sg[:, None]; Q, _ = np.linalg.qr(Xw); R = np.linalg.pinv(Xw); Cv = np.linalg.cholesky(np.linalg.inv(Xw.T @ Xw)); s, c = np.sin(th), np.cos(th); r0 = w / sg; L0 = -.5 * (r0 @ r0 - ((Q.T @ r0) ** 2).sum()); p0 = R @ r0; plx = p0[2] + zp; m = float(mlr.mass(G + 5 * np.log10(plx / 100)))
    rng = np.random.default_rng(seed); q = rng.uniform(qmin, 1, n); lo, hi = np.log10(np.array([pmin, pmax]) * 365.25); lp = rng.normal(*prior, 3 * n); lp = lp[(lp > lo) & (lp < hi)][:n]; q = q[:len(lp)]; n = len(lp); P = 10 ** lp / 365.25; fl = np.where(q * m > I.MM.min(), I.LF(q * m) / I.LF(m), 0); a = (m * (1 + q) * P ** 2) ** (1 / 3); a1 = a * np.abs(q / (1 + q) - fl / (1 + fl)) * plx; e = rng.uniform(0, .95, n)
    L, p = orbit_ll(P, e, rng.uniform(0, 2 * np.pi, n), rng.uniform(-1, 1, n), rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n), a1, t, s, c, w, sg, Q, R); W = np.exp(L - L.max()); bf = np.mean(np.exp(L - L0)); k = rng.choice(n, nout, p=W / W.sum()); ne = W.sum() ** 2 / (W ** 2).sum()
    per = lambda pp: galorb.perihelion(ra, dec, pp[:, 2] + zp, pp[:, 3], pp[:, 4], rng.normal(rv, erv, len(pp))); s1 = p0 + rng.standard_normal((nout, 5)) @ Cv.T; tc = per(p[k, :5] + rng.standard_normal((nout, 5)) @ Cv.T); ts = per(s1); qq = lambda x: np.percentile(x, [5, 50, 95])
    o = dict(sid=sid, n=len(b), jit=f["jitter"], acc_sig=z0["acc"], mass=m, d_single=qq(ts[1]), t_single=qq(ts[0]), d_comp=qq(tc[1]), bf=bf, neff=ne, d=tc[1], P=P[k], q=q[k], a=a[k], rho=p[k, 5] * a[k] * plx / 1000, m2=q[k] * m, pm=p0[3:5], tc=tc[0], ds=ts[1])
    if verbose: print("%d G %.2f M %.2f transits %d jitter %.3f accel %.1f sigma | single: d %.4f [%.4f, %.4f] pc t %.3f | with companion: d %.3f [%.3f, %.3f], allowed fraction %.4f (neff %.0f), P median %.0f yr" % (sid, G, m, len(b), f["jitter"], z0["acc"], o["d_single"][1], o["d_single"][0], o["d_single"][2], o["t_single"][1], o["d_comp"][1], o["d_comp"][0], o["d_comp"][2], bf, ne, np.median(o["P"])), flush=True)
    return o
