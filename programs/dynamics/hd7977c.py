"""HD 7977 with the companion located. Every prior draw (masses, eccentricity, phase, inclination, periastron) is scaled and rotated so that it passes through the imaged
position of the companion, then weighted by: period prior, imaged relative motion, raw epochs of the primary (5 barycentric parameters marginalised), Tycho-2 1991 position, radial velocities.
hd7977c.py TAG NDRAW key=value... (tycho 0/1, terr, vel 0/1, phot 0/1, rvs 0/1, fixcen 0/1, prior raghavan|flat, seed)"""
import os, sys, time, numpy as np
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))]
from numba import njit, prange
import galorb, mlr
from hd7977 import ecc_anom, data, ROOT
KV = 4.740470463; PLX = 13.2389 + .0565; ZP = .0565
IMG = dict(X=-196.3, Y=-121.1, VX=-5.57, VY=-.06, eX=3., eY=3., eVr=1.0, eVt=2.5, f=.0146, ef=.0010)       # errors from 59 injections (epimg_inj.py): velocity scatter 0.9 along and 2.3 mas/yr across the separation


@njit(cache=True)
def rel(P, e, M0, co, so, cO, sO, ci, a, t):
    E = ecc_anom(2 * np.pi * t / P + M0, e); k = np.sqrt(1 - e * e); x, y = a * (np.cos(E) - e), a * k * np.sin(E); g = 2 * np.pi * a / P / (1 - e * np.cos(E)); vx, vy = -g * np.sin(E), g * k * np.cos(E)
    si = np.sqrt(1 - ci * ci); u, v, du, dv = co * x - so * y, so * x + co * y, co * vx - so * vy, so * vx + co * vy
    return sO * u + cO * v * ci, cO * u - sO * v * ci, v * si, sO * du + cO * dv * ci, cO * du - sO * dv * ci, dv * si             # E, N, line of sight


@njit(parallel=True, cache=True)
def like(P, e, M0, om, Om, ci, a, m, t, s, c, w, sig, Q, R, tR, rv, er, plx):
    n, N = len(P), len(t); L = np.empty(n); p = np.empty((n, 6))
    for i in prange(n):
        co, so, cO, sO = np.cos(om[i]), np.sin(om[i]), np.cos(Om[i]), np.sin(Om[i]); r = np.empty(N); r2 = 0.0
        for j in range(N): x, y, _, _, _, _ = rel(P[i], e[i], M0[i], co, so, cO, sO, ci[i], a[i], t[j]); r[j] = (w[j] + m[i] * plx * (x * s[j] + y * c[j])) / sig[j]; r2 += r[j] ** 2
        for q in range(5):
            d = 0.0; u = 0.0
            for j in range(N): d += Q[j, q] * r[j]; u += R[q, j] * r[j]
            r2 -= d * d; p[i, q] = u
        sw = 0.0; sx = 0.0; sxx = 0.0
        for j in range(len(tR)): z = rel(P[i], e[i], M0[i], co, so, cO, sO, ci[i], a[i], tR[j])[5]; y = rv[j] + m[i] * z * 4.740470463; q = 1 / er[j] ** 2; sw += q; sx += q * y; sxx += q * y * y
        p[i, 5] = sx / sw; L[i] = -.5 * (r2 + sxx - sx * sx / sw)
    return L, p


def cenfix(b, img):
    """Pull of the primary's fitted centre by the light of the companion, from the learned line-spread function [mas]."""
    import epimg_fit as F
    C = np.load(F.LSF)["C"]; k = np.abs(C).sum(1) > 0; c = C[k].mean(0)[None]; u = np.arange(-500, 501, 2.)[None]; L, dL = F.val(c, u)[0], F.der(c, u)[0]; W = 1 / (L.clip(0) + 1e-3); D = (img["X"] + img["VX"] * b.t.values) * np.sin(b.th.values) + (img["Y"] + img["VY"] * b.t.values) * np.cos(b.th.values)
    return -np.array([img["f"] * (W * dL * F.val(c, u - d)[0]).sum() / (W * dL * dL).sum() for d in D])


def posterior(n, seed=1, tycho=True, terr=1.0, vel=True, phot=True, rvs=True, prior="raghavan", jit=None, nout=40000, chunk=4_000_000, fixcen=True, m1=(1.10, .06), sfac=1.0, verbose=False):
    from gdr4 import epochs, fit
    b = epochs.load(510911618569239040); cor = cenfix(b, IMG) if fixcen else 0 * b.t.values; b["w"] = b.w - cor; f7 = fit.linear(b, 3 if False else 2); jit = f7["jitter"] if jit is None else jit
    t, th, w, sg, X = data(tycho, jit, terr); w = np.array(w); w[:len(b)] -= cor; sw = sg[:, None]; Q, _ = np.linalg.qr(X / sw); R = np.linalg.pinv(X / sw); Cv = np.linalg.cholesky(np.linalg.inv((X / sw).T @ (X / sw))); rng = np.random.default_rng(seed); s, c = np.sin(th), np.cos(th)
    tR, rv, er = (np.array([-2.2, -1.6]), np.array([26.45, 26.76]), np.array([.45, .36])) if rvs else (np.array([-1.6]), np.array([27.5]), np.array([2.]))
    acc = np.array([f7["p"]["accra"], f7["p"]["accdec"]]) / PLX; out = []; done = 0; I = IMG; MG = 8.905 + 5 * np.log10(PLX / 100)
    while done < n:
        N = chunk; done += N; M1 = rng.normal(*m1, N); f = np.clip(rng.normal(I["f"], I["ef"], N), 1e-4, None); M2 = mlr.mass(MG - 2.5 * np.log10(f)) * rng.normal(1, .08, N) if phot else rng.uniform(.05, 1.0, N)
        e, M0, om, ci = rng.uniform(0, .95, N), rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N), rng.uniform(-1, 1, N); M = M1 + M2
        xm, ym = rng.normal(I["X"], I["eX"] * sfac, N) / PLX, rng.normal(I["Y"], I["eY"] * sfac, N) / PLX
        E = M0 + 0; [E := E - (E - e * np.sin(E) - M0) / (1 - e * np.cos(E)) * .8 for _ in range(18)]; k = np.sqrt(1 - e * e); x, y = np.cos(E) - e, k * np.sin(E); u, v = np.cos(om) * x - np.sin(om) * y, (np.sin(om) * x + np.cos(om) * y); vi = v * ci
        a = np.hypot(xm, ym) / np.hypot(u, vi); Om = np.arctan2(xm, ym) - np.arctan2(vi, u); P = np.sqrt(a ** 3 / M); r = a * (1 - e * np.cos(E)); lp = np.log10(P * 365.25); lw = -.5 * ((lp - 5.03) / 2.28) ** 2 if prior == "raghavan" else np.zeros(N)
        A = 4 * np.pi ** 2 * M2 / r ** 3; q = (np.hypot(A * xm - acc[0], A * ym - acc[1]) < .02) & (P > 3) & (P < 1e5)                        # generous prefilter on the measured acceleration (error 0.003)
        g = 2 * np.pi * a / P / (1 - e * np.cos(E)); du, dv = -g * np.sin(E), g * k * np.cos(E); a1, b1 = np.cos(om) * du - np.sin(om) * dv, (np.sin(om) * du + np.cos(om) * dv) * ci; vE, vN = np.sin(Om) * a1 + np.cos(Om) * b1, np.cos(Om) * a1 - np.sin(Om) * b1
        if vel: h = np.hypot(I["X"], I["Y"]); uE, uN = I["X"] / h, I["Y"] / h; dE, dN = vE * PLX - I["VX"], vN * PLX - I["VY"]; c2 = ((dE * uE + dN * uN) / I["eVr"] / sfac) ** 2 + ((dN * uE - dE * uN) / I["eVt"] / sfac) ** 2; lw = lw - .5 * c2; q &= c2 < 30
        D = [z[q] for z in (P, e, M0, om, Om, ci, a, M2 / M, lw, M1, M2, r)]
        if q.sum() == 0: continue
        L, p = like(*D[:8], t, s, c, w, sg, Q, R, tR, rv, er, PLX); out.append(np.column_stack([L + D[8], p, *D]))
    O = np.concatenate(out); W = np.exp(O[:, 0] - O[:, 0].max()); neff = W.sum() ** 2 / (W ** 2).sum(); lnZ = np.log(W.sum() / done) + O[:, 0].max() - (2 * np.log(terr) if tycho else 0); O = O[rng.choice(len(O), nout, p=W / W.sum())]
    b5 = O[:, 1:6] + rng.standard_normal((nout, 5)) @ Cv.T; g = O[:, 6] + rng.standard_normal(nout) / np.sqrt((1 / er ** 2).sum()); tp, d, vp = galorb.perihelion(20.131652, 61.882522, b5[:, 2] + ZP, b5[:, 3], b5[:, 4], g)
    return dict(d=d, t=tp, v=vp, b=b5, rv=g, P=O[:, 7], e=O[:, 8], a=O[:, 13], ci=O[:, 12], M1=O[:, 16], M2=O[:, 17], r=O[:, 18], M0=O[:, 9], om=O[:, 10], Om=O[:, 11], neff=neff, nkeep=len(W), lnZ=lnZ, jit=jit, jit_raw=None, cor=cor)


if __name__ == "__main__":
    tag, n = sys.argv[1], int(float(sys.argv[2])); kw = {}
    for a in sys.argv[3:]: k, v = a.split("="); kw[k] = v if k == "prior" else int(v) if k == "seed" else bool(int(v)) if k in ("tycho", "vel", "phot", "rvs", "fixcen") else float(v)
    t0 = time.time(); o = posterior(n, **kw); np.savez(f"{ROOT}/data/dynamics/hd7977c_{tag}.npz", **{k: v for k, v in o.items() if v is not None}); q = lambda x, f="%.2f": (f + " [" + f + ", " + f + "]") % tuple(np.percentile(x, [50, 5, 95])); d = o["d"]
    print(f"{tag:10s} neff {o['neff']:.0f} jit {o['jit']:.3f} lnZ {o['lnZ']:.1f} | d {q(d)} t {q(o['t'])} | P {q(o['P'],'%.0f')} e {q(o['e'])} a {q(o['a'],'%.1f')} M2 {q(o['M2'])} pm {q(o['b'][:,3])} {q(o['b'][:,4])} | P(<.05) {np.mean(d<.05):.1e} P(<.1) {np.mean(d<.1):.1e} P(<.5) {np.mean(d<.5):.1e} P(<1) {np.mean(d<1):.1e} {time.time()-t0:.0f}s", flush=True)
