"""HD 7977 systemic motion, efficient version of hd7977.py.

Draw (P, e, phase) from the prior; the 5 barycentric and 4 Thiele-Innes parameters are linear, so integrate them analytically under a
broad Gaussian, draw them from the conditional, then reweight to the exact prior (isotropic, q uniform) with the Jacobian
dA dB dF dG = a^3 (1 - cos^2 i) da dcosi domega dOmega. Usage: hd7977b.py TAG NDRAW key=value...  (tycho, terr, rvs=gaia|all|none, prior, jit, tmin)
"""
import os, sys, time, numpy as np
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))]
from numba import njit, prange
import galorb
from hd7977 import ecc_anom, data, S, M1, KV, ROOT


@njit(parallel=True, cache=True)
def evid(P, e, ph, sT, X, w, sig, t):
    n, m = len(P), len(t); L = np.empty(n)
    for i in prange(n):
        L[i] = _solve(P[i], e[i], ph[i], sT[i], X, w, sig, t)[0]
    return L


@njit(cache=True)
def _solve(P, e, ph, sT, X, w, sig, t):
    m = len(t); D = np.empty((m, 9)); k = np.sqrt(1 - e * e)
    for j in range(m):
        E = ecc_anom(2 * np.pi * t[j] / P + ph, e); x = np.cos(E) - e; y = k * np.sin(E)
        for q in range(5): D[j, q] = X[j, q] / sig[j]
        s, c = X[j, 5] / sig[j], X[j, 6] / sig[j]
        D[j, 5] = c * x; D[j, 6] = s * x; D[j, 7] = c * y; D[j, 8] = s * y            # A B F G
    y = w / sig; N = D.T @ D
    for q in range(5, 9): N[q, q] += 1 / sT ** 2
    r = D.T @ y; C = np.linalg.cholesky(N); z = np.linalg.solve(C, r)
    ld = 0.0
    for q in range(9): ld += np.log(C[q, q])
    return 0.5 * (z @ z) - ld - 4 * np.log(sT) - 0.5 * (y @ y), C, z


def gprior(rng, qmax=0.95, qlow=False):
    """Density of g = a_phot / P^(2/3) [mas yr^(-2/3)] for q uniform in 0.02..0.95 and photocentre dilution f = q^4.5."""
    q = np.exp(rng.uniform(np.log(0.02), np.log(qmax), 4_000_000)) if qlow else rng.uniform(0.02, qmax, 4_000_000); m2 = q * M1; f = q ** 4.5
    g = np.abs(13.29 * m2 / (M1 + m2) ** (2 / 3) * (1 - (f / (1 + f)) * (1 + q) / q)); h, ed = np.histogram(g, 400, density=True)
    return h, ed


def posterior(n, seed=1, tycho=True, terr=1.0, rvs="gaia", prior="raghavan", jit=0.09, tmin=-99.0, nout=20000, qmax=0.95, qlow=0.0, pmin=2.0, sfac=4.0):
    rng = np.random.default_rng(seed); t, th, w, sg, X = data(tycho, jit, terr); k = t > min(tmin, 99) if tmin > -9 else np.ones(len(t), bool)
    if tycho: k[-2:] = True
    t, th, w, sg, X = t[k], th[k], w[k], sg[k], X[k]; X = np.ascontiguousarray(np.column_stack([X, np.sin(th), np.cos(th)]))
    lp = rng.normal(5.03, 2.28, 6 * n) - np.log10(365.25) if prior == "raghavan" else rng.uniform(0.3, 4, n)
    lp = lp[(lp > np.log10(pmin)) & (lp < 4)][:n]; n = len(lp); P = 10 ** lp; e = rng.uniform(0, 0.95, n); ph = rng.uniform(0, 2 * np.pi, n)
    sT = sfac * P ** (2 / 3); L = evid(P, e, ph, sT, X, w, sg, t)
    W = np.exp(L - L.max()); idx = rng.choice(n, nout, p=W / W.sum()); neff = W.sum() ** 2 / (W ** 2).sum()
    h, ed = gprior(rng, qmax, qlow > 0); kv = KV / 13.29
    R = {"gaia": ([-2.2, -1.6], [26.45, 26.76], [0.40, 0.30]), "all": ([-2.2, -1.6, 0.9], [26.45, 26.76, 29.93], [0.40, 0.30, 0.6]), "none": ([-1.6], [27.5], [2.0])}[rvs]
    tR, rv, er = map(np.array, R); wr = 1 / er ** 2; O = np.empty((nout, 13))
    for a, i in enumerate(idx):
        _, C, z = _solve(P[i], e[i], ph[i], sT[i], X, w, sg, t); p = np.linalg.solve(C.T, z + rng.standard_normal(9)); A, B, F, G = p[5:]
        r1, r2 = np.hypot(A + G, B - F), np.hypot(A - G, B + F); ap = (r1 + r2) / 2; ci = (r1 - r2) / (r1 + r2)
        s1, s2 = np.arctan2(B - F, A + G), np.arctan2(-B - F, A - G); om = (s1 + s2) / 2
        g = ap / P[i] ** (2 / 3); pg = h[int((g - ed[0]) / (ed[1] - ed[0]))] / P[i] ** (2 / 3) if ed[0] < g < ed[-1] else 0.0
        lw = np.log(pg + 1e-300) - 3 * np.log(ap) - np.log(1 - ci ** 2 + 1e-12) + 0.5 * (A * A + B * B + F * F + G * G) / sT[i] ** 2 + 4 * np.log(sT[i])
        E = np.array([ecc_anom(2 * np.pi * x / P[i] + ph[i], e[i]) for x in tR]); k = np.sqrt(1 - e[i] ** 2)
        K = 2 * np.pi * ap / P[i] * np.sqrt(1 - ci ** 2) * kv * rng.choice([-1, 1]); v = K * (-np.sin(E) * np.sin(om) + k * np.cos(E) * np.cos(om)) / (1 - e[i] * np.cos(E))
        y = rv - v; g0 = (wr * y).sum() / wr.sum(); lw += -0.5 * (wr * (y - g0) ** 2).sum()
        O[a] = [*p[:5], g0 + rng.standard_normal() / np.sqrt(wr.sum()), P[i], e[i], ap, ci, g, K, lw]
    global LNZ; m = O[:, -1].max(); LNZ = L.max() + np.log(W.mean()) + m + np.log(np.exp(O[:, -1] - m).mean()) - (2 * np.log(terr) if tycho else 0)      # evidence, up to a constant
    v = np.exp(O[:, -1] - O[:, -1].max()); O = O[rng.choice(nout, nout, p=v / v.sum())]
    return O, neff, v.sum() ** 2 / (v ** 2).sum(), L.max()


if __name__ == "__main__":
    tag, n = sys.argv[1], int(float(sys.argv[2])); kw = {}
    for a in sys.argv[3:]:
        k, v = a.split("="); kw[k] = v if k in ("rvs", "prior") else (bool(int(v)) if k == "tycho" else (int(v) if k in ("seed", "nout") else float(v)))
    t0 = time.time(); O, n1, n2, lm = posterior(n, **kw)
    tp, d, vp = galorb.perihelion(20.131652, 61.882522, O[:, 2] + 0.0565, O[:, 3], O[:, 4], O[:, 5]); np.savez(f"{ROOT}/data/dynamics/hd7977_{tag}.npz", O=O, tp=tp, dp=d, vp=vp)
    q = lambda x: "%.3f [%.3f, %.3f]" % tuple(np.percentile(x, [50, 5, 95]))
    print(f"{tag} {kw}: neff {n1:.0f}/{n2:.0f} lnE {lm:.1f} lnZ {LNZ:.2f} {time.time()-t0:.0f}s\n pmra {q(O[:,3])} pmdec {q(O[:,4])} rv {q(O[:,5])} P {q(O[:,6])} e {q(O[:,7])} a {q(O[:,8])}\n"
          f" d_ph {q(d)} pc, t {q(tp)} Myr; P(<0.03) {np.mean(d<0.03):.5f} P(<0.064) {np.mean(d<0.064):.5f} P(<0.1) {np.mean(d<0.1):.5f} P(<0.5) {np.mean(d<0.5):.4f} P(<1) {np.mean(d<1):.4f}", flush=True)
