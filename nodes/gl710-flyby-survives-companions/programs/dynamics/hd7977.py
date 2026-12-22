"""Systemic motion of HD 7977 from Gaia DR4 epochs + Tycho-2 1991 position, marginalised over the unseen companion's orbit.

Rejection sampling: orbits drawn from the prior (log-normal period, uniform eccentricity, isotropic, q uniform),
barycentric astrometry (5 parameters, flat priors) marginalised analytically. Usage: hd7977.py NDRAW TAG [tycho 0/1] [errmann 0/1] [prior]
"""
import os, sys, time, numpy as np
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))]
from numba import njit, prange
from gdr4 import epochs, fit
S, M1, ROOT = 510911618569239040, 1.1, os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
KV = 4.740470463


@njit(cache=True)
def ecc_anom(M, e):
    M = (M + np.pi) % (2 * np.pi) - np.pi; E = M + 0.85 * e * np.sign(M)
    for _ in range(50):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E -= d
        if abs(d) < 1e-9: break
    return E


@njit(parallel=True, cache=True)
def run(P, e, ph, ci, om, Om, a1, t, s, c, w, sig, Q, tR, rv, erv, nrv):
    """lnL of each draw. Q: orthonormal basis (whitened) of the linear astrometric model. RVs: free systemic velocity, marginalised."""
    n, m = len(P), len(t); L = np.empty(n)
    for i in prange(n):
        co, so, cO, sO, I = np.cos(om[i]), np.sin(om[i]), np.cos(Om[i]), np.sin(Om[i]), ci[i]
        A = co * cO - so * sO * I; B = co * sO + so * cO * I; F = -so * cO - co * sO * I; G = -so * sO + co * cO * I
        k = np.sqrt(1 - e[i] ** 2); r = np.empty(m); r2 = 0.0
        for j in range(m):
            E = ecc_anom(2 * np.pi * (t[j] / P[i]) + ph[i], e[i]); X = np.cos(E) - e[i]; Y = k * np.sin(E)
            r[j] = (w[j] - a1[i] * ((B * X + G * Y) * s[j] + (A * X + F * Y) * c[j])) / sig[j]; r2 += r[j] ** 2
        for q in range(Q.shape[1]):
            d = 0.0
            for j in range(m): d += Q[j, q] * r[j]
            r2 -= d * d
        if nrv > 0:
            K = 2 * np.pi * a1[i] / P[i] * np.sqrt(1 - I * I); sw = 0.0; sx = 0.0; sxx = 0.0       # mas/yr; converted by erv units
            for j in range(nrv):
                E = ecc_anom(2 * np.pi * (tR[j] / P[i]) + ph[i], e[i]); g = 1 - e[i] * np.cos(E)
                v = K * (-np.sin(E) * so + k * np.cos(E) * co) / g
                x = rv[j] - v; p = 1 / erv[j] ** 2; sw += p; sx += p * x; sxx += p * x * x
            r2 += sxx - sx * sx / sw
        L[i] = -0.5 * r2
    return L


def data(tycho=True, jit=0.09, terr=1.0):
    b = epochs.load(S); X = fit.design(b, 1); w = b.w.values; sg = np.hypot(b.s.values, jit); t, th = b.t.values, b.th.values
    if tycho:                                     # Tycho-2 observed position relative to the DR4 reference position (mas)
        from gdr4.tap import tap_async
        T = tap_async("select ra*1000000 as r6, dec*1000000 as d6, ep_ra1990, ep_de1990, e_ra_deg, e_de_deg, ra, dec from public.tycho2 where id='4034-1077-1'", poll=2, verbose=False).iloc[0]
        D = tap_async(f"select source_id, ra*1000000 as r6, dec*1000000 as d6 from gaiadr4.gaia_source where source_id={S}", poll=2, verbose=False).iloc[0]
        dra = (T.r6 - D.r6) * 3.6 * np.cos(np.radians(D.d6 / 1e6)); dde = (T.d6 - D.d6) * 3.6
        tt = np.array([1990 + T.ep_ra1990 - 2017.5, 1990 + T.ep_de1990 - 2017.5]) if T.ep_ra1990 < 10 else np.array([T.ep_ra1990 - 2017.5, T.ep_de1990 - 2017.5])
        X = np.vstack([X, [1, 0, 0, tt[0], 0], [0, 1, 0, 0, tt[1]]]); w = np.append(w, [dra, dde])
        sg = np.append(sg, [T.e_ra_deg * terr, T.e_de_deg * terr]); t = np.append(t, tt); th = np.append(th, [np.pi / 2, 0.0])
    return t, th, w, sg, X


def draws(n, rng, prior="raghavan"):
    if prior == "raghavan":
        lp = rng.normal(5.03, 2.28, 3 * n) - np.log10(365.25); lp = lp[(lp > 0.3) & (lp < 4)][:n]
    else:
        lp = rng.uniform(0.3, 4, n)
    n = len(lp); P = 10 ** lp; e = rng.uniform(0, 0.95, n); q = rng.uniform(0.02, 1.0, n); m2 = q * M1
    a1 = 13.29 * m2 / (M1 + m2) ** (2 / 3) * P ** (2 / 3); f = q ** 4.5; a1 = np.abs(a1 * (1 - (f / (1 + f)) * (1 + q) / q))    # photocentre
    return P, e, rng.uniform(0, 2 * np.pi, n), rng.uniform(-1, 1, n), rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n), a1, q


def sample(n, seed=1, tycho=True, errmann=False, prior="raghavan", terr=1.0):
    t, th, w, sg, X = data(tycho, terr=terr); Q, R = np.linalg.qr(X / sg[:, None]); rng = np.random.default_rng(seed)
    kv = KV / 13.29; tR = np.array([-2.2, -1.6, 0.9]); rv = np.array([26.45, 26.76, 29.93]) / kv; erv = np.array([0.40, 0.30, 0.6]) / kv
    if errmann is None: nrv = 0
    else: nrv = 3 if errmann else 2
    keep, Lk = [], []; done = 0
    while done < n:
        d = draws(4_000_000, rng, prior); L = run(*d[:7], t, np.sin(th), np.cos(th), w, sg, Q, tR, rv, erv, nrv); done += len(L)
        k = L > L.max() - 14; keep.append(np.array(d)[:, k]); Lk.append(L[k])
    D = np.concatenate(keep, 1); L = np.concatenate(Lk); W = np.exp(L - L.max()); acc = rng.random(len(L)) < W; D = D[:, acc]
    P, e, ph, ci, om, Om, a1, q = D; out = []
    for i in range(D.shape[1]):                   # conditional draw of the 5 barycentric parameters and the systemic velocity
        co, so, cO, sO, I = np.cos(om[i]), np.sin(om[i]), np.cos(Om[i]), np.sin(Om[i]), ci[i]
        E = np.array([ecc_anom(2 * np.pi * x / P[i] + ph[i], e[i]) for x in np.append(t, tR)]); k = np.sqrt(1 - e[i] ** 2); XX, YY = np.cos(E) - e[i], k * np.sin(E); m = len(t)
        o = a1[i] * (((co * sO + so * cO * I) * XX[:m] + (-so * sO + co * cO * I) * YY[:m]) * np.sin(th) + ((co * cO - so * sO * I) * XX[:m] + (-so * cO - co * sO * I) * YY[:m]) * np.cos(th))
        p = np.linalg.solve(R, Q.T @ ((w - o) / sg) + rng.standard_normal(5))
        K = 2 * np.pi * a1[i] / P[i] * np.sqrt(1 - I * I); v = K * (-np.sin(E[m:]) * so + k * np.cos(E[m:]) * co) / (1 - e[i] * np.cos(E[m:])); j = max(nrv, 2); ww = 1 / erv[:j] ** 2
        out.append(np.append(p, (np.sum(ww * (rv[:j] - v[:j])) / ww.sum() + rng.standard_normal() / np.sqrt(ww.sum())) * kv))
    return np.array(out), D, L.max(), done


if __name__ == "__main__":
    import galorb
    n, tag = int(float(sys.argv[1])), sys.argv[2]; ty = int(sys.argv[3]) if len(sys.argv) > 3 else 1; er = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    pr = sys.argv[5] if len(sys.argv) > 5 else "raghavan"; t0 = time.time()
    b, D, lm, nd = sample(n, tycho=bool(ty), errmann=bool(er), prior=pr)
    tp, dp, vp = galorb.perihelion(20.131652, 61.882522, b[:, 2] + 0.0565, b[:, 3], b[:, 4], b[:, 5])
    np.savez(os.path.join(ROOT, f"data/dynamics/hd7977_{tag}.npz"), b=b, D=D, tp=tp, dp=dp, vp=vp)
    q = lambda x: "%.3f [%.3f, %.3f]" % tuple(np.percentile(x, [50, 5, 95]))
    print(f"{tag}: draws {nd:.2e} accepted {len(b)} lnLmax {lm:.1f} {time.time()-t0:.0f}s\n pmra {q(b[:,3])} pmdec {q(b[:,4])} rv {q(b[:,5])} P {q(D[0])} yr q {q(D[7])} a1 {q(D[6])} mas\n"
          f" d_ph {q(dp)} pc t {q(tp)} Myr  P(d<0.03) {np.mean(dp<0.03):.5f} P(<0.05) {np.mean(dp<0.05):.5f} P(<0.1) {np.mean(dp<0.1):.5f} P(<0.5) {np.mean(dp<0.5):.4f} P(<1) {np.mean(dp<1):.4f}", flush=True)
