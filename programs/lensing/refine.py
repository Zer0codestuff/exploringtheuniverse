"""Numba refinement of scan candidates: lens with annual parallax and a photometric-scatter ceiling, versus a full eccentric Kepler orbit.

lens(...)   -> capped chi2, (t0, tE, u0, phi, piE, thetaE), 5p terms. Penalty N*(rms_bump^2/S^2 - 1) when the predicted light curve scatters more than
               the catalogue per-observation G scatter S (mag).
kepler(...) -> capped chi2, (P, e, tau), linear terms.
"""
import os, sys, numpy as np
from numba import njit
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky"]
from scan import qr, solve, capped, FLOOR, CAP

@njit(cache=True, fastmath=True)
def lens_vec(q, t, S, C, pE, pN, n, D, dm):
    tE = np.exp(q[1]); pi = np.exp(q[4]); s = np.sin(q[3]); c = np.cos(q[3])
    for i in range(n):
        x = (t[i] - q[0]) / tE; a = x * s + q[2] * c - pi * pE[i]; b = x * c - q[2] * s - pi * pN[i]; u2 = a * a + b * b; k = 1 / (u2 + 2)
        D[i] = (S[i] * a + C[i] * b) * k; dm[i] = -1.0857362 * np.log((u2 + 2) / np.sqrt(u2 * (u2 + 4) + 1e-12))

@njit(cache=True, fastmath=True)
def lens_res(q, t, S, C, pE, pN, n, Q, yp, w, Sph, D, dm, r):
    """Projected residuals in r[0:n], photometric hinge in r[n]. Returns theta_E."""
    lens_vec(q, t, S, C, pE, pN, n, D, dm); m = 0.; v = 0.
    for i in range(n): m += dm[i]
    m /= n
    for i in range(n): v += (dm[i] - m) ** 2; D[i] *= w[i]
    for a in range(5):
        s = 0.
        for i in range(n): s += Q[a, i] * D[i]
        for i in range(n): D[i] -= s * Q[a, i]
    a = 0.; b = 1e-12
    for i in range(n): a += D[i] * yp[i]; b += D[i] * D[i]
    th = max(a / b, 0.)
    for i in range(n): r[i] = yp[i] - th * D[i]
    h = v / n / Sph ** 2 - 1; r[n] = np.sqrt(n * h) if h > 0 else 0.
    return th

@njit(cache=True)
def lm(q0, lo, hi, step, t, S, C, pE, pN, n, Q, yp, w, Sph, nit):
    q = q0.copy(); D = np.empty(n); dm = np.empty(n); r = np.empty(n + 1); r1 = np.empty(n + 1); np_ = len(q); J = np.empty((n + 1, np_)); lam = 1e-2
    lens_res(q, t, S, C, pE, pN, n, Q, yp, w, Sph, D, dm, r); f = (r * r).sum()
    for it in range(nit):
        for j in range(np_):
            z = q.copy(); z[j] += step[j]; lens_res(z, t, S, C, pE, pN, n, Q, yp, w, Sph, D, dm, r1); J[:, j] = (r1 - r) / step[j]
        A = J.T @ J; g = J.T @ r; ok = False
        for tr in range(6):
            B = A.copy()
            for j in range(np_): B[j, j] += lam * A[j, j] + 1e-9
            z = np.minimum(np.maximum(q - np.linalg.solve(B, g), lo), hi)
            lens_res(z, t, S, C, pE, pN, n, Q, yp, w, Sph, D, dm, r1); f1 = (r1 * r1).sum()
            if f1 < f: ok = True; break
            lam *= 5
        if not ok: break
        d = f - f1; q = z; f = f1; r[:] = r1; lam = max(lam / 5, 1e-7)
        if d < 1e-3 * (1 + 1e-3 * f): break
    return f, q

@njit(cache=True)
def lens(t, S, C, fw, pE, pN, y, W, Sph, starts, masks):
    n = len(t); X = np.empty((6, n)); X[0] = S; X[1] = C; X[2] = fw; X[3] = t * S; X[4] = t * C
    lo = np.array([t[0] - 1.5, np.log(.02), -8., -50., np.log(3e-3)]); hi = np.array([t[-1] + 1.5, np.log(6.), 8., 50., np.log(3.)]); st = np.array([2e-4, 1e-3, 1e-3, 1e-3, 2e-3])
    best = 1e30; qb = np.zeros(6); pb = np.zeros(6); rb = np.zeros(n); D = np.empty(n); dm = np.empty(n)
    for im in range(len(masks)):
        for js in range(len(starts)):
            k = masks[im].copy(); q = np.minimum(np.maximum(starts[js], lo), hi)
            for rnd in range(3):
                Q = qr(X, W, k, n, 5); w = W * k; yp = y * w
                for a in range(5): yp = yp - (Q[a] * yp).sum() * Q[a]
                f, q = lm(q, lo, hi, st, t, S, C, pE, pN, n, Q, yp, w, Sph, 25 if rnd == 0 else 12)
                lens_vec(q, t, S, C, pE, pN, n, D, dm); X[5] = D; p, r = solve(X, y, W, k, n, 6); h = max(0., dm.std() ** 2 / Sph ** 2 - 1) * n; c = capped(r) + h
                if p[5] > 0 and c < best: best = c; qb[0] = q[0]; qb[1] = np.exp(q[1]); qb[2] = q[2]; qb[3] = q[3]; qb[4] = np.exp(q[4]); qb[5] = p[5]; pb = p.copy(); rb = r.copy()
                kn = np.abs(r) < 5
                if kn.sum() < max(12, 0.6 * n) or (kn == k).all(): break
                k = kn
    return best, qb, pb, rb

@njit(cache=True, fastmath=True)
def kep_cols(t, S, C, n, P, e, tau, X):
    for i in range(n):
        M = 2 * np.pi * ((t[i] - tau) / P); M -= 2 * np.pi * np.round(M / (2 * np.pi)); E = M + e * np.sin(M) if e < .8 else (np.pi if M > 0 else -np.pi)
        for z in range(50):
            dE = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E -= dE
            if abs(dE) < 1e-9: break
        a = np.cos(E) - e; b = np.sqrt(1 - e * e) * np.sin(E); X[5, i] = a * S[i]; X[6, i] = a * C[i]; X[7, i] = b * S[i]; X[8, i] = b * C[i]

@njit(cache=True)
def kepler(t, S, C, fw, y, W, masks, P0, stop):
    n = len(t); X = np.empty((9, n)); X[0] = S; X[1] = C; X[2] = fw; X[3] = t * S; X[4] = t * C
    best = 1e30; qb = np.zeros(3); pb = np.zeros(9); rb = np.zeros(n)
    PP = np.array([.5, .7, 1., 1.4, 1.9, 2.4, 3., 3.7, 4.5, 5.5, 7., 9., 13., 20.]); PP = np.append(PP, np.array([P0, P0 * .97, P0 * 1.03])); EE = np.array([0.05, .35, .6, .8, .92])
    for im in range(len(masks)):
        if best < stop: break
        k0 = masks[im]; G = np.empty((len(PP) * len(EE) * 14, 4)); m = 0
        for P in PP:
            for e in EE:
                lo_, sp = (0., P) if P < 6 else (t[0] - .7, t[-1] - t[0] + 1.4)
                for h in range(14):
                    tau = lo_ + (h + .5) / 14 * sp; kep_cols(t, S, C, n, P, e, tau, X); p, r = solve(X, y, W, k0, n, 9); G[m] = np.array([((r * k0) ** 2).sum(), np.log(P), e, tau]); m += 1
        o = np.argsort(G[:m, 0]); ch = np.zeros((5, 3)); nc = 0
        for j in o[:200]:
            dup = False
            for iz in range(nc):
                if abs(ch[iz, 0] - G[j, 1]) < .25 and abs(ch[iz, 1] - G[j, 2]) < .3: dup = True
            if dup: continue
            if best < stop: break
            ch[nc] = G[j, 1:]; nc += 1
            x = G[j, 1:].copy(); k = k0.copy()
            for rnd in range(3):
                kep_cols(t, S, C, n, np.exp(x[0]), x[1], x[2], X); p, r = solve(X, y, W, k, n, 9); f = ((r * k) ** 2).sum(); lam = 1e-2; J = np.empty((n, 3))
                for it in range(25):                                        # LM on (ln P, e, tau) with numerical variable projection
                    for d in range(3):
                        z = x.copy(); h = -1e-4 if (d == 1 and x[1] > .5) else 1e-4; z[d] += h; kep_cols(t, S, C, n, np.exp(z[0]), z[1], z[2], X); p1, r1 = solve(X, y, W, k, n, 9); J[:, d] = (r1 - r) * k / h
                    A = J.T @ J; g = J.T @ (r * k); ok = False
                    for tr in range(6):
                        B = A.copy()
                        for d in range(3): B[d, d] += lam * A[d, d] + 1e-9
                        z = x - np.linalg.solve(B, g); z[0] = min(max(z[0], np.log(.03)), np.log(60.)); z[1] = min(max(z[1], 0.), .985)
                        kep_cols(t, S, C, n, np.exp(z[0]), z[1], z[2], X); p1, r1 = solve(X, y, W, k, n, 9); f1 = ((r1 * k) ** 2).sum()
                        if f1 < f: ok = True; break
                        lam *= 6
                    if not ok: break
                    dd = f - f1; x = z; f = f1; r = r1; p = p1; lam = max(lam / 6, 1e-7)
                    if dd < 1e-2: break
                c = capped(r)
                if c < best: best = c; qb[0] = np.exp(x[0]); qb[1] = x[1]; qb[2] = x[2]; pb = p.copy(); rb = r.copy()
                kn = np.abs(r) < 5
                if kn.sum() < max(14, .6 * n) or (kn == k).all(): break
                k = kn
            if nc == 5: break
    return best, qb, pb, rb

@njit(cache=True)
def refine(t, th, y, s, x, fw, pE, pN, Sph, t0, tE, u0, phi, P0, dokep, cut):
    """One star (time-sorted). Returns [n, cl, cl_penalised, t0, tE, u0, phi, piE, thE, plx, eplx?, ck, P, e, tau, akep, nout]"""
    n = len(t); S = np.sin(th); C = np.cos(th); W = 1 / np.sqrt(s ** 2 * np.maximum(x, 1.) + FLOOR ** 2); st = np.empty((8, 5)); m = 0
    for uu in (u0, np.sign(u0 + 1e-9) * max(abs(u0), 1.6)):
        for pi in (.03, .25):
            for sg in (0., 1.):
                f = 1. if sg == 0. else -1.
                st[m] = np.array([t0, np.log(tE), uu * f, phi + (0. if sg == 0. else 0.6), np.log(pi)]); m += 1
    masks = np.ones((1, n), np.bool_); out = np.full(18, np.nan)
    c, q, p, r = lens(t, S, C, fw, pE, pN, y, W, Sph, st, masks); out[0] = n; out[1] = capped(r); out[2] = c; out[3:9] = q; out[9] = p[2]; out[10] = (np.abs(r) > 5).sum(); out[16] = p[3]; out[17] = p[4]
    if dokep and c < cut:
        km = np.ones((2, n), np.bool_); km[1] = np.abs(r) < 5
        if km[1].all(): km = km[:1]
        ck, qk, pk, rk = kepler(t, S, C, fw, y, W, km, P0, c - 20.); out[11] = ck; out[12:15] = qk; out[15] = np.sqrt((pk[5:] ** 2).sum() / 2)
    return out
