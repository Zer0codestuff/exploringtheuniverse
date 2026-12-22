"""Joint astrometric + photometric lens fit in numba, with a sign control.

joint(..., sg): sg=+1 is a real lens (the star brightens by A(u)); sg=-1 is the impossible mirror lens (it fades by the same amount).
A binary or an artefact has no preference between the two, so the number of sg=-1 detections measures the false alarms of sg=+1.
Photometric errors are the robust scatter between successive transits (never below the formal ones); tp must be sorted; residuals are capped at 5 sigma.
"""
import os, sys, numpy as np
from numba import njit
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
from scan import qr, solve, capped, FLOOR, CAP
from refine import lens_vec

@njit(cache=True, fastmath=True, error_model="numpy")
def dmag(q, t, pE, pN, dm):
    tE = np.exp(q[1]); pi = np.exp(q[4]); s = np.sin(q[3]); c = np.cos(q[3])
    for i in range(len(t)):
        x = (t[i] - q[0]) / tE; a = x * s + q[2] * c - pi * pE[i]; b = x * c - q[2] * s - pi * pN[i]; u2 = a * a + b * b; dm[i] = -1.0857362 * np.log((u2 + 2) / np.sqrt(u2 * (u2 + 4) + 1e-12))

@njit(cache=True, fastmath=True, error_model="numpy")
def res(q, t, S, C, pE, pN, n, Q, yp, w, tp, qE, qN, m, wp, sg, D, dm, dp, r):
    lens_vec(q, t, S, C, pE, pN, n, D, dm)
    for i in range(n): D[i] *= w[i]
    for a in range(5):
        s = 0.
        for i in range(n): s += Q[a, i] * D[i]
        for i in range(n): D[i] -= s * Q[a, i]
    a = 0.; b = 1e-12
    for i in range(n): a += D[i] * yp[i]; b += D[i] * D[i]
    th = max(a / b, 0.)
    for i in range(n): r[i] = yp[i] - th * D[i]
    dmag(q, tp, qE, qN, dp); a = 0.; b = 1e-12
    for i in range(len(tp)): a += wp[i] * wp[i] * (m[i] - sg * dp[i]); b += wp[i] * wp[i]
    a /= b
    for i in range(len(tp)): r[n + i] = (m[i] - sg * dp[i] - a) * wp[i]
    return th

@njit(cache=True, error_model="numpy")
def lmj(q0, lo, hi, step, A, n, np_, nit):
    t, S, C, pE, pN, Q, yp, w, tp, qE, qN, m, wp, sg = A; q = q0.copy(); N = n + np_; D = np.empty(n); dm = np.empty(n); dp = np.empty(np_); r = np.empty(N); r1 = np.empty(N); J = np.empty((N, 5)); lam = 1e-2
    res(q, t, S, C, pE, pN, n, Q, yp, w, tp, qE, qN, m, wp, sg, D, dm, dp, r); f = (r * r).sum()
    for it in range(nit):
        for j in range(5):
            z = q.copy(); z[j] += step[j]; res(z, t, S, C, pE, pN, n, Q, yp, w, tp, qE, qN, m, wp, sg, D, dm, dp, r1); J[:, j] = (r1 - r) / step[j]
        H = J.T @ J; g = J.T @ r; ok = False
        for tr in range(7):
            B = H.copy()
            for j in range(5): B[j, j] += lam * H[j, j] + 1e-9
            z = np.minimum(np.maximum(q - np.linalg.solve(B, g), lo), hi); res(z, t, S, C, pE, pN, n, Q, yp, w, tp, qE, qN, m, wp, sg, D, dm, dp, r1); f1 = (r1 * r1).sum()
            if f1 < f: ok = True; break
            lam *= 5
        if not ok: break
        d = f - f1; q = z; f = f1; r[:] = r1; lam = max(lam / 5, 1e-7)
        if d < 1e-3 * (1 + 1e-3 * f): break
    return f, q

@njit(cache=True, error_model="numpy")
def joint(t, th, y, s, x, fw, pE, pN, tp, m, ep, qE, qN, sg, starts):
    """Returns [chi2 total (capped), astrometric part, photometric part, t0, tE, u0, phi, piE, thE, plx, G0, chi2 of constant light, noise, predicted rms, free amplitude k, its error]"""
    n = len(t); S = np.sin(th); C = np.cos(th); W = 1 / np.sqrt(s ** 2 * np.maximum(x, 1.) + FLOOR ** 2); X = np.empty((6, n)); X[0] = S; X[1] = C; X[2] = fw; X[3] = t * S; X[4] = t * C
    md = np.median(m); sc = 1.4826 * np.median(np.abs(np.diff(m))) / 1.41421; e = np.sqrt(ep ** 2 + max(sc ** 2 - np.median(ep) ** 2, 0.) + 1e-6)
    lo = np.array([t[0] - 1.5, np.log(.02), -8., -50., np.log(3e-3)]); hi = np.array([t[-1] + 1.5, np.log(6.), 8., 50., np.log(3.)]); st = np.array([2e-4, 1e-3, 1e-3, 1e-3, 2e-3])
    out = np.full(16, np.nan); best = 1e30; D = np.empty(n); dm = np.empty(n); dp = np.empty(len(tp))
    ns = len(starts); F0 = np.empty(ns); Q0 = np.empty((ns, 5)); w0 = W.copy(); wp = 1 / e; Q = qr(X, W, np.ones(n, np.bool_), n, 5); yp = y * w0   # short descent from every start, full fit from the best four
    for a in range(5): yp = yp - (Q[a] * yp).sum() * Q[a]
    for js in range(ns): F0[js], Q0[js] = lmj(np.minimum(np.maximum(starts[js], lo), hi), lo, hi, st, (t, S, C, pE, pN, Q, yp, w0, tp, qE, qN, m, wp, sg), n, len(tp), 9)
    od = np.argsort(F0)[:4]
    for js in od:
        q = Q0[js].copy(); k = np.ones(n, np.bool_); kp = np.ones(len(tp), np.bool_)
        for rnd in range(4):
            Q = qr(X, W, k, n, 5); w = W * k; yp = y * w; wp = kp / e
            for a in range(5): yp = yp - (Q[a] * yp).sum() * Q[a]
            f, q = lmj(q, lo, hi, st, (t, S, C, pE, pN, Q, yp, w, tp, qE, qN, m, wp, sg), n, len(tp), 40 if rnd == 0 else 15)
            lens_vec(q, t, S, C, pE, pN, n, D, dm); X[5] = D; p, r = solve(X, y, W, k, n, 6); dmag(q, tp, qE, qN, dp); g0 = ((m - sg * dp) * wp ** 2).sum() / ((wp ** 2).sum() + 1e-30); rp = (m - sg * dp - g0) / e
            ca = capped(r); cp = capped(rp)
            if p[5] > 0 and ca + cp < best:
                best = ca + cp; out[0] = best; out[1] = ca; out[2] = cp; out[3] = q[0]; out[4] = np.exp(q[1]); out[5] = q[2]; out[6] = q[3]; out[7] = np.exp(q[4]); out[8] = p[5]; out[9] = p[2]; out[10] = g0
                kk = np.abs(rp) < 6; z = dp - dp.mean(); v = kk / e ** 2; mm = m - (m * v).sum() / (v.sum() + 1e-30); zz = dp - (dp * v).sum() / (v.sum() + 1e-30); kk = np.abs(rp) < 6; V = (zz ** 2 * v * kk).sum() + 1e-12
                out[13] = np.sqrt((z ** 2).mean()); out[14] = (zz * mm * v * kk).sum() / V; out[15] = 1 / np.sqrt(V)
            kn = np.abs(r) < 5; kq = np.abs(rp) < 5
            if kn.sum() < max(12, .6 * n): break
            if (kn == k).all() and (kq == kp).all(): break
            k = kn; kp = kq
    c0 = 1e30; g0 = md
    for it in range(6):
        kk = np.abs(m - g0) < 5 * e; g0 = (m[kk] / e[kk] ** 2).sum() / (1 / e[kk] ** 2).sum()
    out[11] = capped((m - g0) / e); out[12] = np.median(e); return out

def starts(rows):
    """Start points from astrometric solutions [(t0, tE, u0, phi, piE)], with wider impact parameters and both parallax scales."""
    L = []
    for t0, tE, u0, phi, pi in rows:
        for u in {u0, np.sign(u0 + 1e-9) * max(abs(u0), 1.5), np.sign(u0 + 1e-9) * max(abs(u0), 3.)}:
            for p in (pi, .05, .2): L.append([t0, np.log(max(tE, .02)), u, phi, np.log(max(p, .003))]); L.append([t0, np.log(max(tE, .02)), -u, phi, np.log(max(p, .003))])
    return np.array(L)
