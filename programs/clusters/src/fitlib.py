"""Fast astrometric fits for binned cluster epochs. Times: Julian yr from J2017.5. Units mas."""
import numpy as np
from numba import njit, prange

@njit(cache=True, fastmath=True)
def _chol_solve_chi2(X, y, w):
    """Weighted LSQ by normal equations with column scaling; returns chi2 and parameters."""
    n, m = X.shape; N = np.zeros((m, m)); b = np.zeros(m); yy = 0.0
    for i in range(n):
        wi = w[i]; yi = y[i]; yy += wi * yi * yi
        for j in range(m):
            t = X[i, j] * wi; b[j] += t * yi
            for k in range(j + 1): N[j, k] += t * X[i, k]
    s = np.empty(m)
    for j in range(m): s[j] = 1 / np.sqrt(N[j, j] + 1e-300)
    for j in range(m):
        b[j] *= s[j]
        for k in range(j + 1): N[j, k] *= s[j] * s[k]
        N[j, j] += 1e-10
    for j in range(m):
        for k in range(j):
            t = N[j, k]
            for l in range(k): t -= N[j, l] * N[k, l]
            N[j, k] = t / N[k, k]
        t = N[j, j]
        for l in range(j): t -= N[j, l] ** 2
        N[j, j] = np.sqrt(max(t, 1e-14))
    z = np.empty(m); q = 0.0
    for j in range(m):
        t = b[j]
        for l in range(j): t -= N[j, l] * z[l]
        z[j] = t / N[j, j]; q += z[j] ** 2
    p = np.empty(m)
    for j in range(m - 1, -1, -1):
        t = z[j]
        for l in range(j + 1, m): t -= N[l, j] * p[l]
        p[j] = t / N[j, j]
    return yy - q, p * s

@njit(cache=True)
def base(t, th, fw, order):
    n = len(t); m = 5 + 2 * (order - 1); X = np.empty((n, m))
    for i in range(n):
        s = np.sin(th[i]); c = np.cos(th[i]); X[i, 0] = s; X[i, 1] = c; X[i, 2] = fw[i]; X[i, 3] = t[i] * s; X[i, 4] = t[i] * c
        if order > 1: X[i, 5] = .5 * t[i] ** 2 * s; X[i, 6] = .5 * t[i] ** 2 * c
        if order > 2: X[i, 7] = t[i] ** 3 / 6 * s; X[i, 8] = t[i] ** 3 / 6 * c
    return X

@njit(cache=True)
def pgram(t, th, fw, y, w, f, plx, eplx):
    """chi2 of 5p + sinusoid for each frequency; a parallax prior row is appended when eplx > 0. Also returns the photocentre semi-major axis."""
    n = len(t); B = base(t, th, fw, 1); r = 1 if eplx > 0 else 0
    X = np.zeros((n + r, 9)); Y = np.zeros(n + r); W = np.ones(n + r); X[:n, :5] = B; Y[:n] = y; W[:n] = w
    if r: X[n, 2] = 1.0; Y[n] = plx; W[n] = 1 / eplx ** 2
    c0, _ = _chol_solve_chi2(X[:, :5], Y, W); C = np.empty(len(f)); a = np.empty(len(f))
    for k in range(len(f)):
        for i in range(n):
            u = 2 * np.pi * f[k] * t[i]; cu = np.cos(u); su = np.sin(u); s = B[i, 0]; c = B[i, 1]
            X[i, 5] = c * cu; X[i, 6] = s * cu; X[i, 7] = c * su; X[i, 8] = s * su
        C[k], p = _chol_solve_chi2(X, Y, W)
        A, Bq, F, G = p[5], p[6], p[7], p[8]; uu = (A * A + Bq * Bq + F * F + G * G) / 2; v = A * G - Bq * F
        a[k] = np.sqrt(uu + np.sqrt(max(uu * uu - v * v, 0.0)))
    return c0, C, a

@njit(cache=True)
def ecc_E(M, e):
    M = np.mod(M + np.pi, 2 * np.pi) - np.pi; E = M + e * np.sin(M) if e < .8 else np.pi * np.sign(M)
    for _ in range(40):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E -= d
        if abs(d) < 1e-10: break
    return E

@njit(cache=True)
def kchi(t, th, fw, y, w, P, e, ph, plx, eplx):
    """Linear solve at fixed (P [yr], e, phase of periastron). Returns chi2, params (5p + A B F G), photocentre a."""
    n = len(t); B = base(t, th, fw, 1); r = 1 if eplx > 0 else 0
    X = np.zeros((n + r, 9)); Y = np.zeros(n + r); W = np.ones(n + r); X[:n, :5] = B; Y[:n] = y; W[:n] = w
    if r: X[n, 2] = 1.0; Y[n] = plx; W[n] = 1 / eplx ** 2
    q = np.sqrt(1 - e * e)
    for i in range(n):
        E = ecc_E(2 * np.pi * (t[i] / P - ph), e); cx = np.cos(E) - e; sy = q * np.sin(E); s = B[i, 0]; c = B[i, 1]
        X[i, 5] = c * cx; X[i, 6] = s * cx; X[i, 7] = c * sy; X[i, 8] = s * sy
    chi, p = _chol_solve_chi2(X, Y, W); A, Bq, F, G = p[5], p[6], p[7], p[8]; uu = (A * A + Bq * Bq + F * F + G * G) / 2; v = A * G - Bq * F
    return chi, p, np.sqrt(uu + np.sqrt(max(uu * uu - v * v, 0.0)))

@njit(cache=True)
def lin(t, th, fw, y, w, order, plx, eplx):
    n = len(t); B = base(t, th, fw, order); r = 1 if eplx > 0 else 0; m = B.shape[1]
    X = np.zeros((n + r, m)); Y = np.zeros(n + r); W = np.ones(n + r); X[:n] = B; Y[:n] = y; W[:n] = w
    if r: X[n, 2] = 1.0; Y[n] = plx; W[n] = 1 / eplx ** 2
    chi, p = _chol_solve_chi2(X, Y, W); return chi, p, y - B @ p

def kfit(t, th, fw, y, w, plx, eplx, P0, eccs=(0., .3, .6, .8), nph=12, pmax=100.):
    """Local Kepler refinement from a list of starting periods."""
    from scipy.optimize import minimize
    best = (np.inf,)
    for P in np.atleast_1d(P0):
        g = min(((kchi(t, th, fw, y, w, P, e, k / nph, plx, eplx)[0], P, e, k / nph) for e in eccs for k in range(nph if e else 1)))
        f = lambda q: kchi(t, th, fw, y, w, np.exp(q[0]), 0.95 / (1 + np.exp(-q[1])), q[2], plx, eplx)[0] if q[0] < np.log(pmax) else 1e12
        e0 = max(g[2], .05); r = minimize(f, [np.log(g[1]), np.log(e0 / (.95 - e0)), g[3]], method="Nelder-Mead", options=dict(maxiter=600, xatol=1e-4, fatol=1e-3))
        if r.fun < best[0]: best = (r.fun, np.exp(r.x[0]), .95 / (1 + np.exp(-r.x[1])), r.x[2] % 1)
    chi, p, a = kchi(t, th, fw, y, w, best[1], best[2], best[3], plx, eplx); return dict(chi2=chi, P=best[1], e=best[2], ph=best[3], a=a, p=p)

@njit(cache=True)
def pgramX(Xb, yb, wb, t, th, f):
    """Same as pgram with an arbitrary base matrix; rows beyond len(t) are priors."""
    n = len(t); N, m = Xb.shape; X = np.zeros((N, m + 4)); X[:, :m] = Xb; c0, _ = _chol_solve_chi2(Xb, yb, wb); C = np.empty(len(f)); a = np.empty(len(f))
    for k in range(len(f)):
        for i in range(n):
            u = 2 * np.pi * f[k] * t[i]; cu = np.cos(u); su = np.sin(u); s = np.sin(th[i]); c = np.cos(th[i])
            X[i, m] = c * cu; X[i, m + 1] = s * cu; X[i, m + 2] = c * su; X[i, m + 3] = s * su
        C[k], p = _chol_solve_chi2(X, yb, wb); a[k] = _smaj(p[m], p[m + 1], p[m + 2], p[m + 3])
    return c0, C, a

@njit(cache=True)
def _smaj(A, B, F, G):
    uu = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F; return np.sqrt(uu + np.sqrt(max(uu * uu - v * v, 0.0)))

@njit(cache=True, parallel=False)
def kgridX(Xb, yb, wb, t, th, Ps, es, nph):
    """chi2 and photocentre a on a (P, e, phase) grid."""
    n = len(t); N, m = Xb.shape; X = np.zeros((N, m + 4)); X[:, :m] = Xb; C = np.full((len(Ps), len(es), nph), 1e30); a = np.zeros((len(Ps), len(es), nph))
    for ip in range(len(Ps)):
        for ie in range(len(es)):
            e = es[ie]; q = np.sqrt(1 - e * e)
            for k in range(nph if e > 0 else 1):
                for i in range(n):
                    E = ecc_E(2 * np.pi * (t[i] / Ps[ip] - k / nph), e); cx = np.cos(E) - e; sy = q * np.sin(E); s = np.sin(th[i]); c = np.cos(th[i])
                    X[i, m] = c * cx; X[i, m + 1] = s * cx; X[i, m + 2] = c * sy; X[i, m + 3] = s * sy
                C[ip, ie, k], p = _chol_solve_chi2(X, yb, wb); a[ip, ie, k] = _smaj(p[m], p[m + 1], p[m + 2], p[m + 3])
    return C, a

def xbase(t, th, fw, y, w, plx=None, eplx=None, harm=()):
    B = base(t, th, fw, 1); cols = [B] + [np.c_[np.cos(h * th), np.sin(h * th)] for h in harm]; X = np.hstack(cols)
    if plx is not None: X = np.vstack([X, np.eye(X.shape[1])[2]]); y = np.r_[y, plx]; w = np.r_[w, 1 / eplx ** 2]
    if harm:                                                      # weak ridge on harmonics (1 mas) for stability
        k = X.shape[1]; X = np.vstack([X, np.eye(k)[5:]]); y = np.r_[y, np.zeros(k - 5)]; w = np.r_[w, np.ones(k - 5)]
    return np.ascontiguousarray(X), y, w
