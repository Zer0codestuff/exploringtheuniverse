"""The parallax is part of the orbit model (never the catalogue value). Joint Kepler fit of raw Gaia transits and epoch radial velocities. Free: lnP, e, phase, a_phot (mas), cos i, omega, Omega, gamma, f = a_phot/a_1 (1 = dark companion, smaller = light from the companion), velocity jitter; the 5 astrometric terms are projected out.
fit(sid, plx, M1, rv=(t, v, e)) -> best values, A = M2/(M1+M2)^(2/3) = a_1/P^(2/3) [Msun^1/3], posterior percentiles from an ensemble sampler, and delta chi2 of f = 1."""
import os, numpy as np, pandas as pd
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from numba import njit
from gdr4 import fit as F_, epochs as C
PG = np.geomspace(2.5, 120, 26); EG = np.array([0, .2, .4, .6, .75, .87]); FG = np.arange(20) / 20 * 2 * np.pi
VK = 4.740470


@njit(cache=True)
def ecc_anom(M, e):
    M = (M + np.pi) % (2 * np.pi) - np.pi; E = M + 0.85 * e * np.sign(M)
    for _ in range(50):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E -= d
        if abs(d) < 1e-9: break
    return E


@njit(cache=True)
def shape(P, e, ph, t, s, c, W, Q, r):
    n = len(t); k = np.sqrt(1 - e * e); D = np.empty((n, 4))
    for j in range(n): E = ecc_anom(2 * np.pi * t[j] / P + ph, e); x = np.cos(E) - e; y = k * np.sin(E); D[j, 0] = c[j] * x * W[j]; D[j, 1] = s[j] * x * W[j]; D[j, 2] = c[j] * y * W[j]; D[j, 3] = s[j] * y * W[j]
    D -= Q @ (Q.T @ D); N = D.T @ D
    for q in range(4): N[q, q] *= 1 + 1e-10
    p = np.linalg.solve(N, D.T @ r); z = r - D @ p; return z @ z, p


@njit(cache=True)
def semi(p):
    u = (p[0] ** 2 + p[1] ** 2 + p[2] ** 2 + p[3] ** 2) / 2; v = p[0] * p[3] - p[1] * p[2]; return np.sqrt(u + np.sqrt(max((u + v) * (u - v), 0)))


@njit(cache=True)
def grid(PG, EG, FG, t, s, c, W, Q, r):
    o = np.empty((len(PG), len(EG), len(FG))); A = np.empty_like(o)
    for i in range(len(PG)):
        for j in range(len(EG)):
            for k in range(len(FG)): x, p = shape(PG[i], EG[j], FG[k], t, s, c, W, Q, r); o[i, j, k] = x; A[i, j, k] = semi(p) / PG[i] ** (2 / 3)
    return o, A


def m2dark(A, M1):
    """A = a_phot/plx / P^(2/3) = M2/(M1+M2)^(2/3) for a dark companion"""
    m = A * M1 ** (2 / 3) + A ** 3
    for _ in range(200): m = .5 * m + .5 * A * (M1 + m) ** (2 / 3)
    return m


@njit(cache=True)
def lnl(q, t, s, c, w, sg, X, tv, v, ev, H, dark):
    P, e = np.exp(q[0]), q[1]; f = 1. if dark else q[8]; plx = q[11]
    if not (0 <= e < .97 and .5 < P < 400 and q[3] > 0 and abs(q[4]) <= 1 and .02 < f <= 1. and -7 < q[9] < 3 and -9 < q[10] < 2 and plx > .05): return -1e30
    k = np.sqrt(1 - e * e); a, ci = q[3], q[4]; cw, sw, cO, sO = np.cos(q[5]), np.sin(q[5]), np.cos(q[6]), np.sin(q[6]); si = np.sqrt(1 - ci * ci)
    A_, B_, F__, G_ = a * (cw * cO - sw * sO * ci), a * (cw * sO + sw * cO * ci), a * (-sw * cO - cw * sO * ci), a * (-sw * sO + cw * cO * ci); n = len(t); y = np.empty(n); W = 1 / np.sqrt(sg ** 2 + np.exp(2 * q[10])); l = 0.
    for j in range(n):
        E = ecc_anom(2 * np.pi * t[j] / P + q[2], e); x = np.cos(E) - e; z = k * np.sin(E); y[j] = (w[j] - plx * X[j, 2] - c[j] * (A_ * x + F__ * z) - s[j] * (B_ * x + G_ * z)) * W[j]; l += np.log(W[j])
    Z = np.empty((n, 4)); Z[:, 0] = X[:, 0] * W; Z[:, 1] = X[:, 1] * W; Z[:, 2] = X[:, 3] * W; Z[:, 3] = X[:, 4] * W
    N = Z.T @ Z; b = Z.T @ y; yy = y @ y
    for h in range(len(H)):  # H rows: kind (0 position, 1 proper motion over +-1.6 yr), epoch, axis (0 RA, 1 Dec), value, sigma
        z4 = np.zeros(4); ax = int(H[h, 2]); o = 0.; z4[ax] = 1. if H[h, 0] == 0 else 0.; z4[2 + ax] = H[h, 1] if H[h, 0] == 0 else 1.; m = 1 if H[h, 0] == 0 else 8; 
        for u in range(m):
            d_ = 0. if m == 1 else (u - 3.5) * .4571; E = ecc_anom(2 * np.pi * (H[h, 1] + d_) / P + q[2], e); x = np.cos(E) - e; zz = k * np.sin(E); val = (B_ * x + G_ * zz) if ax == 0 else (A_ * x + F__ * zz); o += val if m == 1 else val * d_ / 8.776
        g_ = (H[h, 3] - o) / H[h, 4]; z4 /= H[h, 4]; N += np.outer(z4, z4); b += z4 * g_; yy += g_ * g_; l -= np.log(H[h, 4])
    p = np.linalg.solve(N, b); l += -.5 * (yy - b @ p); K = VK * 2 * np.pi / P * a / plx / f * si
    for j in range(len(tv)):
        E = ecc_anom(2 * np.pi * tv[j] / P + q[2], e); d = 1 - e * np.cos(E); vz = K * (-np.sin(E) * sw + k * np.cos(E) * cw) / d; r = v[j] - q[7] - vz; h = ev[j] ** 2 + np.exp(2 * q[9]); u = r * r / h
        l += -.5 * np.log(h) + np.log(.99 * np.exp(-.5 * u) + .01 * .1)
    return l


def lnp(q, a, dark, M1):  # flat in lnP, e, phase, cos i, angles; ln a flat; f flat; jitters flat in log
    l = lnl(q, *a, dark); return l - np.log(q[3]) if l > -1e29 else -1e30


def ens(fn, x0, sc, nw=40, ns=2500, seed=1):
    g = np.random.default_rng(seed); d = len(x0); X = x0 + sc * g.standard_normal((nw, d)) * .3; L = np.array([fn(x) for x in X])
    for i in np.where(L < -1e29)[0]: X[i] = x0; L[i] = fn(x0)
    O = []
    for it in range(ns):
        for h in (0, 1):
            i = np.arange(h, nw, 2); o = np.arange(1 - h, nw, 2)
            for j in i:
                if g.random() < .5: a, b = g.choice(o, 2, replace=False); y = X[j] + (1. if g.random() < .1 else 2.38 / np.sqrt(2 * d)) * (X[a] - X[b]) + 1e-6 * sc * g.standard_normal(d); lz = 0
                else: z = (g.random() + 1) ** 2 / 2; k = g.choice(o); y = X[k] + z * (X[j] - X[k]); lz = (d - 1) * np.log(z)
                l = fn(y)
                if np.log(g.random()) < l - L[j] + lz: X[j], L[j] = y, l
        if it >= ns // 3 and it % 5 == 0: O.append(np.c_[X, L])
    return np.vstack(O)


NOH = np.empty((0, 5))


def fit(sid, plx, M1, rv, seed=1, ns=2500, nstart=6, H_=NOH, extra=()):
    b = C.load(sid); t, s, c, w, sg = b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values; X = F_.design(b, 1); tv, v, ev = (np.asarray(x, float) for x in rv)
    W = 1 / np.hypot(sg, .02); Q = np.ascontiguousarray(np.linalg.qr(X * W[:, None])[0]); r = w * W; r = r - Q @ (Q.T @ r); o, _ = grid(PG, EG, FG, t, s, c, W, Q, r); a = (t, s, c, w, sg, X, tv, v, ev, H_); red = o.min() / max(len(t) - 12, 5); jj = np.log(max(.012, np.median(np.hypot(sg, .02)) * np.sqrt(max(red - 1, .05)))); S = []
    from scipy.optimize import minimize
    for i in np.argsort(o.reshape(len(PG), -1).min(1))[:nstart]:
        j, k = np.unravel_index(o[i].argmin(), o[i].shape); p = shape(PG[i], EG[j], FG[k], t, s, c, W, Q, r)[1]; E_ = np.array([ecc_anom(2 * np.pi * x / PG[i] + FG[k], EG[j]) for x in t]); x_, y_ = np.cos(E_) - EG[j], np.sqrt(1 - EG[j] ** 2) * np.sin(E_); px = np.linalg.lstsq(X * W[:, None], (w - c * (p[0] * x_ + p[2] * y_) - s * (p[1] * x_ + p[3] * y_)) * W, rcond=None)[0][2]; px = max(px, .1); aa, inc, om, Om = F_.campbell(*p); ci = np.cos(inc if inc < 7 else np.radians(inc)); om, Om = (om, Om) if max(abs(om), abs(Om)) < 7 else (np.radians(om), np.radians(Om))
        for fl in (0, np.pi):
            for f0 in (.95, .5): S.append(np.array([np.log(PG[i]), EG[j] + .02, FG[k], aa, np.clip(ci, -.98, .98), om + fl, Om + fl, np.median(v), f0, np.log(.3), jj, px]))
    S += [np.asarray(x, float) for x in extra]; sc = np.array([.1, .05, .15, 0, .05, .15, .15,   .5, .1, .3, .3, .1]); R = {}
    for dark in (True, False):
        best = None; q_ = sorted(S, key=lambda q: -lnl(q, *a, dark))[:4]
        for q in q_:
            x = q.copy(); st = sc.copy(); st[3] = .05 * q[3]
            for rep in range(4): g = minimize(lambda y: -lnl(y, *a, dark), x, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-5, fatol=1e-3, adaptive=True, initial_simplex=np.vstack([x] + [x + st * np.eye(12)[m] * (-1) ** (rep + (m == 8)) for m in range(12)]))); x = g.x
            if best is None or g.fun < best[0]: best = (g.fun, x)
        R[dark] = best
    q = R[False][1]; st = sc.copy(); st[3] = .05 * q[3]; st = st * .3; H = ens(lambda y: lnp(y, a, False, M1), q, st, seed=seed, ns=ns); P = np.exp(H[:, 0]); f = H[:, 8]; plx = H[:, 11]; Ad = H[:, 3] / plx / P ** (2 / 3); A1 = Ad / f; o = dict(source_id=sid, n=len(t), nrv=len(tv), dlnl_dark=R[False][0] - R[True][0], lnL=-R[False][0], P0=np.exp(q[0]), e0=q[1], f0=q[8])
    for nm, z in (("P", P), ("e", H[:, 1]), ("f", f), ("A", Ad), ("A1", A1), ("K", VK * 2 * np.pi / P * H[:, 3] / plx / f * np.sqrt(1 - H[:, 4] ** 2) / np.sqrt(1 - H[:, 1] ** 2)), ("plx", plx), ("inc", np.degrees(np.arccos(H[:, 4]))), ("rvj", np.exp(H[:, 9]))): o[nm + "_lo"], o[nm], o[nm + "_hi"] = np.percentile(z, [2.5, 50, 97.5])
    m = np.array([m2dark(x, M1) for x in A1[::max(1, len(A1) // 400)]]); o["m2_lo"], o["m2"], o["m2_hi"] = np.percentile(m, [2.5, 50, 97.5]); m = np.array([m2dark(x, M1) for x in Ad[::max(1, len(Ad) // 400)]]); o["m2d_lo"], o["m2d"] = np.percentile(m, [2.5, 50]); return o, H


def rvget(d):
    d = d[d.radial_velocity.notna() & (d.radial_velocity_error > 0)]; return (d.obs_time_rv.astype(float).values + d.obs_time_bary_corr.astype(float).values / 86400e9) / 365.25 - 7.5, d.radial_velocity.astype(float).values, d.radial_velocity_error.astype(float).values
