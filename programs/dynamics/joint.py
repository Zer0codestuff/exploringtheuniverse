"""The parallax is part of the orbit model (never the catalogue value). Joint Kepler fit of raw Gaia transits and epoch radial velocities. Free: lnP, e, phase, a_phot (mas), cos i, omega, Omega, gamma, f = a_phot/a_1 (1 = dark companion, smaller = light from the companion), velocity jitter; the 5 astrometric terms are projected out.
fit(sid, plx, M1, rv=(t, v, e)) -> best values, A = M2/(M1+M2)^(2/3) = a_1/P^(2/3) [Msun^1/3], posterior percentiles from an ensemble sampler, and delta chi2 of f = 1."""
import os, sys, numpy as np, pandas as pd
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
from numba import njit
import cdnraw as C, bhwide as B; from gdr4 import fit as F_; from hd7977 import ecc_anom
from tiorb import m2dark
VK = 4.740470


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


def rvstarts(t, s, c, W, Q, r, tv, v, ev, n=5):
    """(P, e, phase) cells ranked by astrometric plus velocity chi2, each with its own linear solve"""
    PP = np.geomspace(3, 120, 34); EE = np.array([0, .15, .3, .45, .6, .75, .87]); FF = np.arange(30) / 30 * 2 * np.pi; o, _ = B.grid(PP, EE, FF, t, s, c, W, Q, r); w = 1 / np.hypot(ev, .3); z = np.empty_like(o)
    for i, P in enumerate(PP):
        for j, e in enumerate(EE):
            for k, f in enumerate(FF): E = np.array([ecc_anom(2 * np.pi * x / P + f, e) for x in tv]); d = 1 - e * np.cos(E); X = np.c_[np.ones(len(tv)), -np.sin(E) / d, np.cos(E) / d] * w[:, None]; y = v * w; q = np.linalg.lstsq(X, y, rcond=None)[0]; z[i, j, k] = ((y - X @ q) ** 2).sum()
    T = o / max(1, o.min() / max(len(t) - 12, 5)) + z; R = []
    for i in np.argsort(T.reshape(len(PP), -1).min(1))[:n]: j, k = np.unravel_index(T[i].argmin(), T[i].shape); R.append((PP[i], EE[j], FF[k]))
    return R


NOH = np.empty((0, 5))


def fit(sid, plx, M1, rv, seed=1, ns=2500, nstart=6, H_=NOH, extra=(), dk=False):
    b = C.load(sid); t, s, c, w, sg = b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values; X = F_.design(b, 1); tv, v, ev = (np.asarray(x, float) for x in rv)
    W = 1 / np.hypot(sg, .02); Q = np.ascontiguousarray(np.linalg.qr(X * W[:, None])[0]); r = w * W; r = r - Q @ (Q.T @ r); o, _ = B.grid(B.PG, B.EG, B.FG, t, s, c, W, Q, r); a = (t, s, c, w, sg, X, tv, v, ev, H_); red = o.min() / max(len(t) - 12, 5); jj = np.log(max(.012, np.median(np.hypot(sg, .02)) * np.sqrt(max(red - 1, .05)))); S = []
    from scipy.optimize import minimize
    CL = [(B.PG[i], *(lambda u: (B.EG[u[0]], B.FG[u[1]]))(np.unravel_index(o[i].argmin(), o[i].shape))) for i in np.argsort(o.reshape(len(B.PG), -1).min(1))[:nstart]]
    if len(tv) > 6 and nstart > 6: CL += rvstarts(t, s, c, W, Q, r, tv, v, ev)
    for P_, e_, F_0 in CL:
        p = B.shape(P_, e_, F_0, t, s, c, W, Q, r)[1]; E_ = np.array([ecc_anom(2 * np.pi * x / P_ + F_0, e_) for x in t]); x_, y_ = np.cos(E_) - e_, np.sqrt(1 - e_ ** 2) * np.sin(E_); px = np.linalg.lstsq(X * W[:, None], (w - c * (p[0] * x_ + p[2] * y_) - s * (p[1] * x_ + p[3] * y_)) * W, rcond=None)[0][2]; px = max(px, .1); aa, inc, om, Om = F_.campbell(*p); ci = np.cos(inc if inc < 7 else np.radians(inc)); om, Om = (om, Om) if max(abs(om), abs(Om)) < 7 else (np.radians(om), np.radians(Om))
        for fl in (0, np.pi):
            for f0 in (.95, .5): S.append(np.array([np.log(P_), e_ + .02, F_0, aa, np.clip(ci, -.98, .98), om + fl, Om + fl, np.median(v), f0, np.log(.3), jj, px]))
    S += [np.asarray(x, float) for x in extra]; sc = np.array([.1, .05, .15, 0, .05, .15, .15,   .5, .1, .3, .3, .1]); R = {}
    for dark in (True, False):
        best = None; q_ = sorted(S, key=lambda q: -lnl(q, *a, dark))[:4 if nstart <= 6 else 12]
        for q in q_:
            x = q.copy(); st = sc.copy(); st[3] = .05 * q[3]
            for rep in range(4): g = minimize(lambda y: -lnl(y, *a, dark), x, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-5, fatol=1e-3, adaptive=True, initial_simplex=np.vstack([x] + [x + st * np.eye(12)[m] * (-1) ** (rep + (m == 8)) for m in range(12)]))); x = g.x
            if best is None or g.fun < best[0]: best = (g.fun, x)
        R[dark] = best
    q = R[dk][1]; st = sc.copy(); st[3] = .05 * q[3]; st = st * .3; H = ens(lambda y: lnp(y, a, dk, M1), q, st, seed=seed, ns=ns); P = np.exp(H[:, 0]); f = np.ones(len(H)) if dk else H[:, 8]; plx = H[:, 11]; Ad = H[:, 3] / plx / P ** (2 / 3); A1 = Ad / f; o = dict(source_id=sid, n=len(t), nrv=len(tv), dlnl_dark=R[False][0] - R[True][0], lnL=-R[False][0], P0=np.exp(q[0]), e0=q[1], f0=q[8])
    for nm, z in (("P", P), ("e", H[:, 1]), ("f", f), ("A", Ad), ("A1", A1), ("K", VK * 2 * np.pi / P * H[:, 3] / plx / f * np.sqrt(1 - H[:, 4] ** 2) / np.sqrt(1 - H[:, 1] ** 2)), ("plx", plx), ("inc", np.degrees(np.arccos(H[:, 4]))), ("rvj", np.exp(H[:, 9]))): o[nm + "_lo"], o[nm], o[nm + "_hi"] = np.percentile(z, [2.5, 50, 97.5])
    m = np.array([m2dark(x, M1) for x in A1[::max(1, len(A1) // 400)]]); o["m2_lo"], o["m2"], o["m2_hi"] = np.percentile(m, [2.5, 50, 97.5]); m = np.array([m2dark(x, M1) for x in Ad[::max(1, len(Ad) // 400)]]); o["m2d_lo"], o["m2d"] = np.percentile(m, [2.5, 50]); return o, H


def rvget(d):
    d = d[d.radial_velocity.notna() & (d.radial_velocity_error > 0)]; return (d.obs_time_rv.astype(float).values + d.obs_time_bary_corr.astype(float).values / 86400e9) / 365.25 - 7.5, d.radial_velocity.astype(float).values, d.radial_velocity_error.astype(float).values


if __name__ == "__main__":
    from gdr4 import epochs as E; import time
    for sid, plx, M1 in ((2639991331699321472, 30.3, .68), (3445563949018152576, None, .55)):
        d = E.fetch([sid], "EPOCH_PARAMETERS_RVS_SINGLE")[sid]
        if plx is None: import glob; plx = [x for f in glob.glob("data/dynamics/vol/vol_*_*.parquet") for x in pd.read_parquet(f, columns=["source_id", "parallax"]).query("source_id==@sid").parallax][0]
        t0 = time.time(); o, H = fit(sid, plx, M1, rvget(d)); print(sid, plx, "%.0fs" % (time.time() - t0), {k: (round(float(v), 3) if isinstance(v, float) else v) for k, v in o.items()})
