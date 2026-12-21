"""Astrometric models on transit-binned epochs (output of epochs.bin_transits).

linear(b, order)      5p (order 1), 7p (2, acceleration), 9p (3, jerk) weighted LSQ with a fitted jitter
orbit_scan(b, ...)    period x ecc x phase grid with linear Thiele-Innes solve; returns the best Kepler fit
lens_fit(b, ...)      dark-lens (PSPL) centroid deflection added to the 5p model
"""
import numpy as np
from numba import njit
from scipy.optimize import least_squares, brentq

NAMES = ["ra", "dec", "plx", "pmra", "pmdec", "accra", "accdec", "jra", "jdec"]


def design(b, order=1):
    t, s, c = b.t.values, np.sin(b.th.values), np.cos(b.th.values)
    X = [s, c, b.fw.values, t * s, t * c]
    if order >= 2:
        X += [0.5 * t ** 2 * s, 0.5 * t ** 2 * c]
    if order >= 3:
        X += [t ** 3 / 6 * s, t ** 3 / 6 * c]
    return np.array(X).T


def wlsq(X, y, e):
    A = X / e[:, None]
    p, *_ = np.linalg.lstsq(A, y / e, rcond=None)
    r = y - X @ p
    C = np.linalg.pinv(A.T @ A)
    return p, C, r, float(np.sum((r / e) ** 2))


def jitter_of(X, y, e, hi=50.0):
    """Jitter that makes reduced chi2 = 1 (0 if already below)."""
    dof = len(y) - X.shape[1]
    f = lambda j: wlsq(X, y, np.hypot(e, j))[3] / dof - 1
    if f(0) <= 0:
        return 0.0
    return brentq(f, 0, hi) if f(hi) < 0 else hi


def linear(b, order=1, jitter=None, clip=None):
    """Return dict(p, err, chi2, dof, jitter, res, lnL). jitter=None fits it; pass a number to fix it."""
    X, y, e = design(b, order), b.w.values, b.s.values
    keep = np.ones(len(y), bool)
    for _ in range(3 if clip else 1):
        j = jitter_of(X[keep], y[keep], e[keep]) if jitter is None else jitter
        p, C, r, chi2 = wlsq(X[keep], y[keep], np.hypot(e[keep], j))
        if not clip:
            break
        keep = np.abs(y - X @ p) < clip * np.hypot(e, j)
    ee = np.hypot(e, j); res = y - X @ p
    return dict(p=dict(zip(NAMES, p)), err=dict(zip(NAMES, np.sqrt(np.diag(C)))), cov=C, chi2=chi2, dof=int(keep.sum()) - X.shape[1],
                jitter=j, res=res, e=ee, keep=keep, lnL=-0.5 * float(np.sum((res[keep] / ee[keep]) ** 2 + np.log(2 * np.pi * ee[keep] ** 2))))


@njit(cache=True)
def kepler(M, e):
    E = M + e * np.sin(M) if e < 0.8 else np.pi * np.ones_like(M)
    for _ in range(60):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E = E - d
        if np.max(np.abs(d)) < 1e-10:
            break
    return E


def _ti(b, P, e, phi, order=1):
    t = b.t.values
    M = np.mod(2 * np.pi * (t / P - phi), 2 * np.pi)
    E = kepler(M, e)
    Xk, Yk = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E)
    s, c = np.sin(b.th.values), np.cos(b.th.values)
    # dRA* = B X + G Y, dDec = A X + F Y
    return np.column_stack([design(b, order), c * Xk, s * Xk, c * Yk, s * Yk])      # ..., A, B, F, G


def campbell(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F
    a = np.sqrt(u + np.sqrt(max(u * u - v * v, 0)))
    inc = np.degrees(np.arccos(np.clip(v / a ** 2, -1, 1)))
    wpO = np.arctan2(B - F, A + G); wmO = np.arctan2(-B - F, A - G)
    return a, inc, np.degrees((wpO + wmO) / 2) % 360, np.degrees((wpO - wmO) / 2) % 180


def orbit_scan(b, pmin=0.03, pmax=10.0, nper=4000, jitter=0.0, order=1, eccs=(0.0, 0.3, 0.6, 0.8), nphi=12, refine=True):
    """Period in years. Circular scan picks the top periods, then an eccentric grid and a local LSQ refinement."""
    y, e = b.w.values, np.hypot(b.s.values, jitter)
    X0 = design(b, order); chi0 = wlsq(X0, y, e)[3]
    f = np.linspace(1 / pmax, 1 / pmin, nper); t = b.t.values
    s, c = np.sin(b.th.values), np.cos(b.th.values)
    chi = np.empty(nper); W = 1 / e
    for i, fr in enumerate(f):
        C, S = np.cos(2 * np.pi * fr * t), np.sin(2 * np.pi * fr * t)
        A = np.column_stack([X0, c * C, s * C, c * S, s * S]) * W[:, None]
        q, rr, *_ = np.linalg.lstsq(A, y * W, rcond=None)
        chi[i] = np.sum((y * W - A @ q) ** 2)
    top = []
    for i in np.argsort(chi):
        if all(abs(f[i] - g) > 0.1 for g in top):
            top.append(f[i])
        if len(top) >= 6:
            break
    best = (np.inf,)
    for fr in top:
        for ec in eccs:
            for ph in np.arange(nphi if ec else 1) / nphi:
                X = _ti(b, 1 / fr, ec, ph, order); ch = wlsq(X, y, e)[3]
                if ch < best[0]:
                    best = (ch, 1 / fr, ec, ph)
    if refine:
        def res(q):
            return wlsq(_ti(b, np.exp(q[0]), 0.97 / (1 + np.exp(-q[1])), q[2], order), y, e)[2] / e
        for ec0 in {best[2], 0.1, 0.5}:
            for ph0 in (best[3], best[3] + 0.33, best[3] + 0.66):
                x0 = [np.log(best[1]), np.log(max(ec0, 0.01) / (0.97 - max(ec0, 0.01))), ph0]
                r = least_squares(res, x0, method="lm", max_nfev=400)
                if 2 * r.cost < best[0]:
                    best = (2 * r.cost, np.exp(r.x[0]), 0.97 / (1 + np.exp(-r.x[1])), r.x[2] % 1)
    ch, P, ec, ph = best
    p, C, r, ch = wlsq(_ti(b, P, ec, ph, order), y, e)
    k = 5 + 2 * (order - 1); A_, B_, F_, G_ = p[k:k + 4]; a, inc, om, Om = campbell(A_, B_, F_, G_)
    return dict(P=P, P_d=P * 365.25, e=ec, phi=ph, a=a, inc=inc, omega=om, Omega=Om, plx=p[2], plx_err=np.sqrt(C[2, 2]),
                chi2=ch, chi2_0=chi0, dchi2=chi0 - ch, dof=len(y) - (k + 7), p=p, res=r, freq=f, pgram=chi0 - chi)


# --- dark-lens deflection ---------------------------------------------------------------------------
def deflect(uE, uN):
    """Centroid shift in units of theta_E for a dark lens; u = (source - lens)/theta_E."""
    u2 = uE ** 2 + uN ** 2
    return uE / (u2 + 2), uN / (u2 + 2)


def magnification(u2):
    return (u2 + 2) / np.sqrt(u2 * (u2 + 4))
