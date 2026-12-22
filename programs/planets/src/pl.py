"""Core models for the planet search: exact stellar motion, calibration nuisance columns, batched periodogram, Kepler fit.

A star is a DataFrame b (build.py columns). Along-scan model per transit:
  w = exact 5p motion (perspective acceleration, parallax change, parallax x motion cross terms) + nuisance templates + orbit
"""
import sys, os; sys.path.insert(0, '.'); sys.path.insert(0, 'programs/allsky')
import numpy as np, pandas as pd
from scipy.optimize import least_squares
import ephem
from gdr4.fit import kepler, campbell
AU_KMS = 4.740470463; MAS = np.radians(1 / 3.6e6); ME = 3.0034893e-6; MJ = 9.5458e-4
O = 'programs/planets/out/'


def geom(b, ra, dec):
    """(pE, pN, pR): parallax displacement components for unit parallax, east, north, radial."""
    P = ephem.pos(b.tob.values * ephem.YR + ephem.TREF); e, n, r = ephem.triad(np.array([ra]), np.array([dec]))
    return -P @ e[0], -P @ n[0], -P @ r[0]


def nlcorr(b, g, plx, pmra, pmdec, rv, x0=0., y0=0.):
    """Along-scan difference exact minus linear motion [mas]. rv in km/s. g = geom()."""
    t = b.t.values; mur = rv / AU_KMS * plx * MAS            # rad/yr -> fractional distance change per year
    D = 1 + mur * t + plx * MAS * g[2]
    x, y = x0 + pmra * t + plx * g[0], y0 + pmdec * t + plx * g[1]
    return (np.sin(b.th.values) * x + np.cos(b.th.values) * y) * (1 / D - 1)


def base(b, order=1):
    t, s, c = b.t.values, np.sin(b.th.values), np.cos(b.th.values)
    X = [s, c, b.fw.values, t * s, t * c]
    if order >= 2: X += [0.5 * t ** 2 * s, 0.5 * t ** 2 * c]
    if order >= 3: X += [t ** 3 / 6 * s, t ** 3 / 6 * c]
    return np.array(X).T


def solve(X, y, e):
    """Weighted LSQ with column scaling. Returns p, cov, residual, chi2"""
    A = X / e[:, None]; sc = np.sqrt((A ** 2).sum(0)); sc[sc == 0] = 1
    U, S, V = np.linalg.svd(A / sc, full_matrices=False); k = S > 1e-9 * S[0]
    p = (V[k].T / S[k]) @ (U[:, k].T @ (y / e)); C = (V[k].T / S[k] ** 2) @ V[k]
    r = y - X @ (p / sc)
    return p / sc, C / np.outer(sc, sc), r, float(((r / e) ** 2).sum())


def prep(b, rv=0., ra=None, dec=None, order=1, jit=0.03, clip=5., iters=3, extra=None):
    """Linearise: subtract the exact-motion correction, clip outliers. Returns (b_clean, X, y, fit dict)."""
    g = geom(b, ra, dec) if ra is not None else None
    y0 = b.w.values; X = base(b, order); y = y0.copy(); keep = np.ones(len(b), bool); e = np.hypot(b.s.values, jit)
    if extra is not None: X = np.column_stack([X, extra])
    for _ in range(iters + 2):
        p, C, r, chi = solve(X[keep], y[keep], e[keep]); r = y - X @ p
        if g is not None: y = y0 - nlcorr(b, g, p[2], p[3], p[4], rv, p[0], p[1])
        sc = max(1.0, 1.4826 * np.median(np.abs(r[keep] / e[keep])))
        k2 = np.abs(r) < clip * sc * e
        if (k2 == keep).all() and _ > 1: break
        keep = k2
    p, C, r, chi = solve(X[keep], y[keep], e[keep])
    return b[keep].reset_index(drop=True), X[keep], y[keep], dict(p=p, C=C, r=r, chi=chi, e=e[keep], keep=keep)


def fgrid(pmin=30., pmax=6000., os_=8, T=5.5):
    """frequencies in 1/yr"""
    return np.arange(365.25 / pmax, 365.25 / pmin, 1 / (os_ * T))


def pgram(b, X, y, e, f):
    """Delta chi2 of adding a circular orbit (4 linear terms) at each frequency, for one or many data vectors y (..., N)."""
    W = 1 / e; Q, _ = np.linalg.qr(X * W[:, None]); t = b.t.values
    s, c = np.sin(b.th.values) * W, np.cos(b.th.values) * W
    a = 2 * np.pi * np.outer(f, t); C, S = np.cos(a), np.sin(a)
    A = np.stack([c * C, s * C, c * S, s * S], -1)                       # nf, N, 4
    A = A - np.einsum('nk,fkj->fnj', Q, np.einsum('nk,fnj->fkj', Q, A))
    G = np.einsum('fni,fnj->fij', A, A); Y = np.atleast_2d(y) * W; Y = Y - (Y @ Q) @ Q.T
    B = np.einsum('fni,mn->fmi', A, Y)                                    # nf, m, 4
    G = G + 1e-6 * np.einsum('fii->f', G)[:, None, None] * np.eye(4) + 1e-30 * np.eye(4)
    z = np.linalg.solve(G, np.swapaxes(B, 1, 2)); P = np.einsum('fmi,fim->fm', B, z)
    return P[:, 0] if np.ndim(y) == 1 else P.T


def kcols(b, P, e, ph):
    """Thiele-Innes columns for A, B, F, G. P in days, ph = periastron phase at J2017.5"""
    M = np.mod(2 * np.pi * (b.t.values * 365.25 / P - ph), 2 * np.pi); E = kepler(M, e)
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); s, c = np.sin(b.th.values), np.cos(b.th.values)
    return np.column_stack([c * x, s * x, c * y, s * y])


def kfit(b, X, y, e, P0, emax=0.95, eccs=(0.02, 0.3, 0.6)):
    """Local Kepler fit around P0 (days). Returns dict with orbit, chi2 and full linear solution."""
    y_ = y / e; W = 1 / e[:, None]; Q, _ = np.linalg.qr(X * W); yq = y_ - Q @ (Q.T @ y_)
    def res(q):
        ec = emax / (1 + np.exp(-q[1])); A = kcols(b, np.exp(q[0]), ec, q[2]) * W; A = A - Q @ (Q.T @ A)
        p, *_ = np.linalg.lstsq(A, yq, rcond=1e-8); return yq - A @ p
    best = None
    for ec in eccs:
        for ph in np.arange(4) / 4 if ec > 0.1 else (0.,):
            r = least_squares(res, [np.log(P0), np.log(ec / (emax - ec)), ph], method='lm', max_nfev=200)
            if best is None or r.cost < best.cost: best = r
    P, ec, ph = np.exp(best.x[0]), emax / (1 + np.exp(-best.x[1])), best.x[2] % 1
    K = kcols(b, P, ec, ph); p, C, r, chi = solve(np.column_stack([X, K]), y, e); a, inc, om, Om = campbell(*p[-4:])
    return dict(P=P, e=ec, ph=ph, a=a, inc=inc, om=om, Om=Om, plx=p[2], chi=chi, r=r, p=p, TI=p[-4:])


def mass(a, plx, P, M):
    """companion mass [Msun] from photocentre semi-major axis a [mas], P [days], host mass M; dark companion."""
    k = (a / plx) / (P / 365.25) ** (2 / 3); m = k * M ** (2 / 3)
    for _ in range(50): m = k * (M + m) ** (2 / 3)
    return m
