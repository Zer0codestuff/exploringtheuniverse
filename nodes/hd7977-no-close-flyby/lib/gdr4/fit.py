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


# lens_* conventions: u = (source - lens)/theta_E = (t-t0)/tE * d + u0 * n - piE * F(t), with d = (sin phi, cos phi) in (E, N) the
# direction of the source relative to the lens, n = (cos phi, -sin phi), and F = (pE, pN) the barycentric parallax factors, so
# w = 5p model + theta_E * [sin th * D_E + cos th * D_N],  D = u/(u^2+2) for a dark lens, and G = G0 - 2.5 log10(fs A + 1 - fs).
def parallax_factors(t, ra, dec):
    """(pE, pN) at Julian years from J2017.5 TCB: fw = sin(th)*pE + cos(th)*pN."""
    import os, sys
    d = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "programs", "allsky")
    if d not in sys.path:
        sys.path.append(d)
    import ephem
    return ephem.factors(np.asarray(t) * ephem.YR + ephem.TREF, ra, dec)


def lens_u(t, pE, pN, t0, tE, u0, phi, piE):
    x = (t - t0) / tE; s, c = np.sin(phi), np.cos(phi)
    return x * s + u0 * c - piE * pE, x * c - u0 * s - piE * pN


def lens_terms(q, b, ph, fs=1.0):
    """Astrometric template (per theta_E) at b and magnitude change at ph for q = (t0, ln tE, u0, phi, ln piE)."""
    a = (q[0], np.exp(q[1]), q[2], q[3], np.exp(q[4]))
    uE, uN = lens_u(b.t.values, b.pE.values, b.pN.values, *a); u2 = uE ** 2 + uN ** 2
    if fs == 1:
        k = 1 / (u2 + 2)
    else:                                                          # luminous lens, relative to the unlensed flux centroid
        A = magnification(u2); k = fs * A / (fs * A + 1 - fs) * (1 + 1 / (u2 + 2)) - fs
    D = np.sin(b.th.values) * uE * k + np.cos(b.th.values) * uN * k
    if ph is None:
        return D, None
    vE, vN = lens_u(ph.t.values, ph.pE.values, ph.pN.values, *a)
    return D, -2.5 * np.log10(fs * magnification(vE ** 2 + vN ** 2) + 1 - fs)


def lens_resid(q, b, ph, jit=0.0, pjit=0.0, fs=1.0, full=False):
    """Whitened residuals with the linear parameters (5p, theta_E, G0) solved analytically."""
    D, dm = lens_terms(q, b, ph, fs); e = np.hypot(b.s.values, jit)
    X = np.column_stack([design(b, 1), D]); p, C, r, _ = wlsq(X, b.w.values, e); out = r / e; m0 = np.nan
    if ph is not None:
        pe = np.hypot(ph.e.values, pjit); y = ph.m.values - dm; W = 1 / pe ** 2; m0 = (y * W).sum() / W.sum()
        out = np.r_[out, (y - m0) / pe]
    return (out, p, C, m0) if full else out


def lens_fit(b, ph=None, ra=None, dec=None, jit=0.0, pjit=0.0, starts=None, nstart=60, seed=0, fs=1.0, tE=(0.02, 5.0), t0=None, u0max=8.0):
    """Joint fit. b: epochs.load frame. ph: DataFrame(t, m, e) or None (astrometry only). Returns the best physical (theta_E > 0) solution."""
    b = b.copy(); b["pE"], b["pN"] = parallax_factors(b.t.values, ra, dec)
    if ph is not None:
        ph = ph.copy(); ph["pE"], ph["pN"] = parallax_factors(ph.t.values, ra, dec)
    g = np.random.default_rng(seed); lo, hi = b.t.min(), b.t.max(); best = None
    L = [lo - 1.5, np.log(tE[0]), -u0max, -20.0, np.log(3e-3)]; U = [hi + 1.5, np.log(tE[1]), u0max, 20.0, np.log(3.0)]
    S = [] if starts is None else [np.asarray(s, float) for s in starts]
    for _ in range(nstart):
        S.append(np.array([g.uniform(lo, hi) if t0 is None else g.normal(*t0), g.uniform(np.log(0.08), np.log(1.5)),
                           g.choice([-1, 1]) * np.exp(g.uniform(np.log(0.15), np.log(4))), g.uniform(-np.pi, np.pi), np.log(g.choice([0.03, 0.1, 0.3]))]))
    for s in S:
        try:
            r = least_squares(lens_resid, np.clip(s, np.add(L, 1e-6), np.subtract(U, 1e-6)), bounds=(L, U), args=(b, ph, jit, pjit, fs), x_scale=[.1, .3, .3, .3, .5], max_nfev=120)
        except (ValueError, np.linalg.LinAlgError):
            continue
        o, p, C, m0 = lens_resid(r.x, b, ph, jit, pjit, fs, True)
        if p[5] > 0 and (best is None or 2 * r.cost < best["chi2"]):
            best = dict(chi2=2 * r.cost, q=r.x, p=p, G0=m0, cov=C, res=o, chi2_ast=float((o[:len(b)] ** 2).sum()), chi2_phot=float((o[len(b):] ** 2).sum()))
    if best:
        q = best["q"]; th, pi = best["p"][5], np.exp(q[4])
        best.update(t0=q[0], tE=np.exp(q[1]), u0=q[2], phi=q[3], piE=pi, thetaE=th, thetaE_err=np.sqrt(best["cov"][5, 5]), plxS=best["p"][2],
                    M=th / (8.144 * pi), DL=1 / (th * pi + max(best["p"][2], 0)), murel=th / np.exp(q[1]))
    return best


def lens_mcmc(b, ph, ra, dec, q0, jit=0.0, pjit=0.0, nstep=3000, nwalk=40, seed=0, fs=1.0, plx_prior=None, prior="flat"):
    """emcee over (t0, ln tE, u0, phi, ln piE, ln theta_E) with the 5p terms and G0 profiled. Flat in the logs, as Kaczmarek et al. 2026."""
    import emcee
    b = b.copy(); b["pE"], b["pN"] = parallax_factors(b.t.values, ra, dec); e = np.hypot(b.s.values, jit); X0 = design(b, 1) / e[:, None]
    if ph is not None:
        ph = ph.copy(); ph["pE"], ph["pN"] = parallax_factors(ph.t.values, ra, dec); W = 1 / (ph.e.values ** 2 + pjit ** 2)
    if plx_prior:
        X0 = np.vstack([X0, [0, 0, 1 / plx_prior[1], 0, 0]])
    Q, _ = np.linalg.qr(X0); lo, hi = b.t.min(), b.t.max(); pin = np.linalg.pinv(X0)

    def lnp(q):
        if not (lo - 1 < q[0] < hi + 1 and np.log(.01) < q[1] < np.log(10) and abs(q[2]) < 10 and abs(q[3]) < 4 * np.pi and np.log(1e-3) < q[4] < np.log(3) and np.log(.02) < q[5] < np.log(30)):
            return -np.inf, np.nan
        D, dm = lens_terms(q[:5], b, ph, fs); y = (b.w.values - np.exp(q[5]) * D) / e
        if plx_prior:
            y = np.r_[y, plx_prior[0] / plx_prior[1]]
        r = y - Q @ (Q.T @ y); l = -0.5 * r @ r
        if ph is not None:
            z = ph.m.values - dm; z = z - (z * W).sum() / W.sum(); l -= 0.5 * (z * z * W).sum()
        return l, (pin[2] @ y)
    g = np.random.default_rng(seed); p0 = np.asarray(q0) + g.normal(size=(nwalk, 6)) * [.005, .02, .02, .02, .05, .02]
    s = emcee.EnsembleSampler(nwalk, 6, lnp); s.run_mcmc(p0, nstep, progress=False)
    c = s.get_chain(discard=nstep // 3, thin=5, flat=True); plx = s.get_blobs(discard=nstep // 3, thin=5, flat=True).astype(float)
    M = np.exp(c[:, 5] - c[:, 4]) / 8.144; DL = 1 / (np.exp(c[:, 5] + c[:, 4]) + np.maximum(plx, 1e-3))
    return dict(chain=c, plxS=plx, M=M, DL=DL, lnp=s.get_log_prob(discard=nstep // 3, thin=5, flat=True), acc=s.acceptance_fraction.mean())
