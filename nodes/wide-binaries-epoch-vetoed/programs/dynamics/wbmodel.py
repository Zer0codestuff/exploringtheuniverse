"""Templates and likelihood for the wide-binary gravity test.

Observable per pair: x = v_sky / sqrt(G M / s) and psi = angle between separation and relative velocity folded to 0..90 deg.
psi depends on the eccentricity distribution but not on the strength of gravity, so the joint (x, psi) fit separates the two.
Gravity enters as x -> sqrt(gamma) x. Components: pure binaries p(e) ~ e^alpha, hidden triples, chance pairs. Noise is added pair-class by pair-class.
"""
import numpy as np
from numba import njit, prange
XE = np.linspace(0, 5, 101); PE = np.linspace(0, 90, 10); AL = np.arange(-0.5, 3.01, 0.25)          # x bins, psi bins, eccentricity slopes


@njit(parallel=True, cache=True)
def orbits3(u):
    """u: n x 5 uniforms (e placeholder handled by caller: u[:,0] is e). Returns vx, vy (along/perp to the separation) in units sqrt(GM/s)."""
    n = len(u); o = np.empty((n, 3))
    for i in prange(n):
        e = u[i, 0]; M = 2 * np.pi * u[i, 1]; w = 2 * np.pi * u[i, 2]; ci = 2 * u[i, 3] - 1
        E = M + .85 * e * np.sign(np.sin(M))
        for _ in range(60):
            d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); E -= d
            if abs(d) < 1e-10: break
        r = 1 - e * np.cos(E); k = np.sqrt(1 - e * e); X, Y = np.cos(E) - e, k * np.sin(E); VX, VY = -np.sin(E) / r, k * np.cos(E) / r
        c, s = np.cos(w), np.sin(w); x, y = c * X - s * Y, (s * X + c * Y) * ci; vx, vy = c * VX - s * VY, (s * VX + c * VY) * ci
        q = np.sqrt(x * x + y * y); f = np.sqrt(q); o[i, 0] = (vx * x + vy * y) / q * f; o[i, 1] = (vy * x - vx * y) / q * f; o[i, 2] = q
    return o


def orbits(u): return orbits3(u)[:, :2]


def edist(rng, n, al): return rng.uniform(0, 1, n) ** (1 / (1 + al)) * 0.9999


def orb(rng, n, al, beta, ec=0):
    """Orbits seen at fixed projected separation s when dN/dlog a ~ a^-beta: the weight of a configuration with rho = s/a is rho^beta (rejection sampling).
    al (eccentricity slope) and beta may be scalars or arrays of length n. ec > 0: e uniform in 0..ec instead."""
    al, beta = np.broadcast_to(np.asarray(al, float), n), np.broadcast_to(beta, n); v = np.empty((n, 2)); todo = np.arange(n)
    while len(todo):
        u = rng.uniform(0, 1, (len(todo), 5)); u[:, 0] = u[:, 0] * ec if ec else edist(rng, len(todo), al[todo]); o = orbits3(u); k = rng.random(len(todo)) < (o[:, 2] / 2) ** beta[todo]; v[todo[k]] = o[k, :2]; todo = todo[~k]
    return v


def hist(v): return np.histogram2d(np.hypot(v[:, 0], v[:, 1]), np.degrees(np.arctan2(np.abs(v[:, 1]), np.abs(v[:, 0]))), [XE, PE])[0]


# ---- hidden inner companions ---------------------------------------------------------------------------------------------------------
def light(m): return np.where(m < .45, .23 * m ** 2.3, np.where(m < 2, m ** 4, 1.4 * m ** 3.5)) * np.where(m < .5, .35, 1.0)      # crude G-band flux, only for photocentres


@njit(parallel=True, cache=True)
def wobble(P, e, w, O, ci, ph, a, tg):
    """Linear fit to the photocentre orbit at epochs tg [yr]: returns pm shift (2) [units of a/yr] and residual rms after a quadratic fit removed/not: rms5, acc."""
    n, m = len(P), len(tg); out = np.empty((n, 4)); t2 = tg ** 2; S1 = tg.sum(); S2 = t2.sum(); D = m * S2 - S1 * S1
    for i in prange(n):
        k = np.sqrt(1 - e[i] ** 2); c, s = np.cos(w[i]), np.sin(w[i]); cO, sO = np.cos(O[i]), np.sin(O[i]); x = np.empty(m); y = np.empty(m)
        for j in range(m):
            M = (2 * np.pi * (tg[j] / P[i] + ph[i])) % (2 * np.pi); E = M + .85 * e[i] * np.sign(np.sin(M))
            for _ in range(60):
                d = (E - e[i] * np.sin(E) - M) / (1 - e[i] * np.cos(E)); E -= d
                if abs(d) < 1e-8: break
            X = np.cos(E) - e[i]; Y = k * np.sin(E); u = c * X - s * Y; v = (s * X + c * Y) * ci[i]; x[j] = a[i] * (cO * u - sO * v); y[j] = a[i] * (sO * u + cO * v)
        bx = (m * (tg * x).sum() - S1 * x.sum()) / D; by = (m * (tg * y).sum() - S1 * y.sum()) / D; ax = (x.sum() - bx * S1) / m; ay = (y.sum() - by * S1) / m
        r = 0.0
        for j in range(m): r += (x[j] - ax - bx * tg[j]) ** 2 + (y[j] - ay - by * tg[j]) ** 2
        out[i, 0] = bx; out[i, 1] = by; out[i, 2] = np.sqrt(r / m / 2); out[i, 3] = 0
    return out


def triples(rng, v, M1, M2, s, dist, thr, logP=(5.03, 2.28), qmin=.05, twin=.0):
    """Add one inner companion to a random component of pairs with outer velocities v (units sqrt(G Mphot/s)).
    Returns perturbed velocities in the same units and a mask of systems surviving the epoch veto (residual rms below thr mas) and hidden from imaging."""
    n = len(v); A = rng.random(n) < .5; m = np.where(A, M1, M2); q = rng.uniform(qmin, 1, n); mc = q * m; lp = rng.normal(*logP, n)
    # the photometric mass m belongs to the blended light: lower the true primary so that the total light is kept
    f = light(mc) / light(m); mp = m / (1 + f) ** .25; mc = q * mp; f = light(mc) / light(mp); P = 10 ** (lp - 2.5626); a = ((mp + mc) * P ** 2) ** (1 / 3)
    ok = (a < s / 5) & (a / dist < 1.0) & (P > 1e-3); e = np.where(P < .03, 0, rng.uniform(0, .95, n)); aph = a * np.abs(q / (1 + q) - f / (1 + f))
    tg = np.linspace(-2.6, 2.4, 45); o = wobble(P, e, rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n), rng.uniform(-1, 1, n), rng.uniform(0, 1, n), aph, tg)     # AU, AU/yr
    vc = 29.7846918 * np.sqrt((M1 + M2) / s); k = np.sqrt((M1 + M2 - m + mp + mc) / (M1 + M2)); w = v * k[:, None] + 4.740470463 * o[:, :2] / vc[:, None]
    return w, ok & (o[:, 2] / dist * 1e3 < thr), ok
