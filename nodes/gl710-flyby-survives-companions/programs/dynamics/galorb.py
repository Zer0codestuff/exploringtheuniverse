"""Relative Sun-star orbits in an axisymmetric Milky Way potential (numba, leapfrog in Galactocentric Cartesian coordinates).

Units pc, km/s, Myr. Potential: Miyamoto-Nagai disk, NFW halo and cutoff bulge in the proportions of MWPotential2014
(Bovy 2015), scaled to v_c(R0). perihelion() returns time [Myr], distance [pc] and speed [km/s] of the closest approach.
"""
import numpy as np
from numba import njit, prange
from scipy.special import gammainc

KMS = 1.0227121650537077            # pc/Myr per km/s
R0, Z0, VC = 8178.0, 20.8, 233.4    # pc, pc, km/s
USUN = np.array([11.1, 12.24, 7.25])
AG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445],
               [-0.8676661490, -0.1980763734, 0.4559837762]])
_F = R0 / 8000.0
AD, BD, RS, RCUT = 3000.0 * _F, 280.0 * _F, 16000.0 * _F, 1900.0 * _F
# bulge: rho ~ r^-1.8 exp(-(r/rc)^2); enclosed mass fraction ~ P(0.6, (r/rc)^2). Tabulated on x=(r/rc)^2
_X = np.linspace(0, 60, 6001); _B = gammainc(0.6, _X)
_fd0 = R0 ** 2 / (R0 ** 2 + (AD + BD) ** 2) ** 1.5                       # v^2/GM for the disk at R0
_fh0 = (np.log1p(R0 / RS) - (R0 / RS) / (1 + R0 / RS)) / R0
_fb0 = gammainc(0.6, (R0 / RCUT) ** 2) / R0


def params(vc=VC, disk=0.60, halo=0.35, bulge=0.05):
    v2 = (vc * KMS) ** 2
    return np.array([disk * v2 / _fd0, halo * v2 / _fh0, bulge * v2 / _fb0])


@njit(fastmath=True, cache=True)
def acc(x, y, z, G):
    R2 = x * x + y * y; sz = np.sqrt(z * z + BD * BD); q = AD + sz
    d3 = (R2 + q * q) ** -1.5
    r2 = R2 + z * z; r = np.sqrt(r2); u = r / RS
    k = np.minimum(r2 / RCUT ** 2, 59.98) / 0.01; i = int(k); mb = _B[i] + (k - i) * (_B[i + 1] - _B[i])
    s = G[1] * (np.log1p(u) - u / (1 + u)) / (r2 * r) + G[2] * mb / (r2 * r)
    a = -G[0] * d3 - s
    return a * x, a * y, -G[0] * d3 * q / sz * z - s * z


@njit(fastmath=True, cache=True)
def _one(p, v, sv, G, tmax, dt):
    """Closest approach over 0..tmax (sign of dt sets the direction)."""
    X = np.array([-R0, 0.0, Z0]); V = sv * KMS
    Y = X + p; W = V + v * KMS
    n = int(abs(tmax / dt)); best = 1e30; tb = 0.0; vb = 0.0; t = 0.0
    a = acc(X[0], X[1], X[2], G); c = acc(Y[0], Y[1], Y[2], G)
    for i in range(n + 1):
        d = Y - X; w = W - V                               # straight-line refinement inside each step
        w2 = w[0] ** 2 + w[1] ** 2 + w[2] ** 2; dw = d[0] * w[0] + d[1] * w[1] + d[2] * w[2]
        h = -dw / w2
        if h * dt < 0 and i > 0: h = 0.0
        if abs(h) > abs(dt): h = dt
        if i == 0 and h * dt < 0: h = 0.0
        q = (d[0] + h * w[0]) ** 2 + (d[1] + h * w[1]) ** 2 + (d[2] + h * w[2]) ** 2
        if q < best: best = q; tb = t + h; vb = np.sqrt(w2)
        for k in range(3): V[k] += .5 * dt * a[k]; W[k] += .5 * dt * c[k]; X[k] += dt * V[k]; Y[k] += dt * W[k]
        a = acc(X[0], X[1], X[2], G); c = acc(Y[0], Y[1], Y[2], G)
        for k in range(3): V[k] += .5 * dt * a[k]; W[k] += .5 * dt * c[k]
        t += dt
    return tb, np.sqrt(best), vb / KMS


@njit(parallel=True, cache=True)
def _many(P, V, sv, G, tmax, dt):
    n = len(P); o = np.empty((n, 3))
    for i in prange(n): o[i] = _one(P[i], V[i], sv, G, tmax[i], dt[i])
    return o


def state(ra, dec, plx, pmra, pmdec, rv):
    """Heliocentric Galactic position [pc] and velocity [km/s]; angles in deg, mas, mas/yr, km/s."""
    ra, dec, plx, pmra, pmdec, rv = np.broadcast_arrays(*[np.asarray(q, float) for q in (ra, dec, plx, pmra, pmdec, rv)])
    a, d = np.radians(ra), np.radians(dec); r = 1000 / plx; k = 4.740470463 / plx
    ca, sa, cd, sd = np.cos(a), np.sin(a), np.cos(d), np.sin(d)
    e = np.array([cd * ca, cd * sa, sd]); p = np.array([-sa, ca, 0 * ca]); q = np.array([-sd * ca, -sd * sa, cd])
    x = e * r; v = e * rv + p * (k * pmra) + q * (k * pmdec)
    return (AG @ x).T, (AG @ v).T


def perihelion(ra, dec, plx, pmra, pmdec, rv, G=None, vc=VC, usun=USUN, nstep=400, pad=1.3, tcap=60.0, dtmax=0.05):
    """Closest approach; integrates to pad x the straight-line time (at most tcap Myr)."""
    G = params(vc) if G is None else G
    P, V = state(ra, dec, plx, pmra, pmdec, rv); P, V = np.atleast_2d(P), np.atleast_2d(V)
    tl = -(P * V).sum(1) / (V ** 2).sum(1) / KMS
    T = np.sign(tl) * np.minimum(np.abs(tl) * pad + 0.05, tcap); n = np.maximum(nstep, np.abs(T) / dtmax)
    o = _many(np.ascontiguousarray(P), np.ascontiguousarray(V), np.array([usun[0], vc + usun[1], usun[2]]), G, T, T / n)
    return o[:, 0], o[:, 1], o[:, 2]
