"""Goal K: tools for point lenses of 1e3 to 1e7 suns in front of star fields.
Complex notation, z = east + i north. A lens with squared Einstein radius E (mas^2) shifts a star at z (star minus lens) by E / conj(z) far out. With the relative motion u of star against lens:
shift of the motion = -E conj(u) / conj(z)^2, shift of the acceleration = 2 E conj(u)^2 / conj(z)^3.
NULL: rotating this pattern by any angle gives the pattern of another real motion (the field is a pure 2-phi field), so 'rotated patterns' are no null. The mirrored pattern (z in place of conj z) has the same weights and cannot be made by any lens."""
import numpy as np, numba as nb
G4 = 8.144; RS, R0, RHO0 = 18., 8.2, .0104        # mas^2 per sun and mas of parallax difference; NFW halo with 0.0104 suns per cubic pc here
def dist(plx, e, L):
    """rough distance in kpc from a noisy parallax: maximum of the posterior for a density falling with scale L, on a grid"""
    r = np.geomspace(.05, 60, 400); lp = -.5 * ((1 / r[None] - plx[:, None]) / e[:, None]) ** 2 + 2 * np.log(r) - r / L; return r[lp.argmax(1)]
def halo(l, b, D):
    """dark matter density in suns per cubic pc, D in kpc"""
    r = np.sqrt(R0 ** 2 + D ** 2 - 2 * R0 * D * np.cos(np.radians(l)) * np.cos(np.radians(b))); f = lambda r: 1 / ((r / RS) * (1 + r / RS) ** 2); return RHO0 * f(np.maximum(r, .5)) / f(R0)
@nb.njit(cache=True)
def score(z, r, s2, a, a2, u, v, cap, mirror, rmin, nprop=5):
    """best capped chi2 gain at one trial place. z, r, a: positions relative to the place are z - (u, v) in arcsec, residual motions (mas/yr) and accelerations (mas/yr2) of the stars near it, s2, a2 variances per axis (a2 <= 0: unknown).
    gain = sum of min(|r|^2/s2, cap) - min(|r - c K|^2/s2, cap): one odd star (foreground, binary, blend) can give at most cap, so a high value needs several stars that agree.
    c is proposed by each of the nearest stars and then improved once with the stars it explains."""
    n = len(z); K = np.empty(n, nb.complex128); Q = np.empty(n, nb.complex128); d = np.empty(n)
    for i in range(n):
        w = z[i] - complex(u, v)
        if mirror: w = w.conjugate()
        d[i] = abs(w); q = 1 / w.conjugate() if d[i] >= rmin else 0j; K[i] = q * q; Q[i] = q * q * q
    near = np.argsort(d); T = np.zeros(2); C = np.zeros(2, nb.complex128); m = 0
    for j in near:
        if d[j] < rmin: continue
        m += 1
        if m > nprop: break
        for k in range(2):
            P, y, w2 = (K, r, s2) if k == 0 else (Q, a, a2)
            if w2[j] <= 0: continue
            c = y[j] / P[j]
            for it in range(2):
                g = 0.; num = 0j; den = 0.
                for i in range(n):
                    if w2[i] <= 0 or d[i] < rmin: continue
                    e0 = abs(y[i]) ** 2 / w2[i]; e1 = abs(y[i] - c * P[i]) ** 2 / w2[i]; g += min(e0, cap) - min(e1, cap)
                    if e1 < cap: num += y[i] * P[i].conjugate() / w2[i]; den += abs(P[i]) ** 2 / w2[i]
                if g > T[k]: T[k] = g; C[k] = c
                if den > 0: c = num / den
    return T, C
@nb.njit(parallel=False, cache=True)
def scan(z, r, s2, a, a2, x0, y0, nx, ny, step, rad, rmin, cap, mirror):
    """score on a grid; stars sorted into square bins of side rad"""
    mx, my = int(nx * step / rad) + 3, int(ny * step / rad) + 3; ix = np.empty(len(z), nb.int64)
    for i in range(len(z)): ix[i] = min(max(int((z[i].real - x0) / rad) + 1, 0), mx - 1) + mx * min(max(int((z[i].imag - y0) / rad) + 1, 0), my - 1)
    o = np.argsort(ix); st = np.searchsorted(ix[o], np.arange(mx * my + 1)); T = np.zeros((2, ny, nx), nb.float32); buf = np.empty(4000, nb.int64)
    for q in range(ny):
        v = y0 + q * step; by = int((v - y0) / rad) + 1
        for p in range(nx):
            u = x0 + p * step; bx = int((u - x0) / rad) + 1; n = 0
            for gy in range(by - 1, by + 2):
                for i in o[st[gy * mx + bx - 1]:st[min(gy * mx + bx + 2, mx * my)]]:
                    if (z[i].real - u) ** 2 + (z[i].imag - v) ** 2 < rad * rad and n < 4000: buf[n] = i; n += 1
            if n < 3: continue
            b = buf[:n]; t, c = score(z[b], r[b], s2[b], a[b], a2[b], u, v, cap, mirror, rmin); T[0, q, p] = t[0]; T[1, q, p] = t[1]
    return T
def peaks(T, step, tmin, sep=5.):
    """local maxima, strongest first, none closer than sep arcsec to a stronger one"""
    q, p = np.nonzero(T > tmin); o = np.argsort(-T[q, p]); q, p = q[o], p[o]; K = []
    from scipy.spatial import cKDTree
    if not len(q): return np.zeros((0, 3))
    P = np.c_[p, q] * step; t = cKDTree(P); dead = np.zeros(len(P), bool)
    for i in range(len(P)):
        if dead[i]: continue
        K.append((P[i, 0], P[i, 1], T[q[i], p[i]])); dead[t.query_ball_point(P[i], sep)] = True
    return np.array(K)
@nb.njit(cache=True)
def bend(z, mu, E, zl, ml, t):
    """image path of the main image (arcsec) of every star at the times t, for a lens at zl (arcsec) moving with ml (mas/yr); E in mas^2"""
    o = np.empty((len(z), len(t)), nb.complex128)
    for i in range(len(z)):
        for k in range(len(t)):
            w = (z[i] - zl) + (mu[i] - ml) * t[k] / 1000; L = zl + ml * t[k] / 1000; o[i, k] = L + .5 * w * (1 + np.sqrt(1 + 4 * E[i] * 1e-6 / max(abs(w) ** 2, 1e-12)))
    return o
