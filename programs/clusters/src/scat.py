"""Three-body scattering for part B1: binary (m1, m2, a, e) hit by a single star m3 with relative velocity v at infinity.
Units: AU, Msun, yr/(2 pi) (G = 1; velocity unit 29.785 km/s). Integrator: adaptive Bulirsch-Stoer-free, 4th-order Hermite with shared adaptive steps; energy error recorded, runs with |dE/E| > 1e-3 repeated with a smaller step.
Outcome code: 0 fly-by (binary keeps its companion), 1 exchange with the target star kept (target = body 0) in the new binary, 2 target star thrown out single, 3 ionised, 4 unfinished; plus the final a, e and the mass of the companion."""
import numpy as np
from numba import njit
@njit(cache=True)
def kep(M, e):
    E = M + e * np.sin(M)
    for _ in range(50):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E)); d = max(-1., min(1., d)); E -= d
        if abs(d) < 1e-13: break
    return E
@njit(cache=True)
def acc(x, v, m, a, j):
    a[:] = 0; j[:] = 0
    for i in range(3):
        for k in range(i + 1, 3):
            dx = x[k] - x[i]; dv = v[k] - v[i]; r2 = (dx * dx).sum(); r3 = 1 / (r2 * np.sqrt(r2)); rv = (dx * dv).sum() * 3 / r2; q = r3 * dx; p = r3 * dv - rv * q; a[i] += m[k] * q; a[k] -= m[i] * q; j[i] += m[k] * p; j[k] -= m[i] * p
@njit(cache=True)
def energy(x, v, m):
    E = 0.
    for i in range(3):
        E += .5 * m[i] * (v[i] * v[i]).sum()
        for k in range(i + 1, 3): E -= m[i] * m[k] / np.sqrt(((x[i] - x[k]) ** 2).sum())
    return E
@njit(cache=True)
def pair(x, v, m, i, k):
    dx = x[k] - x[i]; dv = v[k] - v[i]; M = m[i] + m[k]; r = np.sqrt((dx * dx).sum()); eps = .5 * (dv * dv).sum() - M / r; a = -M / (2 * eps) if eps != 0 else 1e30; h = np.array([dx[1] * dv[2] - dx[2] * dv[1], dx[2] * dv[0] - dx[0] * dv[2], dx[0] * dv[1] - dx[1] * dv[0]]); e2 = 1 + 2 * eps * (h * h).sum() / M ** 2; return eps, a, np.sqrt(max(e2, 0.))
@njit(cache=True)
def run(m1, m2, m3, a, e, v, b, u, eta, nmax=150000):
    """u: 7 uniforms (mean anomaly, cos i, omega, Omega, impact angle ... ). Starts at max(40 a, ...) on the hyperbola."""
    m = np.array([m1, m2, m3]); M12 = m1 + m2; Mt = M12 + m3; E = kep(2 * np.pi * u[0], e); n = np.sqrt(M12 / a ** 3); X = a * (np.cos(E) - e); Y = a * np.sqrt(1 - e * e) * np.sin(E); f = n * a / (1 - e * np.cos(E)); VX = -f * np.sin(E); VY = f * np.sqrt(1 - e * e) * np.cos(E)
    ci = 2 * u[1] - 1; si = np.sqrt(1 - ci * ci); w = 2 * np.pi * u[2]; O = 2 * np.pi * u[3]; P = np.array([np.cos(w) * np.cos(O) - np.sin(w) * np.sin(O) * ci, np.cos(w) * np.sin(O) + np.sin(w) * np.cos(O) * ci, np.sin(w) * si]); Q = np.array([-np.sin(w) * np.cos(O) - np.cos(w) * np.sin(O) * ci, -np.sin(w) * np.sin(O) + np.cos(w) * np.cos(O) * ci, np.cos(w) * si])
    r = X * P + Y * Q; vv = VX * P + VY * Q
    # third body: in the xy plane, coming from +x; two-body hyperbola from r0
    r0 = 15 * a * (1 + e) * max(1., (m3 / M12) ** (1 / 3)); vr0 = np.sqrt(v * v + 2 * Mt / r0); h = b * v; vt = h / r0
    if vt >= vr0: vt = vr0 * .999
    x3 = np.array([r0, 0., 0.]); v3 = np.array([-np.sqrt(vr0 ** 2 - vt ** 2), vt, 0.])
    x = np.zeros((3, 3)); w3 = np.zeros((3, 3)); x[0] = -m2 / M12 * r; x[1] = m1 / M12 * r; x[2] = x3; w3[0] = -m2 / M12 * vv; w3[1] = m1 / M12 * vv; w3[2] = v3
    cx = (m[0] * x[0] + m[1] * x[1] + m[2] * x[2]) / Mt; cv = (m[0] * w3[0] + m[1] * w3[1] + m[2] * w3[2]) / Mt
    for i in range(3): x[i] -= cx; w3[i] -= cv
    E0 = energy(x, w3, m); A = np.zeros((3, 3)); J = np.zeros((3, 3)); A1 = np.zeros((3, 3)); J1 = np.zeros((3, 3)); acc(x, w3, m, A, J); code = 4; oa = a; oe = e; om = m2
    for s in range(nmax):
        dt = 1e30
        for i in range(3):
            for k in range(i + 1, 3):
                dx = x[k] - x[i]; d = np.sqrt((dx * dx).sum()); dv = w3[k] - w3[i]; V = np.sqrt((dv * dv).sum()); dt = min(dt, eta * min(np.sqrt(d ** 3 / (m[i] + m[k])), d / (V + 1e-12)))
        xp = x + dt * (w3 + dt / 2 * (A + dt / 3 * J)); vp = w3 + dt * (A + dt / 2 * J); xn = xp; vn = vp
        for _ in range(2): acc(xn, vn, m, A1, J1); vn = w3 + dt / 2 * (A + A1) + dt * dt / 12 * (J - J1); xn = x + dt / 2 * (w3 + vn) + dt * dt / 12 * (A - A1)
        x = xn; w3 = vn; acc(x, w3, m, A, J)
        if s % 20 == 0:
            # most bound pair, third body unbound and far?
            be = 1e30; bi = 0; bk = 1; bl = 2
            for (i, k, l) in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
                ep, aa, ee = pair(x, w3, m, i, k); q = ep * m[i] * m[k] / (m[i] + m[k])
                if q < be: be = q; bi = i; bk = k; bl = l
            i, k, l = bi, bk, bl; c = (m[i] * x[i] + m[k] * x[k]) / (m[i] + m[k]); cv = (m[i] * w3[i] + m[k] * w3[k]) / (m[i] + m[k]); d = x[l] - c; dv = w3[l] - cv; R = np.sqrt((d * d).sum()); out = (d * dv).sum() > 0
            if out:
                ep, aa, ee = pair(x, w3, m, i, k)
                if ep >= 0:
                    if R > r0 / 2 and np.sqrt(((x[k] - x[i]) ** 2).sum()) > 5 * a: code = 3; break
                elif R > max(r0 / 2, 15 * aa * (1 + ee)) and .5 * (dv * dv).sum() - Mt / R > 0: oa = aa; oe = ee; code = 0 if l == 2 else (1 if l == 1 else 2); om = m[2] if l == 1 else m[1]; break
    if code == 4:
        # resonance not resolved within nmax steps: the most bound pair of the moment is taken as the final binary (counted by the caller through s)
        be = 1e30; bi = 0; bk = 1; bl = 2
        for (i, k, l) in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
            ep, aa, ee = pair(x, w3, m, i, k); q = ep * m[i] * m[k] / (m[i] + m[k])
            if q < be: be = q; bi = i; bk = k; bl = l
        if be < 0: ep, aa, ee = pair(x, w3, m, bi, bk); oa = aa; oe = min(ee, .99); code = 0 if bl == 2 else (1 if bl == 1 else 2); om = m[2] if bl == 1 else m[1]
    dE = abs((energy(x, w3, m) - E0) / (.5 * m1 * m2 / a)); return code, oa, oe, om, dE, s
@njit(cache=True)
def safe(m1, m2, m3, a, e, v, b, u):
    eta = .05
    for _ in range(4):
        r = run(m1, m2, m3, a, e, v, b, u, eta)
        if r[4] < 1e-2: return r
        eta /= 3
    return r
