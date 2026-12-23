"""Kepler fit of one companion to a table of transit means (scan_angle, along-scan position w, motion and calibration terms fitted linearly at the same time)"""
import numpy as np; from scipy.optimize import least_squares
def offsets(q, t, Ms, plx):
    """motion of the star (east, north) in mas. q = ln P[d], sqrt(e) sin w, sqrt(e) cos w, mean anomaly at t = 0 (J2017.5), cos i, node, ln m[Jupiter]"""
    P = np.exp(q[0]) / 365.25; e = min(q[1] ** 2 + q[2] ** 2, .97); w = np.arctan2(q[1], q[2]); m = np.exp(q[6]) * 9.5458e-4; a = m / (Ms + m) * ((Ms + m) * P * P) ** (1 / 3) * plx; M = np.mod(2 * np.pi * t / P + q[3] + np.pi, 2 * np.pi) - np.pi; E = M + e * np.sin(M)
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    L = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)) + w; r = a * (1 - e * np.cos(E)); return r * (np.cos(L) * np.sin(q[5]) + np.sin(L) * np.cos(q[5]) * q[4]), r * (np.cos(L) * np.cos(q[5]) - np.sin(L) * np.sin(q[5]) * q[4])
def refit(t, Ms, plx, P, m, starts=16):
    t = t.dropna(axis=1, how='all'); nu = [c for c in t if c.startswith('nuis') and not c.endswith('sigma')]; S, C = np.sin(t.scan_angle.values), np.cos(t.scan_angle.values); T = t.t.values; X = np.column_stack([S, C, t.parallax_factor, T * S, T * C] + [t[c] for c in nu]); k = len(nu); pr = np.zeros((k, X.shape[1])); pr[np.arange(k), 5 + np.arange(k)] = [1 / t[c + '_sigma'].iloc[0] for c in nu]
    Q = np.linalg.qr(np.vstack([X / t.sigma.values[:, None], pr]))[0]; f = lambda y: (lambda z: z - Q @ (Q.T @ z))(np.r_[y / t.sigma.values, np.zeros(k)]); c0 = (f(t.w.values) ** 2).sum(); g = np.random.default_rng(0); best = None
    def res(q): E, N = offsets(q, T, Ms, plx); return f(t.w.values - S * E - C * N)
    for _ in range(starts):
        z = least_squares(res, [np.log(P) + .05 * g.normal(), *(.3 * g.normal(size=2)), g.uniform(0, 6.28), g.uniform(-.9, .9), g.uniform(0, 6.28), np.log(m)], bounds=([np.log(20), -.97, -.97, -60, -.9999, -60, -5], [np.log(3e4), .97, .97, 60, .9999, 60, 7]), x_scale=[.05, .3, .3, 1, .5, 1, .5], max_nfev=80); best = z if best is None or z.cost < best.cost else best
    V = np.linalg.pinv(best.jac.T @ best.jac) * max(1, 2 * best.cost / max(len(t) - 12, 1)); q = best.x; return dict(c0=c0, c1=2 * best.cost, n=len(t), P=np.exp(q[0]), eP=np.exp(q[0]) * np.sqrt(V[0, 0]), m=np.exp(q[6]), em=np.exp(q[6]) * np.sqrt(V[6, 6]))
