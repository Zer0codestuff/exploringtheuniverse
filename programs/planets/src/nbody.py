"""Three-body fit of eclipse times (rebound IAS15, light travel included). Inner binary edge-on; outer orbit with inclination i3 and node difference dO.
fit parameters: m3 [Msun], P3, e3 cos/sin w3, tau3, inner ecosw, esinw, P1, T0, and optionally i3, dO"""
import sys, numpy as np, pandas as pd, rebound; from scipy.optimize import least_squares, brentq
C = 173.1446; TREF = 2700.
def model(q, M1, M2, tp, ts, i3=90., dO=0.):
    m3, P3, ec3, es3, tp3, ec1, es1, P1, T0 = q; e3 = np.hypot(ec3, es3); w3 = np.arctan2(es3, ec3); e1 = np.hypot(ec1, es1); w1 = np.arctan2(es1, ec1); D = 86400.
    s = rebound.Simulation(); s.units = ('AU', 'day', 'Msun'); s.integrator = 'whfast'; s.dt = P1 / 60; s.t = TREF
    # inner orbit: observer along +z looks down; primary eclipse when the secondary is in front (true longitude 90 deg)
    f = np.pi / 2 - w1; E = 2 * np.arctan(np.sqrt((1 - e1) / (1 + e1)) * np.tan(f / 2)); Mt = E - e1 * np.sin(E); M0 = Mt + 2 * np.pi * (TREF - T0) / P1
    s.add(m=M1); s.add(m=M2, P=P1, e=e1, omega=w1, M=M0, inc=np.pi / 2, Omega=0.); s.add(m=m3, P=P3, e=min(e3, .95), omega=w3, M=2 * np.pi * (TREF - tp3) / P3, inc=np.radians(i3), Omega=np.radians(dO)); s.move_to_com()
    pr, se = [], []; A = np.sort(np.concatenate([tp, ts]))
    def run(times, out):
        S = s.copy(); S.integrator = 'whfast'; S.dt = P1 / 60 * np.sign(times[0][0] - TREF + 1e-9)
        for t, kind in times:
            S.integrate(t, exact_finish_time=1); p = S.particles
            # sky separation along x is closest at rate dx/dvx: two Newton steps on the local two-body relative motion
            x, y, vx, vy = p[1].x - p[0].x, p[1].y - p[0].y, p[1].vx - p[0].vx, p[1].vy - p[0].vy; z = p[1].z - p[0].z; r = np.sqrt(x * x + y * y + z * z); mu = S.G * (M1 + M2); ax, ay = -mu * x / r ** 3, -mu * y / r ** 3
            dt = 0
            for _ in range(4): X, Y, U, V = x + vx * dt + ax * dt ** 2 / 2, y + vy * dt + ay * dt ** 2 / 2, vx + ax * dt, vy + ay * dt; dt -= (X * U + Y * V) / (U * U + V * V + X * ax + Y * ay)
            zb = (M1 * p[0].z + M2 * p[1].z) / (M1 + M2); out[(t, kind)] = dt - zb / C        # observer at +z: nearer means earlier
    ev = sorted([(t, 0) for t in tp] + [(t, 1) for t in ts]); o = {}; run([x for x in ev if x[0] >= TREF], o) if ev[-1][0] >= TREF else None; b = [x for x in ev if x[0] < TREF][::-1]
    if b: run(b, o)
    return np.array([o[(t, 0)] for t in tp]), np.array([o[(t, 1)] for t in ts])
