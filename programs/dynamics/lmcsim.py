"""Milky Way + LMC + SMC with a moving Milky Way (reflex motion), in the frame of the Milky Way centre. Orbits of the Clouds, trace-back of stars, forward runs of ejected stars.
Potentials: Milky Way = Miyamoto-Nagai disc + Hernquist bulge + NFW halo; LMC = Hernquist halo with the measured mass inside 8.7 kpc + Miyamoto-Nagai disc; SMC = Hernquist. Units kpc, km/s, Msun, Myr."""
import numpy as np, astropy.units as u; from numba import njit, prange; from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential
G = 4.30091e-6; KP = 1.02271e-3; K = 4.74047
@njit(cache=True, fastmath=True)
def amw(x, y, z, m, o):
    r = np.sqrt(x*x + y*y + z*z) + 1e-4; f = -G * (m[0] * (np.log(1 + r / m[1]) - r / (m[1] + r)) / r**3 + 5e9 / (r * (r + 1.)**2)); B = np.sqrt(z*z + .28**2); q = (x*x + y*y + (3. + B)**2)**-1.5 * G * 6.8e10; o[0] = f * x - q * x; o[1] = f * y - q * y; o[2] = f * z - q * z * (3. + B) / B
@njit(cache=True, fastmath=True)
def aher(x, y, z, M, a, o): r = np.sqrt(x*x + y*y + z*z) + 1e-3; f = -G * M / (r * (r + a)**2); o[0] += f * x; o[1] += f * y; o[2] += f * z
@njit(cache=True, fastmath=True)
def acc(x, i, m, P, S, F, p, nz, o):
    amw(x[0], x[1], x[2], m, o); dx, dy, dz = x[0] - P[i, 0], x[1] - P[i, 1], x[2] - P[i, 2]; aher(dx, dy, dz, p[0], p[1], o); aher(x[0] - S[i, 0], x[1] - S[i, 1], x[2] - S[i, 2], p[2], 2., o)
    h = dx * nz[0] + dy * nz[1] + dz * nz[2]; B = np.sqrt(h*h + .35**2); R2 = dx*dx + dy*dy + dz*dz - h*h; q = G * 2.5e9 * (R2 + (1.5 + B)**2)**-1.5; c = q * ((1.5 + B) / B - 1) * h      # LMC disc
    o[0] -= q * dx + c * nz[0] + F[i, 0]; o[1] -= q * dy + c * nz[1] + F[i, 1]; o[2] -= q * dz + c * nz[2] + F[i, 2]
@njit(cache=True, parallel=True, fastmath=True)
def track(x0, v0, k0, back, dt, m, P, W, S, F, p, nz, src, tmax):
    """back: from now (step 0) into the past, returns for every star the time integral of the source functions; forward: from step k0 to now."""
    n = len(x0); L = np.zeros((n, 3)); best = np.full((n, 6), 1e9); X, V = x0.copy(), v0.copy()
    for s in prange(n):
        x, v, a = X[s], V[s], np.zeros(3); s_ = dt * KP * (-1. if back else 1.); i = 0 if back else k0[s]; e = len(P) - 1 if back else k0[s]; acc(x, i, m, P, S, F, p, nz, a)
        for j in range(e):
            for q in range(3): v[q] += .5 * s_ * a[q]; x[q] += s_ * v[q]
            i += 1 if back else -1; acc(x, i, m, P, S, F, p, nz, a)
            for q in range(3): v[q] += .5 * s_ * a[q]
            if back:
                d0, d1, d2 = x[0] - P[i, 0], x[1] - P[i, 1], x[2] - P[i, 2]; r2 = d0*d0 + d1*d1 + d2*d2
                if r2 < best[s, 0]: best[s, 0] = r2; best[s, 1] = i * dt; best[s, 2] = np.sqrt((v[0] - W[i, 0])**2 + (v[1] - W[i, 1])**2 + (v[2] - W[i, 2])**2); best[s, 3], best[s, 4], best[s, 5] = d0, d1, d2
                if i * dt > tmax: continue
                c0, c1, c2 = d0 - src[5], d1 - src[6], d2 - src[7]; q2 = c0*c0 + c1*c1 + c2*c2; w0, w1, w2 = v[0] - W[i, 0], v[1] - W[i, 1], v[2] - W[i, 2]
                if q2 < 16 * src[0]**2:
                    z = np.sqrt(w0*w0 + w1*w1 + w2*w2)
                    if src[3] < z < src[4]: L[s, 0] += dt * np.exp(-.5 * q2 / src[0]**2) / (2 * np.pi * src[0]**2)**1.5 * z**(-src[2] - 2)
                h = d0 * nz[0] + d1 * nz[1] + d2 * nz[2]
                if abs(h) < 1.6 and r2 < 225:
                    e0, e1, e2 = d0 - h * nz[0], d1 - h * nz[1], d2 - h * nz[2]; R = np.sqrt(e0*e0 + e1*e1 + e2*e2) + 1e-6; vr = -src[8] * min(R / 2.5, 1.) / R; z = np.sqrt((w0 - vr * (nz[1] * e2 - nz[2] * e1))**2 + (w1 - vr * (nz[2] * e0 - nz[0] * e2))**2 + (w2 - vr * (nz[0] * e1 - nz[1] * e0))**2)
                    if src[3] < z < src[4]: f = dt * np.exp(-R / src[1] - .5 * (h / .4)**2) / (2 * np.pi * src[1]**2 * .4 * 2.5066) * z**(-src[2] - 2); L[s, 1] += f; L[s, 2] += f * z
    best[:, 0] = np.sqrt(best[:, 0]); return X, V, L, best
class Sim:
    """ML total LMC mass; a from the mass inside 8.7 kpc unless given; MW virial mass of the halo; D, pm, rv, centre of the LMC; sun = (R0, z0, U, V, W)"""
    def __init__(s, ML=1.5e11, M87=1.7e10, MW=1e12, c=13., D=49.6, pm=(1.858, .385), rv=262.2, cen=(81.28, -69.78), smc=(62.4, .70, -1.23, 145.6), MS=5e9, sun=(8.178, .0208, 11.1, 245.6, 7.25), inc=34., lon=139., vrot=85., RD=1.5, reflex=1., fric=1., T=400., dt=.5):
        s.fr = Galactocentric(galcen_distance=sun[0] * u.kpc, z_sun=sun[1] * u.kpc, galcen_v_sun=CartesianDifferential(np.array(sun[2:]) * u.km / u.s)); s.dt, s.T, s.n = dt, T, int(T / dt); s.vrot, s.RD, s.D, s.cen, s.pm, s.rv = vrot, RD, D, cen, pm, rv
        rs = 20.; mh = MW - 7.3e10; cc = 260 / rs; s.m = np.array([mh / (np.log(1 + cc) - cc / (1 + cc)), rs]); q = np.sqrt(M87 / ML); s.a = 8.7 * (1 - q) / q; s.p = np.array([ML, s.a, MS]); X, V = s.gc(*cen, D, *pm, rv); XS, VS = s.gc(13.2, -72.8, *smc)
        # disc of the LMC: line of nodes lon (east of north), near side at lon - 90 (north-east), rotation clockwise on the sky
        E = lambda ra, de: s.gc(ra, de, D, 0, 0, 0)[0]; los = X - E(*cen) * 0 - np.array([-sun[0], 0, sun[1]]); los /= np.linalg.norm(los); no = E(cen[0], cen[1] + .01) - X; no -= no @ los * los; no /= np.linalg.norm(no); ea = E(cen[0] + .01, cen[1]) - X; ea -= ea @ los * los; ea -= ea @ no * no; ea /= np.linalg.norm(ea)
        i, t = np.radians(inc), np.radians(lon); s.e1 = np.cos(t) * no + np.sin(t) * ea; near = np.cos(t - np.pi / 2) * no + np.sin(t - np.pi / 2) * ea; s.e2 = np.cos(i) * near - np.sin(i) * los; s.nz = np.cross(s.e1, s.e2); s.nz *= np.sign(-s.nz @ los)      # normal points to the Sun, so counterclockwise about it = counterclockwise on the sky
        P, W, S, U, F = [X], [V], [XS], [VS], []; x, v, y, w = X.copy(), V.copy(), XS.copy(), VS.copy()
        def A(x, v, y):
            a, b, f = np.zeros(3), np.zeros(3), np.zeros(3); amw(*x, s.m, a); aher(*(x - y), MS, 2., a); amw(*y, s.m, b); aher(*(y - x), ML, s.a, b); aher(*(-x), ML, s.a, f); aher(*(-y), MS, 2., f); f *= reflex
            if fric: r = np.linalg.norm(x); V_ = np.linalg.norm(v); rho = s.m[0] / (4 * np.pi * r * (r + rs)**2); sg = np.sqrt(G * s.m[0] * (np.log(1 + r / rs) - r / (r + rs)) / r / 2); from math import erf; ch = V_ / sg / 2**.5; a -= fric * 4 * np.pi * G**2 * ML * rho * np.log(max(r / (1.6 * s.a), 1.05)) * (erf(ch) - 2 * ch / np.pi**.5 * np.exp(-ch**2)) * v / V_**3
            return a - f, b - f, f
        a, b, f = A(x, v, y); F.append(f)
        for _ in range(s.n): v = v - .5 * dt * KP * a; w = w - .5 * dt * KP * b; x = x - dt * KP * v; y = y - dt * KP * w; a, b, f = A(x, v, y); v = v - .5 * dt * KP * a; w = w - .5 * dt * KP * b; P.append(x); W.append(v); S.append(y); U.append(w); F.append(f)
        s.P, s.W, s.S, s.U, s.F = map(np.array, (P, W, S, U, F)); s.tperi = np.linalg.norm(s.P, axis=1).argmin() * dt; s.rperi = np.linalg.norm(s.P, axis=1).min()
    def gc(s, ra, dec, D, a, b, rv): q = SkyCoord(ra * u.deg, dec * u.deg, distance=D * u.kpc, pm_ra_cosdec=a * u.mas / u.yr, pm_dec=b * u.mas / u.yr, radial_velocity=rv * u.km / u.s).transform_to(s.fr); return np.array(q.cartesian.xyz.to_value(u.kpc).T, order="C"), np.array(q.velocity.d_xyz.to_value(u.km / u.s).T, order="C")
    def back(s, x, v, sig=.5, pw=3., lo=250., hi=1200., off=(0, 0, 0), tmax=400.): return track(x, v, np.zeros(len(x), int), True, s.dt, s.m, s.P, s.W, s.S, s.F, s.p, s.nz, np.array([sig, s.RD, pw, lo, hi, *off, s.vrot]), tmax)[2:]
    def forward(s, x, v, k0): return track(x, v, k0, False, s.dt, s.m, s.P, s.W, s.S, s.F, s.p, s.nz, np.zeros(9), 0.)[:2]
    def launch(s, kind, N, sp, g, k0, off=(0, 0, 0)):
        """start positions and velocities, ejection speed sp in the frame of the source (local rotating disc, LMC centre, SMC)"""
        un = g.normal(size=(N, 3)); un /= np.linalg.norm(un, axis=1)[:, None]; e = un * sp[:, None]
        if kind == "smc": return s.S[k0] + g.normal(0, 1, (N, 3)), s.U[k0] + e
        if kind == "centre": return s.P[k0] + np.array(off) + .05 * un, s.W[k0] + e
        r = g.gamma(2, s.RD, N); f = g.uniform(0, 2 * np.pi, N); d = r[:, None] * (np.cos(f)[:, None] * s.e1 + np.sin(f)[:, None] * s.e2); return s.P[k0] + d + g.normal(0, .3, N)[:, None] * s.nz, s.W[k0] - s.vrot * (np.minimum(r / 2.5, 1) / r)[:, None] * np.cross(s.nz, d) + e
def vesc14(R): return 624.9 - 9.4136 * R + .134197 * R**2 - 1.28165e-3 * R**3 + 6.47686e-6 * R**4 - 1.31814e-8 * R**5       # Brown et al. 2014, eq. 2
if __name__ == "__main__":
    for kw in ({}, dict(reflex=0., fric=0.), dict(ML=1e11), dict(ML=2e11), dict(MW=.8e12), dict(MW=1.5e12)):
        s = Sim(**kw); print(kw, "a %.1f kpc" % s.a, "pericentre %.0f Myr ago at %.1f kpc" % (s.tperi, s.rperi), "distance 200, 400 Myr ago", np.linalg.norm(s.P[[400, 800]], axis=1).round(0), "LMC speed now %.0f, escape speed from the centre %.0f" % (np.linalg.norm(s.W[0]), np.sqrt(2 * G * (s.p[0] / s.a + 2.5e9 / 1.85))), "e2 PA check")
    # checks: near side north-east, rotation clockwise, energy of a round trip
    s = Sim(); g = np.random.default_rng(0); k = g.integers(1, s.n, 2000); x, v = s.launch("disc", 2000, np.full(2000, 400.), g, k); X, V = s.forward(x, v, k); L, b = s.back(X, V); print("round trip: closest passage to the disc birthplace radius ok:", np.median(np.abs(b[:, 1] - k * .5)), "Myr;", "share with a disc source on the way", (L[:, 1] > 0).mean())
    c = SkyCoord(s.fr.realize_frame(SkyCoord(x=(s.P[0] + 3 * s.e2)[0] * u.kpc, y=(s.P[0] + 3 * s.e2)[1] * u.kpc, z=(s.P[0] + 3 * s.e2)[2] * u.kpc, frame=s.fr).data)).icrs; o = SkyCoord(81.28, -69.78, unit="deg"); print("point 3 kpc along e2: position angle %.0f, distance %.2f kpc" % (o.position_angle(c).deg, c.distance.kpc))
