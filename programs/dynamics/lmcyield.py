"""How many hypervelocity stars should still be close to the LMC? Constant ejection from the LMC centre in a moving LMC + Milky Way potential, normalised to the ~9.5 LMC stars of the HVS Survey (Brown+2014 footprint and colours: 2.5 to 4 Msun, g 17 to 20.25, 29% of the sky in the north)."""
import numpy as np, astropy.units as u; from astropy.coordinates import SkyCoord, Galactocentric
G = 4.30091e-6; KP = 1.02271e-3                                          # kpc, km/s, Msun; kpc/Myr per km/s
def acc(x): r = np.linalg.norm(x, axis=-1, keepdims=True); m = 1e12 / (np.log(1 + 13) - 13 / 14); return -G * (m * (np.log(1 + r / 20) - r / (20 + r)) + 6e10 * r**2 / (r + 3)**2) * x / r**3   # NFW 1e12 (c 13) + bulge and disc
def acl(d, M, a=12.): r = np.linalg.norm(d, axis=-1, keepdims=True) + 1e-3; return -G * M * d / r / (r + a)**2                     # Hernquist LMC
L = SkyCoord(81.28 * u.deg, -69.78 * u.deg, distance=49.6 * u.kpc, pm_ra_cosdec=1.91 * u.mas / u.yr, pm_dec=.229 * u.mas / u.yr, radial_velocity=262.2 * u.km / u.s); q = L.transform_to(Galactocentric()); X = q.cartesian.xyz.to_value(u.kpc); V = q.velocity.d_xyz.to_value(u.km / u.s)
g = np.random.default_rng(1); T = 350; dt = .5; n = int(T / dt)
for ML in (1e11, 2e11):
    P, W = [X.copy()], [V.copy()]; x, v = X.copy(), V.copy()
    for i in range(n): v = v - .5 * dt * KP * acc(x[None])[0]; x = x - dt * KP * v; v = v - .5 * dt * KP * acc(x[None])[0]; P.append(x.copy()); W.append(v.copy())
    P, W = np.array(P), np.array(W)
    for name, vf in (("log-uniform 500 to 1200", lambda k: np.exp(g.uniform(np.log(500), np.log(1200), k))), ("steep v^-3 from 400", lambda k: 400 / np.sqrt(1 - g.uniform(0, 1 - (400 / 1500)**2, k)))):
        N = 300000; k0 = g.integers(1, n, N); m = (2 ** -1.3 + g.uniform(0, 1, N) * (8 ** -1.3 - 2 ** -1.3)) ** (-1 / 1.3); life = 1.1e4 * m ** -2.65; age = g.uniform(0, 1, N) * life + k0 * dt * 0; ok = (age + k0 * dt < life)     # age at ejection uniform over the life
        un = g.normal(size=(N, 3)); un /= np.linalg.norm(un, axis=1)[:, None]; x = P[k0] + .05 * un; v = W[k0] + un * np.hypot(vf(N), np.sqrt(2 * G * ML / 12))[:, None]
        for i in range(n, 0, -1):
            a = k0 >= i
            if a.any(): f = lambda y, j: acc(y) + acl(y - P[j], ML); v[a] += .5 * dt * KP * f(x[a], i); x[a] += dt * KP * v[a]; v[a] += .5 * dt * KP * f(x[a], i - 1)
        s = SkyCoord(Galactocentric(x=x[:, 0] * u.kpc, y=x[:, 1] * u.kpc, z=x[:, 2] * u.kpc)).icrs; D = s.distance.kpc; sg = s.galactic
        MG = 1.9 - 2.5 * 3.2 * np.log10(m / 2) - .6 * np.minimum((age + k0 * dt) / life, 1); gm = MG + 5 * np.log10(D * 100) + .15; th = s.separation(L.icrs).deg
        sv = ok & (gm > 17) & (gm < 20.25) & (m > 2.5) & (m < 4) & (s.dec.deg > -3) & (np.abs(sg.b.deg) > 30) & (np.linalg.norm(v, axis=1) > 400) & (D > 40)
        rel = np.linalg.norm(v - V, axis=1); out = []
        for lo, hi in ((3, 10), (10, 20), (20, 30)): e = ok & (th > lo) & (th < hi) & (gm < 19.5); out.append("%d to %d deg: %.1f" % (lo, hi, e.sum() / sv.sum() * 9.5))
        e = ok & (th > 6) & (th < 30) & (gm < 19.5); print("LMC %.0e, speeds %s: survey keeps %d; expected near stars with G < 19.5: %s; median flight %.0f Myr, G %.1f, mass %.1f, relative speed %.0f" % (ML, name, sv.sum(), ", ".join(out), np.median(k0[e] * dt), np.median(gm[e]), np.median(m[e]), np.median(rel[e])), flush=True)
