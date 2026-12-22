"""Trace-back of Gaia DR4 4766461452770873856 to the Galactic Centre: closest passage against distance for several Milky Way models, and the chance of such a passage for scrambled directions."""
import sys; sys.path[:0] = ["programs/dynamics"]
import numpy as np, astropy.units as u; from astropy.coordinates import SkyCoord, Galactocentric
from lmcyieldlib import G, KP
RA, DE, PM, RV = 82.0969228, -56.3299688, (2.4527, 1.8464), 494.8
def acc(x, Mh, Md, Mb):
    r = np.linalg.norm(x, axis=-1, keepdims=True); a = -G * Mh / (np.log(14) - 13 / 14) * (np.log(1 + r / 20) - r / (20 + r)) * x / r**3 - G * Mb * x / (r * (r + .4)**2)
    R2 = x[:, :1]**2 + x[:, 1:2]**2; b = np.sqrt(x[:, 2:]**2 + .28**2); q = (R2 + (3 + b)**2)**1.5; a[:, :2] -= G * Md * x[:, :2] / q; a[:, 2:] -= G * Md * x[:, 2:] * (3 + b) / (b * q); return a
def trace(D, a, b, rv, mod=(1e12, 5.5e10, 1e10), T=90, dt=.05):
    c = SkyCoord(np.full(len(D), RA) * u.deg, np.full(len(D), DE) * u.deg, distance=D * u.kpc, pm_ra_cosdec=a * u.mas / u.yr, pm_dec=b * u.mas / u.yr, radial_velocity=rv * u.km / u.s).transform_to(Galactocentric()); x = c.cartesian.xyz.to_value(u.kpc).T.copy(); v = c.velocity.d_xyz.to_value(u.km / u.s).T.copy(); r = np.full(len(D), 1e9); t = r.copy(); s = r.copy(); z = r.copy()
    for i in range(int(T / dt)):
        v -= .5 * dt * KP * acc(x, *mod); x -= dt * KP * v; v -= .5 * dt * KP * acc(x, *mod); q = np.linalg.norm(x, axis=1); h = q < r; r[h], t[h], s[h], z[h] = q[h], (i + 1) * dt, np.linalg.norm(v[h], axis=1), x[h, 2]
    return r, t, s, z
if __name__ == "__main__":
    g = np.random.default_rng(1); D = np.arange(12, 17.01, .25)
    for nm, m in (("MW 1.0e12", (1e12, 5.5e10, 1e10)), ("light 0.8e12", (.8e12, 5e10, 8e9)), ("heavy 1.5e12", (1.5e12, 6.5e10, 1.2e10))):
        r, t, s, z = trace(D, np.full(len(D), PM[0]), np.full(len(D), PM[1]), np.full(len(D), RV), m); i = r.argmin(); k = 3000; q = trace(np.full(k, D[i]), PM[0] + g.normal(0, .02, k), PM[1] + g.normal(0, .02, k), RV + g.normal(0, 15, k), m)
        print("%s: closest %.2f kpc from the centre at D = %.2f kpc, %.0f Myr ago, %.0f km/s; scatter from errors: median %.2f, 16%% %.2f" % (nm, r[i], D[i], t[i], s[i], np.median(q[0]), np.percentile(q[0], 16)), "| r(D):", dict(zip(D[::2].tolist(), r[::2].round(2).tolist())))
    # chance: same place, same speed, random direction of the galactocentric velocity: how often does some distance between 10 and 25 kpc pass this close?
    N = 1500; Dg = np.arange(10, 25.1, 1.); R = np.full(N, 1e9); c = SkyCoord(RA * u.deg, DE * u.deg, distance=14 * u.kpc, pm_ra_cosdec=PM[0] * u.mas / u.yr, pm_dec=PM[1] * u.mas / u.yr, radial_velocity=RV * u.km / u.s).transform_to(Galactocentric()); v = np.linalg.norm(c.velocity.d_xyz.to_value(u.km / u.s)); w = g.normal(size=(N, 3)); w *= v / np.linalg.norm(w, axis=1)[:, None]
    h = SkyCoord(Galactocentric(x=np.full(N, c.x.value) * u.kpc, y=np.full(N, c.y.value) * u.kpc, z=np.full(N, c.z.value) * u.kpc, v_x=w[:, 0] * u.km / u.s, v_y=w[:, 1] * u.km / u.s, v_z=w[:, 2] * u.km / u.s)).icrs
    for d in Dg: R = np.minimum(R, trace(np.full(N, d), h.pm_ra_cosdec.value, h.pm_dec.value, h.radial_velocity.value, dt=.2)[0])
    print("random directions of the same speed: share passing within 0.3, 0.6, 1.0, 2.0 kpc for some distance 10 to 25 kpc:", [(R < x).mean().round(4) for x in (.3, .6, 1., 2.)])
