"""Do the outward stars point back to one centre? No orbit model: angle between motion and outward direction, for any assumed centre and motion of the LMC."""
import numpy as np, astropy.units as u; from astropy.coordinates import SkyCoord
import model as M; K = 4.74047; RAD = np.radians
PB = np.r_[0, 2.5, 5, 7.5, 10, 15, 20, 30, 40, 60, 90, 180]; WIDE = np.array([0, 5, 10, 15, 20, 25, 30, 35, 40, 60, 90, 180])
class Centre:
    def __init__(c, cen=M.CEN, pm=M.PM0, rv=M.RV0, D=M.D0):
        q = SkyCoord(*cen, unit="deg", pm_ra_cosdec=pm[0] * u.mas / u.yr, pm_dec=pm[1] * u.mas / u.yr).galactic; n, l, b = M.vec(np.array([q.l.deg]), np.array([q.b.deg])); c.n, c.l, c.b, c.D = n[0], l[0], b[0], D; c.V = rv * c.n + K * D * (q.pm_l_cosb.value * c.l + q.pm_b.value * c.b)
    def moved(c, dx, dy, vx, vy): o = Centre.__new__(Centre); n = c.n + RAD(dx) * c.l + RAD(dy) * c.b; o.n = n / np.linalg.norm(n); o.l, o.b, o.D, o.V = c.l, c.b, c.D, c.V + vx * c.l + vy * c.b; return o
    def angles(c, n, pm):
        """n unit vectors, pm proper motion vectors [mas/yr]: distance from the centre th, speed v, angle phi; the stars are put at D cos(th), as in model.obs"""
        co = n @ c.n; w = co[:, None] * n - c.n; w /= np.linalg.norm(w, axis=1)[:, None]; p = np.cross(n, w); f = 1 / co; x = (pm * w).sum(1) - w @ c.V / K / c.D * f; y = (pm * p).sum(1) - p @ c.V / K / c.D * f; return np.degrees(np.arccos(co)), np.hypot(x, y) * K * c.D / f, np.degrees(np.arctan2(y, x))
def vectors(d): n, l, b = M.vec(d.gl.values, d.gb.values); return n, d.ml.values[:, None] * l + d.mb.values[:, None] * b
def freeflight(c, stars, g, n=400000, T=400.):
    """isotropic straight-line flight from the centre: speeds like the outward stars (240 to 600 km/s, v^-3, start a little wider), steady rate, unknown depth, errors of the real stars"""
    e = g.normal(size=(n, 3)); e /= np.linalg.norm(e, axis=1)[:, None]; v = (150.**-2 + g.uniform(0, 1, n) * (800.**-2 - 150.**-2))**-.5; t = g.uniform(0, T, n); X = c.D * c.n + e * (v * t * 1.02271e-3)[:, None]; D = np.linalg.norm(X, axis=1); k = (D > 20) & (D < 110); X, D, V = X[k], D[k], (c.V + e * v[:, None])[k]; h = X / D[:, None]
    pm = (V - (V * h).sum(1)[:, None] * h) / K / D[:, None]; s = g.choice(stars, len(X)); return h, pm + g.normal(size=X.shape) * s[:, None]
def cut(th, v, ds): return (th > 5) & (th < 30) & (v > 240) & (v < 600) & (ds > M.SMC)
def smcdist(n):
    q = SkyCoord(13.2, -72.8, unit="deg").galactic; return np.degrees(np.arccos((n @ M.vec(np.array([q.l.deg]), np.array([q.b.deg]))[0][0]).clip(-1, 1)))
def scale(c, vv, ds, lo, hi, mask=7.):
    """background of the LMC field relative to the mirror field, from stars that do not move outward (|phi| > 45 deg)"""
    n = []
    for k in ("lmc", "mir"): th, v, p = c.angles(*vv[k]); n.append(((th > 4) & (th < 30) & (ds[k] > mask) & (v > lo) & (v < hi) & (np.abs(p) > 45)).sum())
    return n[0] / n[1]
def share(h, m, r, t, shape, stop=2.71, N=100):
    """largest number of central stars. h, m: counts in the LMC and mirror fields, r: background scale; t: shape of the central source. The rest is free: any shape ('any'), or per degree not rarer towards phi = 0 ('falling'). Profile likelihood, mirror counts as Poisson too. Returns best value and 95% limit"""
    n = len(h); w = np.diff(PB)[:n]; ns = np.linspace(0, h.sum() * 1.1, N); F = []; A = np.eye(n) if shape == "any" else np.array([np.where(np.arange(n) <= j, w, 0) / w[:j + 1].sum() for j in range(n)])
    for c in ns:
        a, b = np.full(n, max(h.sum() - c, 1.) / n), m + .5
        for _ in range(400): q = h / (c * t + a @ A + r * b).clip(1e-9); a = (a * (A @ q)).clip(1e-12); b = (b * (r * q + m / b) / (r + 1)).clip(1e-9)
        F.append(dev(h, m, c * t + a @ A + r * b, b))
    F = np.array(F); i = F.argmin(); return ns[i], np.interp(F[i] + stop, F[i:], ns[i:]) if F[-1] > F[i] + stop else ns[-1]
def dev(h, m, y, b): q = lambda n, e: 2 * (e - n + n * np.log(np.maximum(n, 1e-9) / e)).sum(); return q(h, y.clip(1e-9)) + q(m, b)
def pure(h, m, r, t):
    """-2 ln L of a central source alone (amplitude free) relative to counts of any shape"""
    def f(c):
        b = m + .5
        for _ in range(300): b = (b * (r * h / (c * t + r * b) + m / b) / (r + 1)).clip(1e-9)
        return dev(h, m, c * t + r * b, b)
    return min(f(c) for c in np.arange(0, 1.4 * h.sum(), 2.))
def limit(n, b, need, g, N=100000):
    """95% limit on a signal with n counts over sampled backgrounds b (flat prior), and the chance of so few stars if `need` are expected (9.5 survey stars, Poisson)"""
    from scipy.stats import poisson; s = np.arange(0, 80, .5); p = np.array([poisson.pmf(n, x + b[:20000]).mean() for x in s]); return s[np.searchsorted(np.cumsum(p) / p.sum(), .95)], poisson.cdf(n, need * g.gamma(9.5, 1, len(b)) / 9.5 + b).mean()
