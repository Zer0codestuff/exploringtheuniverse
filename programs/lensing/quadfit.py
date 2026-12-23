"""Isothermal ellipsoid + shear fitted to four image positions (and, as a check, the flux ratios). usage: quadfit.py (values of J1528+3637 inside)"""
import sys; sys.path.insert(0, "programs/lensing"); import numpy as np, foldmodel as F; from scipy.optimize import least_squares, fsolve
import astropy.units as u, astropy.constants as K
t = np.radians(209.5); s = .48; d = .0809 * np.array([np.sin(t), np.cos(t)]); I = np.array([-s * d, (1 - s) * d, (-1.387, -.420), (-1.109, 1.150)]); eI = np.array([.001, .001, .014, .024]); G = np.array([-.821, .382]); eG = .010; fl = np.array([.52, .48, 10 ** (-.4 * 3.48), 10 ** (-.4 * 4.05)]); zl, zs = .4838, 2.413
def par(p): return (p[0], p[1], p[2], np.hypot(p[3], p[4]), .5 * np.arctan2(p[4], p[3]), p[5], p[6])
def res(p, sh=.05, parts=False):
    m = par(p); b = np.array(F.src(I[:, 0], I[:, 1], m)).T; S = p[7:9]; r = []
    for i in range(4):     # image-plane offset from the source-plane one through the local magnification matrix
        h = 1e-5; J = np.array([(np.array(F.src(I[i, 0] + h, I[i, 1], m)) - F.src(I[i, 0] - h, I[i, 1], m)) / 2 / h, (np.array(F.src(I[i, 0], I[i, 1] + h, m)) - F.src(I[i, 0], I[i, 1] - h, m)) / 2 / h]).T
        C = eI[i] ** 2 * J @ J.T + np.eye(2) * 1e-10; r += list(np.linalg.solve(np.linalg.cholesky(C), S - b[i]))
    g = list((p[5:7] - G) / eG); e = [p[3] / sh, p[4] / sh, (1 - p[1]) / .2]; return (r, g, e) if parts else np.array(r + g + e)
def best(sh=.05, n=40, seed=0):
    R = np.random.default_rng(seed); B = None
    for _ in range(n):
        p0 = [.95, R.uniform(.6, .97), R.uniform(0, np.pi), *R.normal(0, .05, 2), *G, -.8, .35]; r = least_squares(res, p0, bounds=([.3, .3, -9, -.5, -.5, -3, -3, -4, -4], [3, .998, 9, .5, .5, 3, 3, 4, 4]), args=(sh,), x_scale=[.1, .1, .3, .03, .03, .01, .01, .05, .05])
        if B is None or r.cost < B.cost: B = r
    return B
def describe(p):
    m = par(p); Dl, Ds, Dls = F.C.angular_diameter_distance(zl), F.C.angular_diameter_distance(zs), F.C.angular_diameter_distance_z1z2(zl, zs); T = ((1 + zl) / K.c * Dl * Ds / Dls * u.arcsec.to(u.rad) ** 2).to(u.day).value
    th = p[0] * np.sqrt(p[1]); sig = (np.sqrt(th * u.arcsec.to(u.rad) / 4 / np.pi * (Ds / Dls).value) * K.c).to(u.km / u.s).value; M = np.pi * (th * u.arcsec.to(u.rad)) ** 2 * (K.c ** 2 / 4 / np.pi / K.G * Dl * Ds / Dls).to(u.Msun).value; X = F.images(p[7], p[8], m, R=2.2, n=401); X = sorted(X, key=lambda i: min(np.hypot(*(i - I[:2]).T))); mu = np.array([F.mu(*x, m) for x in X]); tau = np.array([T * (.5 * ((x[0] - p[7]) ** 2 + (x[1] - p[8]) ** 2) - F.defl(*x, *m)[2]) for x in X])
    return dict(thE=th, sigma=sig, mass=M, q=p[1], pa=(90 - np.degrees(p[2])) % 180, shear=m[3], pa_shear=(90 - np.degrees(m[4])) % 180, X=np.array(X), mu=mu, tau=tau - tau.min())
if __name__ == "__main__":
    np.set_printoptions(precision=3, suppress=True); print("flux relative to the pair, measured:", fl)
    for sh in (.05, .15):
        r = best(sh); a, g, e = res(r.x, sh, True); D = describe(r.x); print(f"\nshear prior {sh}: chi2 positions {np.sum(np.square(a)):.2f} galaxy {np.sum(np.square(g)):.2f} priors {np.sum(np.square(e)):.2f}"); [print("  ", k, v if k != "X" else "\n" + str(v)) for k, v in D.items()]; k = np.abs(D["mu"]); print("   fluxes / pair", k / np.sort(k)[-2:].sum())
        V = np.linalg.inv(r.jac.T @ r.jac); Q = np.random.default_rng(1).multivariate_normal(r.x, V, 300); Z = [describe(q) for q in Q if .3 < q[1] < .998][:150]; [print("   68%", c, np.percentile([z[c] for z in Z], [16, 50, 84])) for c in ("thE", "sigma", "mass", "q", "shear", "pa_shear")]
