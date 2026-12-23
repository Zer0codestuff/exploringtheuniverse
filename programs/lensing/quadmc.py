"""How well do the four positions fix the lens? Elliptical power law (Tessore & Metcalf 2015) + shear, free slope, affine-invariant sampler.
Priors: slope 2.08 +- 0.16 (Auger et al. 2010), shear 0.05 per component, axis ratio 1 - |N(0, 0.2)|. usage: quadmc.py [flux]"""
import sys; sys.path.insert(0, "programs/lensing"); import numpy as np, astropy.units as u, astropy.constants as K; from astropy.cosmology import FlatLambdaCDM
t = np.radians(209.5); s = .48; d = .0809 * np.array([np.sin(t), np.cos(t)]); G = np.array([-.821, .382]); eG = .010; zl, zs = .4838, 2.413
I = np.array([-s * d, (1 - s) * d, (-1.387, -.420), (-1.109, 1.150)]); eI = np.array([.0007, .0007, .014, .024]); fl, ef = np.array([.0406, .0236]), .25
def defl(x, y, p, h=0):
    b, q, ph, g1, g2, cx, cy, n = p; X, Y = x - cx, y - cy; w = (X + 1j * Y) * np.exp(-1j * ph); R = np.hypot(q * w.real, w.imag) + 1e-12; phi = np.arctan2(w.imag, q * w.real); f = (1 - q) / (1 + q); e2 = np.exp(2j * phi); O = o = np.exp(1j * phi)
    for k in range(1, 28): o = o * (-f) * (2 * k - (2 - n)) / (2 * k + (2 - n)) * e2; O = O + o
    a = 2 * b / (1 + q) * (b / R) ** (n - 1) * O * np.exp(1j * ph); return a.real + g1 * X + g2 * Y, a.imag + g2 * X - g1 * Y
def jac(x, y, p, h=2e-6):
    a, b, c, e = defl(x + h, y, p), defl(x - h, y, p), defl(x, y + h, p), defl(x, y - h, p); return np.array([[1 - (a[0] - b[0]) / 2 / h, -(c[0] - e[0]) / 2 / h], [-(a[1] - b[1]) / 2 / h, 1 - (c[1] - e[1]) / 2 / h]])
def lnp(p, flux, full=False):
    b, q, ph, g1, g2, cx, cy, n = p
    if not (.2 < b < 3 and .3 < q < .9999 and 0 < n < 2 and 1.3 < n + 1 < 2.8): return -np.inf
    B = I - np.array(defl(I[:, 0], I[:, 1], p)).T; J = jac(I[:, 0], I[:, 1], p); N = np.zeros((2, 2)); v = np.zeros(2); L = []; ld = 0
    for i in range(4): C = eI[i] ** 2 * J[:, :, i] @ J[:, :, i].T + np.eye(2) * 1e-15; W = np.linalg.inv(C); N += W; v += W @ B[i]; L.append(W); ld += np.linalg.slogdet(C)[1]
    S = np.linalg.solve(N, v); mu = 1 / np.linalg.det(np.moveaxis(J, 2, 0)); c2 = sum((B[i] - S) @ L[i] @ (B[i] - S) for i in range(4)); T = abs(mu[0]) + abs(mu[1])
    if mu[0] * mu[1] > 0: return -np.inf
    pr = ((cx - G[0]) ** 2 + (cy - G[1]) ** 2) / eG ** 2 + (g1 ** 2 + g2 ** 2) / .05 ** 2 + ((1 - q) / .2) ** 2 + ((n + 1 - 2.08) / .16) ** 2; r = np.abs(mu[2:]) / T; cf = (np.log(r / fl) ** 2 / ef ** 2).sum()
    # image-plane likelihood, source position integrated out (det N); faint quasar counts ~ L^-1.5
    ll = -.5 * (c2 + pr + (cf if flux else 0)) - .5 * np.linalg.slogdet(N)[1] + .5 * np.log(np.abs(mu).sum()); return (ll, c2, mu, r, S) if full else ll
def sample(flux, nw=40, ns=4000, seed=1, x0=(.93, .87, .65, .03, -.08, -.821, .382, 1.0)):
    from scipy.optimize import minimize; R = np.random.default_rng(seed); B = None
    for k in range(12):
        z = np.array(x0) + R.normal(0, 1, 8) * [.03, .05, .6, .04, .04, .005, .005, .08]; r = minimize(lambda p: -max(lnp(p, flux), -1e9), z, method="Nelder-Mead", options=dict(maxiter=6000, maxfev=6000, xatol=1e-6, fatol=1e-4, adaptive=True)); B = r if B is None or r.fun < B.fun else B
    P = []
    while len(P) < nw:
        z = B.x + R.normal(0, 1, 8) * [1e-3, 3e-3, .02, 1e-3, 1e-3, 1e-3, 1e-3, 3e-3]
        if np.isfinite(lnp(z, flux)): P.append(z)
    P = np.array(P); L = np.array([lnp(p, flux) for p in P]); O = []; acc = 0
    for k in range(ns):
        for h in (0, 1):
            a = np.arange(nw)[np.arange(nw) % 2 == h]; o = np.arange(nw)[np.arange(nw) % 2 != h]
            for i in a:
                j = R.choice(o)
                if R.random() < .7: z = (R.random() + 1) ** 2 / 2; q = P[j] + z * (P[i] - P[j]); lz = 7 * np.log(z)
                else: m, n = R.choice(o, 2, replace=False); q = P[i] + (P[m] - P[n]) * (.6 if R.random() < .8 else 1.); lz = 0
                l = lnp(q, flux)
                if np.log(R.random()) < l - L[i] + lz: P[i], L[i] = q, l; acc += 1
        if k > ns // 3 and k % 10 == 0: O += list(P.copy())
    return np.array(O), acc / ns / nw, B
if __name__ == "__main__":
    C = FlatLambdaCDM(70, .3); Dl, Ds, Dls = C.angular_diameter_distance(zl), C.angular_diameter_distance(zs), C.angular_diameter_distance_z1z2(zl, zs)
    for flux in ((False, True) if len(sys.argv) < 2 else (True,)):
        O, acc, B = sample(flux); f = [lnp(p, flux, True) for p in O]; mu = np.array([np.abs(x[2]) for x in f]); r = np.array([x[3] for x in f]); print(f"\nflux ratios {'used' if flux else 'not used'}: samples {len(O)}, acceptance {acc:.2f}, best chi2 of positions {min(x[1] for x in f):.2f}, median {np.median([x[1] for x in f]):.2f}")
        Q = dict(b=O[:, 0], thE=O[:, 0] / np.sqrt(O[:, 1]), q=O[:, 1], shear=np.hypot(O[:, 3], O[:, 4]), pa_shear=(90 - np.degrees(.5 * np.arctan2(O[:, 4], O[:, 3]))) % 180, slope=O[:, 7] + 1, muA=mu[:, 0], muB=mu[:, 1], mu3=mu[:, 2], mu4=mu[:, 3], mutot=mu.sum(1), ratio3=r[:, 0], ratio4=r[:, 1])
        for k, v in Q.items(): print(f"  {k:9s}", np.round(np.percentile(v, [2.5, 16, 50, 84, 97.5]), 4))
        np.save(f"data/lensing/qso/quadmc{int(flux)}.npy", O)
