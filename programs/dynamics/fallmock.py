"""Goal L: library of Kepler orbits (a = GM = 1) in a constant force f along +x, switched on slowly over 8 orbits, position at a random moment of the next 6. Same orbits for every f. -> data/dynamics/fall/lib_<alpha>.npz X (force, orbit, 3)
Physical mock pairs for the end-to-end test: they do not use the response formula of fallkappa.py."""
import sys, numpy as np; sys.path.insert(0, "programs/dynamics"); import fall_sim as F
from numba import njit, prange
FG = np.array([0., .02, .04, .07, .1])
@njit(cache=True)
def go(x, v, f, T, ramp):
    t = 0.; n = 0
    while t < T:
        r = np.sqrt(x @ x); h = min(.03 * r ** 1.5, .15, T - t + 1e-12); h2 = h / 2      # fourth order (Yoshida) steps
        for w in (1.3512071919596578, -1.7024143839193153, 1.3512071919596578):
            d = w * h; x = x + v * d / 2; r3 = (x @ x) ** 1.5; a = -x / r3; a[0] += f * min((t + h2) / ramp, 1.); v = v + a * d; x = x + v * d / 2
        t += h; n += 1
        if n > 400000 or x @ x > 1e4: return x * np.nan
    return x
@njit(cache=True)
def many(X, V, f, T, ramp):
    o = np.empty_like(X)
    for i in range(len(X)): o[i] = go(X[i].copy(), V[i].copy(), f, T[i], ramp)
    return o
def library(al, n, seed=3):
    g = np.random.default_rng(seed); e = g.random(n) ** (1 / (1 + al)) * .99; P = F.iso(n, g); l = F.cr(P, F.iso(n, g)); l /= np.sqrt((l * l).sum(0)); x, v = F.state(l * np.sqrt(1 - e * e), P * e, np.ones(n) / F.G * F.G, np.ones(n) / F.G, g.uniform(0, 2 * np.pi, n)); T = 2 * np.pi * (8 + 6 * g.random(n)); return np.stack([many(x.T.copy(), v.T.copy(), f, T, 2 * np.pi * 8) for f in FG])
if __name__ == "__main__":
    al = float(sys.argv[1]); X = library(al, int(sys.argv[2])); ok = np.isfinite(X).all((0, 2)); X = X[:, ok]; np.savez(f"data/dynamics/fall/lib_{al}.npz", X=X, f=FG); print(al, ok.mean())
    for k in range(1, len(FG)): d = (X[k] - X[0])[:, 0] / FG[k]; c = (X[k][:, 0] / np.linalg.norm(X[k], axis=1) - X[0][:, 0] / np.linalg.norm(X[0], axis=1)) / FG[k]; print(f"  f {FG[k]}: shift {d.mean():.2f} +- {d.std() / len(d) ** .5:.2f}, cosine {c.mean():.3f} +- {c.std() / len(c) ** .5:.3f}")
