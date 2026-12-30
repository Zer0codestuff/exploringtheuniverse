"""Goal L: response of a population of Kepler pairs to a weak constant force F per mass, switched on slowly, to first order, without orbit integration.
An orbit keeps its mean energy: E0 = H0(x, v) - F.(x - <x>), <x> = -1.5 a e. So the population f0(E0, L0) seen at (x, v) changes by f0' times the periodic part of E (and of L^2 when the eccentricities are not thermal).
Result: mean cosine on the sky per unit D = kap * g s^2 / (G M) * |g_sky|^2. Prints kap against the slope of separations and the eccentricity law; `check` compares with the integrations of fall_sim.py."""
import sys, numpy as np, glob; sys.path.insert(0, "programs/dynamics"); import fall_sim as F
def orbits(n, al, g, nt=96):
    """unit a and GM: positions X (n, nt, 3) at uniform mean anomaly, periodic changes of energy and L^2 per unit force along x"""
    e = g.random(n) ** (1 / (1 + al)) * .995; P = F.iso(n, g).T; Q = np.cross(P, F.iso(n, g).T); Q /= np.linalg.norm(Q, axis=1)[:, None]; W = np.cross(P, Q); m = (np.arange(nt) + .5) / nt * 2 * np.pi; E = np.tile(m, (n, 1)) + e[:, None] * np.sin(m)
    for _ in range(9): E = E - (E - e[:, None] * np.sin(E) - m) / (1 - e[:, None] * np.cos(E))
    j = np.sqrt(1 - e * e); X = (np.cos(E) - e[:, None])[..., None] * P[:, None] + (j[:, None] * np.sin(E))[..., None] * Q[:, None]; xb = (-1.5 * e[:, None] * P)[:, 0]; dE = X[..., 0] - xb[:, None]      # E0 = E_osc - F.(x - <x>)
    # dL/dt = x cross F: rate along the orbit normal is (x cross xhat).W; periodic part = integral of (rate - mean), mean removed
    r = X[..., 1] * W[:, None, 2] * 0 + (np.cross(X, np.array([1., 0, 0])) * W[:, None]).sum(-1); r = r - r.mean(1, keepdims=True); I = (np.cumsum(r, 1) - .5 * r) * 2 * np.pi / nt; I -= I.mean(1, keepdims=True); dL2 = 2 * j[:, None] * I; return e, X, dE, dL2
_O = {}
def kappa(slope=1.6, al=1., n=24000, seed=1):
    """N(a) ~ a^-slope. Scale free: all pairs are rescaled to s = 1 with weight s^(slope - 1)"""
    g = np.random.default_rng(seed)
    if (al, n, seed) not in _O: _O.clear(); _O[al, n, seed] = orbits(n, al, g)
    e, X, dE, dL2 = _O[al, n, seed]; p = slope + .5      # f0 ~ |E|^p h(e), a = 1/(2|E|)
    # change of ln f0 at fixed (x, v): E0 = E - F dE, L0^2 = L^2 - F dL2;  ln f0 = p ln|E0| + (al - 1)/2 ln(e0^2), e^2 = 1 + 2 E L^2
    dlE = 2 * dE; de2 = -2 * dE * (1 - e[:, None] ** 2) + dL2; dl = p * dlE + (al - 1) / 2 * de2 / np.maximum(e[:, None] ** 2, 1e-3)      # E = -1/2: d|E0| = +F dE
    s = np.hypot(X[..., 0], X[..., 1]); c = X[..., 0] / s; w = s ** (slope - 1); k = w * s ** -2 * c * dl      # response goes as a^2 = s^2 (s_unit)^-2
    a_, b_ = k.mean(1), w.mean(1); K = a_.sum() / b_.sum(); return K, np.std(a_ - K * b_) / n ** .5 / b_.mean()      # |g_sky|^2 = 1 here: force lies in the sky plane
def cubic(al, seed=1, n=24000):
    """mean cosine in space for orbits of one size, per D g a^2/(GM): integration by parts over N(a) gives p = 3.5"""
    e, X, dE, dL2 = orbits(n, al, np.random.default_rng(seed)); r = np.sqrt((X ** 2).sum(-1)); de2 = -2 * dE * (1 - e[:, None] ** 2) + dL2; y = (X[..., 0] / r * (3.5 * 2 * dE + (al - 1) / 2 * de2 / np.maximum(e[:, None] ** 2, 1e-3))).mean(1); return y.mean(), y.std() / n ** .5
if __name__ == "__main__":
    for al in (1., 1.2, .8): print(f"eccentricity law e^{al}:", "  ".join("slope %.1f: %.3f +- %.3f" % (sl, *kappa(sl, al)) for sl in (1.2, 1.6, 2., 2.5)))
    if "check" in sys.argv:
        z = np.load("data/dynamics/fall/isolated.npz"); a, c = z["a"] / F.AU, z["c"]; u = F.GG * a ** 2 / F.G / z["M"]; k = a * F.AU > 3e3; ra = c[k] / u[k]; print("  one size, cosine in space: integration %.3f +- %.3f, first order %.3f +- %.3f" % (np.median(ra) if False else ra.mean(), ra.std() / k.sum() ** .5, *cubic(1.)))      # against the integrations: same masses, bins and cut-offs
        g = np.random.default_rng(5)
        for al in (1., 1.2):
            fs = [f for f in glob.glob(f"data/dynamics/fall/fast_{al}_*.npz") if "tmp" not in f]; Z = [np.load(f) for f in fs]; a = np.concatenate([z["a"] for z in Z]) / F.AU; tb, cb = (np.concatenate([z[k] for z in Z], 1) for k in ("tb", "cb")); w = a ** -.6; kp = kappa(1.6, al)[0]; num = den = 0
            for i in range(4):
                k = np.arange(len(a)) % 200; A, B = np.bincount(k, w * cb[i], 200), np.bincount(k, w * tb[i], 200); f = A.sum() / B.sum() * 1.5; er = np.sqrt(199 * np.var((A.sum() - A) / (B.sum() - B) * 1.5)); lo, hi = F.BINS[i], F.BINS[i + 1]; s2 = (hi ** 1.4 - lo ** 1.4) / 1.4 / ((lo ** -.6 - hi ** -.6) / .6); mi = (1.05 ** -1.35 + g.random(200000) * (6 ** -1.35 - 1.05 ** -1.35)) ** (-1 / 1.35); iM = (1 / (np.clip(.109 * mi + .394, .5, 1.1) + g.uniform(.15, .9, 200000))).mean(); u = F.GG * s2 * iM / F.G; print(f"  e^{al}, {lo * F.AU:.0f} to {hi * F.AU:.0f} au: integration {f:.2f} +- {er:.2f}, first order {kp * u:.2f}, ratio {f / kp / u:.2f} +- {er / kp / u:.2f}"); num += f * kp * u / er ** 2; den += (kp * u / er) ** 2
            print(f"  all bins, integration / first order: {num / den:.3f} +- {den ** -.5:.3f}")
