"""Round 10: full 3 x 3 spread (sight, along, across) of C-19, single bell curve plus flat field; correlations. st3d.py <stream> [shuffle test]"""
import sys; n = sys.argv[1]; sys.argv = ["x"]; sys.path.insert(0, "programs/clusters/src"); import stfit as F, numpy as np; from scipy.optimize import minimize
D = F.data(n); N = len(D["x"]); x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); Y = np.stack([D["V"], D["al"], D["ac"]], 1); E = np.zeros((N, 3, 3)); E[:, 0, 0] = D["eV"]**2; E[:, 1, 1] = D["ea"]**2; E[:, 2, 2] = D["eb"]**2; E[:, 1, 2] = E[:, 2, 1] = D["cab"]; T0 = np.linalg.lstsq(P.T, Y, rcond=None)[0]
def cov(p): L = np.zeros((3, 3)); L[0, 0], L[1, 1], L[2, 2] = np.exp(p[:3]); L[1, 0], L[2, 0], L[2, 1] = p[3:6]; return L @ L.T
def lnL(t, Y, f=.03):
    if np.abs(t[:3]).max() > 4.5: return -1e12
    C = cov(t[:6]) + E; r = Y - P.T @ t[6:15].reshape(3, 3); q = np.einsum("ij,ijk,ik->i", r, np.linalg.inv(C), r); d = np.exp(-.5 * q) / np.sqrt(np.linalg.det(C) * (2 * np.pi)**3); S = np.diag(cov(t[:6]))**.5; return np.log((1 - f) * d + f / 120**3).sum() - np.log(S).sum() * 0 - .5 * ((t[3:6] / 15)**2).sum() - S.sum() / 40 + t[:3].sum()
def mc(Y, M=16000, seed=0):
    t = np.r_[1.8, 1.8, 1., 0, 0, 0, T0.ravel()]; t = minimize(lambda q: -lnL(q, Y), t, method="Powell", options=dict(maxiter=15)).x; rng = np.random.default_rng(seed); c = np.diag(np.r_[.2, .2, .3, 2, 1, 1, np.full(9, 1.5)] * .3); L = lnL(t, Y); o = []; sc = 1.; acc = 0
    for i in range(M):
        y = t + sc * c @ rng.normal(size=15); l = lnL(y, Y)
        if np.log(rng.random()) < l - L: t, L = y, l; acc += 1
        o.append(t)
        if i % 400 == 399:
            sc *= np.exp(acc / 400 - .25); acc = 0
            if i in range(1199, M // 2, 400): c = np.linalg.cholesky(np.cov(np.array(o[i // 2:]).T) * 2.4**2 / 15 + 1e-9 * np.eye(15)); sc = min(max(sc, .3), 1.5)
    return np.array(o[M // 2:])
def show(X):
    C = np.array([cov(t) for t in X[::8]]); s = np.sqrt(np.einsum("ijj->ij", C)); q = lambda a: "%.2f (%.2f %.2f; %.2f %.2f)" % tuple(np.percentile(a, [50, 16, 84, 2.5, 97.5])); print("sight", q(s[:, 0]), "along", q(s[:, 1]), "across", q(s[:, 2])); print("corr sight-along", q(C[:, 0, 1] / s[:, 0] / s[:, 1]), "sight-across", q(C[:, 0, 2] / s[:, 0] / s[:, 2])); w, v = np.linalg.eigh(C); print("main axis spread", q(np.sqrt(w[:, 2])), "second", q(np.sqrt(w[:, 1])), "third", q(np.sqrt(w[:, 0]))); print("main axis (sight, along, across)", np.round(np.median(v[:, :, 2] * np.sign(v[:, 1:2, 2]), 0), 2))
if __name__ == "__main__":
    X = mc(Y); show(X); t = np.median(X, 0); r = Y - P.T @ t[6:15].reshape(3, 3); w = 1 / np.sqrt((36 + D["eV"]**2) * (49 + D["ea"]**2)); st = lambda a, b: (a * b * w).sum() / np.sqrt((a * a * w).sum() * (b * b * w).sum()); s0 = st(r[:, 0], r[:, 1]); rng = np.random.default_rng(1); q = [st(r[:, 0], r[rng.permutation(N), 1]) for _ in range(20000)]; print("weighted correlation sight-along %.2f; shuffled as low: %.5f" % (s0, np.mean(np.array(q) <= s0)), "both sides %.5f" % np.mean(np.abs(q) >= abs(s0)))
