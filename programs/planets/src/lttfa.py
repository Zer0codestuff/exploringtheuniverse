"""False alarms for Gaia 1651602052744098560. (1) timing alone: gain in ln L of a sinusoid (300 to 3000 d, all phases) over offset + slope + curvature + correlated noise with refitted noise size and time scale,
against noise-only simulations drawn from the no-companion fit. (2) agreement: ln L of the timing data for the dark companion predicted by Gaia alone (k = 1, astrometry-only posterior), against the same prediction shifted in phase."""
import sys; NSIM = int(sys.argv[1]); sys.argv = ['x']; sys.path.insert(0, 'programs/planets/src'); import lttjoint as L; from lttjoint import *; from scipy.optimize import minimize as mz; L.NQ = 2
def gp0(y_, m, ls, lt): L.y = y_; return gpl(m, ls, lt)
PG = np.geomspace(300, 3000, 60); HY = [(ls, lt) for ls in np.arange(-.3, 2.21, .25) for lt in (1., 1.5, 2., 2.5, 3.)]; CH = []
for ls, lt in HY:
    K = 10 ** (2 * ls) * np.exp(-DT / 10 ** lt); K[np.diag_indices(len(T))] += e ** 2 + 1; Lc = np.linalg.cholesky(K); X = np.linalg.solve(Lc, np.vander((T - 2700) / 1000, 3)); Qx = np.linalg.qr(X)[0]; U = []
    for P in PG: Z = np.linalg.solve(Lc, np.column_stack([np.cos(2 * np.pi * T / P), np.sin(2 * np.pi * T / P)])); Z -= Qx @ (Qx.T @ Z); U.append(np.linalg.qr(Z)[0])
    CH.append((Lc, Qx, np.array(U), -np.log(np.diag(Lc)).sum() - .5 * np.linalg.slogdet(X.T @ X)[1]))
def gain(v):
    a, b_ = [], []
    for Lc, Qx, U, c in CH: r = np.linalg.solve(Lc, v); r -= Qx @ (Qx.T @ r); z = np.einsum('kij,i->kj', U, r); h = -.5 * r @ r + c; a.append(h); b_.append(h + .5 * (z ** 2).sum(1))
    b_ = np.array(b_); i, j = np.unravel_index(b_.argmax(), b_.shape); return b_.max() - max(a), PG[j], HY[int(np.argmax(a))], HY[i]
g = gain(y); print('timing data: ln L gain %.1f at %.0f d, noise without companion %s, with %s' % g, flush=True); rng = np.random.default_rng(5); (ls, lt) = g[2]; Lc = CH[HY.index((ls, lt))][0]; X = np.vander((T - 2700) / 1000, 3); cf = np.polyfit((T - 2700) / 1000, y, 2); Z = np.array([gain(X @ cf + Lc @ rng.normal(size=len(T)))[0] for _ in range(NSIM)]); print('noise only: %d sims, median %.1f, 99%% %.1f, max %.1f, at or above data %d' % (NSIM, np.median(Z), np.percentile(Z, 99), Z.max(), (Z >= g[0]).sum()), flush=True)
c = np.load(O + 'ltt_astro_2.npz')['c']; c = c[rng.integers(0, len(c), 400)]; hy = (g[3][0], g[3][1])
def ev(sh):
    o = []
    for q in c: P = np.exp(q[0]); w = np.arctan2(q[2], q[1]); a = np.exp(q[4]) / PLX * AUS * np.sqrt(1 - q[5] ** 2); o.append(max(gpl(a * ltt(P, q[1] ** 2 + q[2] ** 2, q[3] + sh * P, w), *h) for h in (hy, g[2])))
    o = np.array(o); return np.logaddexp.reduce(o) - np.log(len(o))
L.y = y; base = max(gpl(0 * y, *h) for h in HY); r0 = ev(0.); s = np.arange(.025, 1, .025); R = np.array([ev(x) for x in s]); print('Gaia-predicted dark companion: evidence over no companion %.1f; shifted in phase by 0.025 to 0.975: ' % (r0 - base) + ' '.join('%.0f' % x for x in R - base)); print('shifts at least as good', (R >= r0).sum(), 'of', len(R))
