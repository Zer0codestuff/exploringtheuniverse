"""Far passage of a dark point lens (separation much larger than the Einstein radius): shift = A r / (r^2 + 2 max(A, 0)), r = source minus lens along a straight line plus relative parallax; A = theta_E^2 is linear and SIGNED. A < 0 is impossible for gravity: the same search with A < 0 is the false-alarm control.
wide(t, th, w, s, fw, pE, pN) -> best chi2 for A > 0 and A < 0 with parameters, visit-merged data, capped residuals, sv profiled like chan_b.vlike."""
import sys, os, numpy as np
from numba import njit
@njit(cache=True, error_model="numpy", fastmath=True)
def scanw(t, S, C, pE, pN, Y, Q, W, tg, bg, mg, ng, pg, core, out, par):
    """grid over closest approach time, impact (mas), speed (mas/yr), direction, relative parallax; out[0] best gain for A > 0, out[1] for A < 0. core: A/2 softening is ignored in the scan."""
    n = len(t); D = np.empty(n); out[:] = 0.
    for it in range(len(tg)):
        for im in range(len(mg)):
            for ia in range(ng):
                a = 2 * np.pi * ia / ng; sa = np.sin(a); ca = np.cos(a)
                for ib in range(len(bg)):
                    for ip in range(len(pg)):
                        for i in range(n):
                            x = mg[im] * (t[i] - tg[it]); X = -(x * sa + bg[ib] * ca + pg[ip] * pE[i]); Z = -(x * ca - bg[ib] * sa + pg[ip] * pN[i]); D[i] = (S[i] * X + C[i] * Z) / (X * X + Z * Z) * W[i]
                        c = 0.; d = 0.
                        for k in range(5):
                            q = 0.
                            for i in range(n): q += Q[k, i] * D[i]
                            for i in range(n): D[i] -= q * Q[k, i]
                        for i in range(n): c += D[i] * Y[i]; d += D[i] * D[i]
                        g = c * c / (d + 1e-30); j = 0 if c > 0 else 1
                        if g > out[j]: out[j] = g; par[j, 0] = tg[it]; par[j, 1] = bg[ib]; par[j, 2] = mg[im]; par[j, 3] = a; par[j, 4] = pg[ip]; par[j, 5] = c / d
def basis(t, th, fw, W):
    S, C = np.sin(th), np.cos(th); Q, _ = np.linalg.qr((np.array([S, C, fw, t * S, t * C]) * W).T); return S, C, np.ascontiguousarray(Q.T)
TG = np.arange(-4.5, 4.3, .25); BG = np.r_[-np.geomspace(3, 3000, 13), np.geomspace(3, 3000, 13)]; MG = np.geomspace(4, 400, 8); PG = np.array([.3, 3.])
def fit(t, th, w, s, fw, pE, pN, sv=0.):
    """returns [chi2 5 parameters, chi2 wide lens A > 0, chi2 A < 0], parameters of both."""
    from scipy.optimize import least_squares
    W = 1 / np.sqrt(s ** 2 + sv ** 2); S, C, Q = basis(t, th, fw, W); Y = w * W; Y = Y - Q.T @ (Q @ Y); out = np.zeros(2); par = np.zeros((2, 6)); scanw(t, S, C, pE, pN, Y, Q, W, TG, BG, MG, 16, PG, 0., out, par); c0 = Y @ Y; R = [c0]; P = []
    for j in (0, 1):
        sg = 1 - 2 * j; p = par[j]
        def res(z):
            b = z[1]; m = np.exp(z[2]); a = z[3]; pr = np.exp(z[4]); A = np.exp(z[5]); x = m * (t - z[0]); X = -(x * np.sin(a) + b * np.cos(a) + pr * pE); Z = -(x * np.cos(a) - b * np.sin(a) + pr * pN); D = sg * A * (S * X + C * Z) / (X * X + Z * Z + 2 * A) * W; r = Y - D; return r - Q.T @ (Q @ r)
        if out[j] <= 0: R.append(c0); P.append(p); continue
        q = least_squares(res, [p[0], p[1], np.log(p[2]), p[3], np.log(p[4]), np.log(abs(p[5]) + 1e-6)], x_scale=[.1, abs(p[1]) * .1 + .5, .1, .1, .5, .3], bounds=([-12, -2e4, np.log(.5), -10, np.log(.05), -12], [12, 2e4, np.log(2000), 20, np.log(50), 25]), max_nfev=300); R.append(2 * q.cost); P.append(q.x)
    return R, P
if __name__ == "__main__":
    R_ = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R_, R_ + "/programs/allsky"]
    import store, chan_a, ofit, cuts_b, pandas as pd, time; d, _ = cuts_b.load(); f = cuts_b.feats(d); d = d[cuts_b.passed(f)]
    for r in d.itertuples():
        e, src = store.load(r.file); v, bad = chan_a.star(e, int(r.i)); T0 = time.time(); V = ofit.visits(v, 0.); best = {}
        for sv in (0., .06, .1, .2):
            X, P = fit(*V[:4], *V[5:8], sv=sv); ld = np.log(V[3] ** 2 + sv ** 2).sum()
            for k in range(3): best[k] = min(best.get(k, (1e9,)), (X[k] + ld, sv, k))
            if sv == .06: p = P[0]
        print("%d G %.1f plx %.2f visits %d | -2lnL: 5 par %.0f, wide A>0 %.0f, A<0 %.0f | channel B: Kepler %.0f jerk %.0f lens %.0f | A>0: t0 %.2f b %.0f mas, %.0f mas/yr, theta_E %.1f, pi_rel %.2f | %.0f s" % (r.source_id, r.g, r.p_plx, len(V[0]), *(best[k][0] for k in range(3)), r.vK, r.v9, r.vL, p[0] + 2017.5, p[1], np.exp(p[2]), np.exp(p[5] / 2), np.exp(p[4]), time.time() - T0), flush=True)
