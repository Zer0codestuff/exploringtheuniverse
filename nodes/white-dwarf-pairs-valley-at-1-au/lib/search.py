"""Blind orbit search for one star: best circular periods, eccentric refinement, outlying transits removed. z = (n - 12) / 2 ln(chi2 single / chi2 orbit)"""
import numpy as np, orbfit as O
from scipy.optimize import minimize
F = np.arange(.12, 50, .045); EG = np.array([0, .3, .55, .75, .88]); FG = np.arange(18) / 18 * 2 * np.pi; Z0 = np.zeros(1)
def search(t, s, c, w, sg, X):
    k = np.ones(len(t), bool); PG = 1 / F
    for it in range(3):
        T, S, C, W, Y, XX = t[k], s[k], c[k], 1 / np.hypot(sg[k], .03), w[k], X[k]; Q, _ = np.linalg.qr(XX * W[:, None]); r = Y * W; r = r - Q @ (Q.T @ r); x0 = r @ r; n = len(T)
        if it == 0:
            o = O.grid(PG, Z0, Z0, T, S, C, W, Q, r)[0][:, 0, 0]; top = []
            for i in np.argsort(o):
                if all(abs(F[i] - F[j]) > .12 for j in top): top.append(i)
                if len(top) == 8: break
            g = O.grid(PG[top], EG, FG, T, S, C, W, Q, r)[0]; st = []
            for a in range(8): e, f = np.unravel_index(np.argmin(g[a]), g[a].shape); st.append((g[a, e, f], PG[top[a]], EG[e], FG[f]))
            st = sorted(st)[:4] + [(o[top[0]], PG[top[0]], .1, 0.)]
        else: st = [(b[0], b[1], b[2], b[3])]
        fun = lambda q: O.shape(min(max(np.exp(q[0]), .015), 12), min(max(q[1], 0), .95), q[2], T, S, C, W, Q, r)[0] * (1 + 10 * max(-q[1], 0) + 10 * max(q[1] - .95, 0) + max(q[0] - np.log(12), 0) + max(np.log(.015) - q[0], 0)); R = []
        for _, P, e, f in st: h = min(.02 * P, .05) + .004 * P * P; z = minimize(fun, [np.log(P), e, f], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-3, maxiter=500, initial_simplex=[[np.log(P), e, f], [np.log(P + h), e, f], [np.log(P), e + (.1 if e < .8 else -.1), f], [np.log(P), e, f + .4]])); R.append((z.fun, np.exp(z.x[0]), float(np.clip(z.x[1], 0, .95)), z.x[2]))
        b = min(R); x1, p = O.shape(b[1], b[2], b[3], T, S, C, W, Q, r); E = np.array([O.ecc_anom(2 * np.pi * x / b[1] + b[3], b[2]) for x in t]); u, v = np.cos(E) - b[2], np.sqrt(1 - b[2]**2) * np.sin(E); y = c * (p[0] * u + p[2] * v) + s * (p[1] * u + p[3] * v); q = np.linalg.lstsq(XX * W[:, None], (Y - y[k]) * W, rcond=None)[0]; d = w - y - X @ q; m = np.median(d[k]); h = max(1.4826 * np.median(np.abs(d[k] - m)), .02); k2 = np.abs(d - m) < 6 * np.hypot(h, sg)
        if (k2 == k).all() or k2.mean() < .88: break
        k = k2
    A5 = np.linalg.lstsq(XX * W[:, None], Y * W, rcond=None)[0]; return dict(z=(n - 12) / 2 * np.log(x0 / x1), P=b[1], e=b[2], a0=O.semi(p), plx=q[2], plx5=A5[2], rms5=np.sqrt(np.mean((Y - XX @ A5)**2)), rms=np.sqrt(np.mean(d[k]**2)), n=n, cut=int((~k).sum()), x2=x1 / (n - 12))
