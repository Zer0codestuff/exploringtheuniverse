"""Audit (c): orbit of 312030271703261440 from gdr4.epochs with an own Kepler fit; with / without 2014; with fov offset; 14 GAMS-free starts; visit bootstrap; masses"""
import sys; sys.path.insert(0, "."); import numpy as np; from gdr4 import epochs; from gdr4.fit import kepler; from scipy.optimize import least_squares, brentq
b = epochs.load(312030271703261440); t, th, w, s, pf = (b[c].values.astype(float) for c in ("t", "th", "w", "s", "fw")); fov = (b.fov.values == 1).astype(float); vis = np.r_[0, np.cumsum(np.diff(np.sort(t)) * 365.25 > 1)][np.argsort(np.argsort(t))]; M1 = .42
def X(p): P, e, T0 = np.exp(p[0]), p[1], p[2]; M = 2 * np.pi * (t - T0) / P; E = kepler(np.mod(M, 2 * np.pi), e); x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); S, C = np.sin(th), np.cos(th); return np.array([S, C, pf, t * S, t * C, fov, C * x, S * x, C * y, S * y]).T
def fit(k, jit, W=None, P0=(4., 4.7, 5.4, 6., 7., 9.)):
    r = np.sqrt((1. if W is None else W[vis[k]]) / (s[k] ** 2 + jit ** 2)); best = None
    def f(p): A = X(p)[k] * r[:, None]; y = w[k] * r; return y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    for P in P0:
        for ph in ((.05, .3, .55, .8) if W is None else (None,)):
            q0 = [np.log(P), .45, ph * P - P / 2] if ph is not None else BEST
            o = least_squares(f, q0, bounds=([np.log(1.5), 0, -30], [np.log(40), .97, 30]), loss="soft_l1", f_scale=3, x_scale=[.05, .1, .2])
            if best is None or o.cost < best.cost: best = o
    A = X(best.x)[k] * r[:, None]; l = np.linalg.lstsq(A, w[k] * r, rcond=None)[0]; A_, B_, F_, G_ = l[6:]; u, v = (A_**2 + B_**2 + F_**2 + G_**2) / 2, A_ * G_ - B_ * F_; a = np.sqrt(u + np.sqrt(u * u - v * v)); P = np.exp(best.x[0]); al = a / l[2] / P ** (2 / 3); return best, l, dict(P=P * 365.25, e=best.x[1], a=a, plx=l[2], inc=np.degrees(np.arccos(v / a**2)), alpha=al)
mass = lambda al, f=0.: brentq(lambda m: (m + M1) ** (1 / 3) * (m / (m + M1) - f) - al, .05, 9)
rg = np.random.default_rng(1)
for n, k in (("all epochs", np.ones(len(t), bool)), ("without 2014", t > -2.59)):
    j = 0.; k = k.copy()
    for it in range(6):
        o, l, d = fit(k, j); r = w - X(o.x) @ l; e = np.hypot(s, j); k &= abs(r) < 6 * max(1.48 * np.median(abs(r[k])), .05); j = brentq(lambda x: np.mean(r[k] ** 2 / (s[k] ** 2 + x * x)) - (1 - 13 / k.sum()), 0, 5) if np.mean(r[k] ** 2 / s[k] ** 2) > 1 - 13 / k.sum() else 0
    BEST = o.x; B = []
    for _ in range(100): W = np.bincount(rg.integers(0, vis.max() + 1, vis.max() + 1), minlength=vis.max() + 1) + 1e-9; B.append(fit(k, j, W, P0=(1,))[2])
    sd = {q: np.std([x[q] for x in B]) for q in d}; print(n, "transits", k.sum(), "jitter %.3f" % j, "rms %.3f" % r[k].std()); print("   ", {q: f"{d[q]:.3f} +- {sd[q]:.3f}" for q in d}); print("    mass if dark %.3f, with 7%% of the light %.3f, 5%%: %.3f; 16-84%% for 7%%: %s" % (mass(d["alpha"]), mass(d["alpha"], .07), mass(d["alpha"], .05), np.percentile([mass(x["alpha"], .07) for x in B], [2.5, 16, 84, 97.5]).round(3)))
    if n != "all epochs": z = t < -2.59; print("    2014 predicted: residuals", r[z].round(2), "errors", s[z].round(2)); A5 = X(o.x)[:, :6]; q = np.linalg.lstsq(A5[~z], w[~z], rcond=None)[0]; print("    single star residuals", (w - A5 @ q)[z].round(1))
for P in (1500, 1800, 1900, 1995, 2069, 2150, 2300, 2600, 3000):
    lp = np.log(P / 365.25); r_ = np.sqrt(1 / (s ** 2 + j ** 2)); f = lambda p: (lambda A: w * r_ - A @ np.linalg.lstsq(A, w * r_, rcond=None)[0])(X([lp, *p]) * r_[:, None]); o = min((least_squares(f, [e, T], bounds=([0, -30], [.97, 30])) for e in (.4, .6) for T in np.arange(-3, 4, .7)), key=lambda z: z.cost); l = np.linalg.lstsq(X([lp, *o.x]) * r_[:, None], w * r_, rcond=None)[0]; u, v = (l[6:] ** 2).sum() / 2, l[6] * l[9] - l[7] * l[8]; a = np.sqrt(u + np.sqrt(u * u - v * v)); print("P fixed", P, "chi2 %.1f" % (2 * o.cost), "e %.3f alpha %.4f" % (o.x[0], a / l[2] / (P / 365.25) ** (2 / 3)))
