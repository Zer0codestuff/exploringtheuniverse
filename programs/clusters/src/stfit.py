"""Round 10: spreads of a stream in three directions. stfit.py mock <stream> | open <stream>. Stream + field in velocity, motion along, motion across (km/s at the track distance, Sun taken out) and [Fe/H]; the stream has a full 2 x 2 spread on the sky, tracks quadratic in phi1. The direction at right angles to the mean observed motion does not feel distance errors."""
import sys, json, warnings, numpy as np, pandas as pd; warnings.filterwarnings("ignore"); A = sys.argv[1:]; sys.path.insert(0, "programs/clusters/src"); import ststream as S; from scipy.optimize import minimize; from sklearn.mixture import GaussianMixture
FAC = {"Indus": (1.07, 1.07), "Jhelum": (1.07, 1.07), "C-19": (1.075, 1.06), "ATLAS": (1.09, 1.09), "Aliqa": (1.08, 1.15), "Phoenix": (1.075, 1.05)}; ME = json.load(open(S.O + "mean.json")); FE0 = {"Indus": -2.0, "Jhelum": -1.9, "C-19": -3.36, "ATLAS": -2.2, "Aliqa": -2.2, "Phoenix": -2.6}; HW = {"C-19": 25.}
def data(n, fac=1., dscale=1., floor=None, pmin=.5, emax=8.):
    t = S.table(n); t = t[(t.ruwe.fillna(9) < 1.4) & (t.ipd_frac_multi_peak < 10)]; t = t[t.prob > pmin] if n == "C-19" else t; R = S.rot(n); f1, f2, m1, m2, e1, e2, c = S.motion(t, R); fa, fb = FAC[n][0] * fac, FAC[n][1] * fac
    d = np.full(len(t), 18.) if n == "C-19" else 10**((S.DM[n][0] + S.DM[n][1] * f1) / 5 - 2); d = d * dscale; sx = S.sun(f1, f2, R); k = S.K * d; fl = floor if floor is not None else (1.36 if n == "C-19" else 0.); D = dict(x=(f1 - ME[n]["phi1"]) / HW.get(n, 10.), V=t.V.values + sx[2], al=k * m1 + sx[0], ac=k * m2 + sx[1], fe=t.feh.values, eV=np.hypot(t.eV.values, fl), ea=k * e1 * fa, eb=k * e2 * fb, cab=k * k * c * fa * fb, efe=np.hypot(t.efeh.values, .1), oa=k * m1, ob=k * m2, d=d, G=t.phot_g_mean_mag.values, id=t.id.values)
    q = np.hypot(D["ea"], D["eb"]) / 1.414 < emax; q &= np.isfinite(D["fe"] + D["V"]); return {a: b[q] for a, b in D.items()}
g = lambda r, v: np.exp(-.5 * r * r / v) / np.sqrt(2 * np.pi * v)
COL = ("V", "al", "ac", "fe"); QP = ["fs", *["V%d" % i for i in range(3)], *["al%d" % i for i in range(3)], *["ac%d" % i for i in range(3)], "sV", "sal", "sac", "rho", "fe", "sfe"]
def one(t, D, fb, lam=1.):
    x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); rV, ra, rb = D["V"] - t[1:4] @ P, D["al"] - t[4:7] @ P, D["ac"] - t[7:10] @ P; sV, sa, sb = np.exp(t[10:13]) * lam; r = np.tanh(t[13]); vv = sV**2 + D["eV"]**2; pV = (1 - fb) * g(rV, vv) + fb * g(rV, vv + 144.); a, b, c = sa * sa + D["ea"]**2, sb * sb + D["eb"]**2, r * sa * sb + D["cab"]; q = a * b - c * c; return pV * np.exp(-.5 * (b * ra**2 - 2 * c * ra * rb + a * rb**2) / q) / (2 * np.pi * np.sqrt(q)) * g(D["fe"] - t[14], np.exp(2 * t[15]) + D["efe"]**2)
def stream(t, D, fb=0.):
    """core plus wing: a share w of the stream stars has all spreads larger by a common factor (as the wide part of GD-1)"""
    w = .5 / (1 + np.exp(-t[16])); return (1 - w) * one(t, D, fb) + w * one(t, D, fb, 1.8 + np.exp(t[17]))
def lnL(t, D, bg, n, fb=0.):
    if np.abs(t[10:13]).max() > 5 or abs(t[13]) > 2.5: return -1e12
    f = 1 / (1 + np.exp(-t[0])); v = np.log(f * stream(t, D, fb) + (1 - f) * bg + 1e-300).sum(); m = ME[n]; return v - .5 * (((t[1] - m["vg"]) / 25)**2 + ((t[4] - m["al"]) / 40)**2 + ((t[7] - m["ac"]) / 40)**2 + ((t[2:4] / np.array([80, 30]))**2).sum() + ((t[5:7] / np.array([80, 30]))**2).sum() + ((t[8:10] / np.array([30, 15]))**2).sum() + ((t[14] - FE0[n]) / .3)**2 + ((t[15] + 1.5) / .5)**2 + (t[13] / 1.)**2 + ((t[16] + .5) / 1.2)**2 + ((t[17] - .7) / .5)**2) + t[10:13].sum() - np.exp(t[10:13]).sum() / 40       # flat in the spreads, mild cut above 40 km/s
def field(D, tv, seed=0, gap=25.):
    """density of the field: motions and [Fe/H] from stars more than gap from the stream velocity, times a normal velocity distribution fitted outside the gap (tv: track coefficients)"""
    from scipy.special import ndtr; x = D["x"]; r0 = np.stack([x * 0 + 1, x, x * x]).T @ tv; far = np.abs(D["V"] - r0) > gap
    if far.sum() < 60: return np.full(len(x), 1 / 100. / 200. / 200. / 2.)
    X = np.stack([D[c] for c in COL[1:]], 1); s = X[far].std(0); Y = X / s; b = min((GaussianMixture(k, reg_covar=.02, random_state=seed, n_init=2).fit(Y[far]) for k in (1, 2, 3, 4)), key=lambda m: m.bic(Y[far])); V, q = D["V"], r0[far]
    nl = lambda p: -(np.log(g(V[far] - p[0], np.exp(2 * p[1]))) - np.log(1 - ndtr((q + gap - p[0]) / np.exp(p[1])) + ndtr((q - gap - p[0]) / np.exp(p[1])))).sum(); z = minimize(nl, [np.mean(V), np.log(V.std())], method="Nelder-Mead").x; return np.exp(b.score_samples(Y)) / s.prod() * g(V - z[0], np.exp(2 * z[1]))
def fit(D, n, N=16000, seed=0, fb=0.):
    m = ME[n]; t = np.r_[-2. if n != "C-19" else 2.5, m["vg"], 0, 0, m["al"], 0, 0, m["ac"], 0, 0, 2., 2., 2., 0, FE0[n], -1.5, -.5, .7]
    for it in range(3):
        bg = field(D, t[1:4], seed); st = [t] + [np.r_[t[:10], np.log([a, a, a]), t[13:]] for a in (4., 15.)]; r = [minimize(lambda q: -lnL(q, D, bg, n, fb), s, method="Powell", options=dict(maxiter=12, ftol=1e-5)) for s in st]; t = min(r, key=lambda z: z.fun).x; f = 1 / (1 + np.exp(-t[0])); p = f * stream(t, D, fb); p = p / (p + (1 - f) * bg)
        if n == "C-19": break
    rng = np.random.default_rng(seed); h = np.r_[.3, 2, 3, 3, 2, 4, 4, 2, 3, 3, .2, .25, .25, .3, .05, .2, .6, .3]; c = np.diag(h * .25); L = lnL(t, D, bg, n, fb); out = []; acc = 0; sc = 1.
    for i in range(N):
        y = t + sc * c @ rng.normal(size=18); l = lnL(y, D, bg, n, fb)
        if np.log(rng.random()) < l - L: t, L = y, l; acc += 1
        out.append(t)
        if i % 400 == 399:
            sc *= np.exp(acc / 400 - .25); acc = 0
            if i in range(1199, N // 2, 400): c = np.linalg.cholesky(np.cov(np.array(out[i // 2:]).T) * 2.4**2 / 18 + 1e-9 * np.eye(18)); sc = min(max(sc, .3), 1.5)
    return np.array(out[N // 2:]), p
def result(X, D, p):
    """spreads: sight, along, across, and at right angles to the mean observed motion (free of distance errors), and along that motion"""
    w = p > .5; oa, ob = np.average(D["oa"][w]), np.average(D["ob"][w]); th = np.arctan2(ob, oa); a, b, r = np.exp(X[:, 11]), np.exp(X[:, 12]), np.tanh(X[:, 13]); S2 = lambda u, v: np.sqrt(u * u * a * a + v * v * b * b + 2 * u * v * r * a * b); q = lambda s: np.round(np.percentile(s, [50, 16, 84, 2.5, 97.5]), 2).tolist(); return dict(n=float(np.round(p.sum(), 1)), sight=q(np.exp(X[:, 10])), along=q(a), across=q(b), free=q(S2(-np.sin(th), np.cos(th))), toward=q(S2(np.cos(th), np.sin(th))), wing=q(.5 / (1 + np.exp(-X[:, 16]))), factor=q(1.8 + np.exp(X[:, 17])), theta=round(float(np.degrees(th)), 1))
def mock(D, n, true, rng, ns=None):
    """field: real stars with their columns drawn independently of the stream region; stream: same errors as real stars"""
    m = ME[n]; M = {k: v.copy() for k, v in D.items()}; N = len(D["x"]); ns = ns or (40 if n == "C-19" else 70); far = (np.abs(D["al"] - m["al"]) > 80) | (np.abs(D["ac"] - m["ac"]) > 80) | (np.abs(D["V"] - m["vg"]) > 60)
    if n != "C-19":                                                          # field with motions like the real one, smooth in velocity
        far = np.abs(D["V"] - m["vg"]) > 25; i = rng.choice(np.where(far)[0], N); M = {k: v[i].copy() for k, v in D.items()}; M["V"] = rng.normal(D["V"].mean(), D["V"].std(), N)
    j = rng.choice(N, min(ns, N), replace=False); z = rng.normal(size=(4, len(j))); e = [(M["ea"][j], M["eb"][j], M["cab"][j])]; C = np.sqrt(np.maximum(e[0][1]**2 - (e[0][2] / e[0][0])**2, 0)); y = rng.normal(size=(2, len(j))); M["V"][j] = m["vg"] + z[0] * true[0] + rng.normal(size=len(j)) * M["eV"][j]; M["al"][j] = m["al"] + z[1] * true[1] + e[0][0] * y[0]; M["ac"][j] = m["ac"] + z[2] * true[2] + e[0][2] / e[0][0] * y[0] + C * y[1]; M["fe"][j] = FE0[n] + z[3] * np.hypot(.2, M["efe"][j]); sx = D["al"] - D["oa"], D["ac"] - D["ob"]; M["oa"], M["ob"] = M["al"] - np.median(sx[0]), M["ac"] - np.median(sx[1]); return M
if __name__ == "__main__":
    n = A[1]
    if A[0] == "mock":
        D = data(n); print(n, "stars", len(D["x"]), "errors sight/along/across %.1f %.1f %.1f" % tuple(np.median(D[k]) for k in ("eV", "ea", "eb"))); rng = np.random.default_rng(4)
        for tr in ((8., 2., 2.), (8., 8., 8.), (3., 3., 3.), (8., 15., 6.)): 
            for s in range(2): X, p = fit(mock(D, n, tr, rng), n, 9000, s); r = result(X, D, p); print("true sight/along/across", tr, "->", {k: r[k] for k in ("n", "sight", "along", "across")}, flush=True)
    if A[0] == "open": D = data(n); X, p = fit(D, n, 24000); print(n, json.dumps(result(X, D, p))); np.savez(S.O + "open_%s.npz" % n, X=X[::10], p=p)
