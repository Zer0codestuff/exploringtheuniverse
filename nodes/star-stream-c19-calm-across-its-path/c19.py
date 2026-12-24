"""Star streams in three directions: line of sight, along the stream, across it. Frames, tables, stream model, orbit. Units: kpc, km/s, mas/yr, Myr."""
import numpy as np, pandas as pd, warnings
from scipy.optimize import minimize
from scipy.special import ndtr
warnings.filterwarnings("ignore")
K = 4.740470464
AG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])
SV, SX = np.array([12.9, 245.6, 7.78]), np.array([-8.122, 0, .0208]); SUN = AG.T @ SV
unit = lambda a, b: np.array([np.cos(np.radians(b)) * np.cos(np.radians(a)), np.cos(np.radians(b)) * np.sin(np.radians(a)), np.sin(np.radians(b))])

# ---- frames: phi1 along the stream, phi2 across
END = {"Jhelum": ((321.2, -45.1), (4.7, -51.7)), "ATLAS": ((9.3, -20.9), (30.7, -33.2)), "Aliqa": ((31.7, -31.5), (40.6, -38.3)), "Sgr": ((286., -30.5), (303., -31.5))}
DM = {"Jhelum": (15.4, 0.), "ATLAS": (16.67, -.034), "Aliqa": (16.67, -.034), "Sgr": (17.116, 0.)}          # distance modulus, Li+ 2022; Sagittarius 26.5 kpc
FAC = {"Jhelum": (1.07, 1.07), "C-19": (1.075, 1.06), "ATLAS": (1.09, 1.09), "Aliqa": (1.08, 1.15), "Sgr": (1.07, 1.07)}   # error factors along, across (quasars), fixed before opening
FE0 = {"Jhelum": -1.9, "C-19": -3.36, "ATLAS": -2.2, "Aliqa": -2.2, "Sgr": -1.4}
ME = {"C-19": dict(phi1=10., al=155.7022537531088, ac=-1.746947209519874, vg=-8.485573984557362, d=18.), "Jhelum": dict(phi1=0., al=265.555, ac=4.637, vg=-34.), "ATLAS": dict(phi1=0., al=-186.704, ac=-14.741, vg=-129.708), "Aliqa": dict(phi1=0., al=-156.123, ac=-36.060, vg=-120.398)}   # mean motions only, start of the fits
def rot_ends(n): a, b = unit(*END[n][0]), unit(*END[n][1]); z = np.cross(a, b); z /= np.linalg.norm(z); x = a + b; x /= np.linalg.norm(x); return np.array([x, np.cross(z, x), z])
def rot_fit(ra, dec, p1, p2): U, _, Vt = np.linalg.svd(unit(p1, p2) @ unit(ra, dec).T); return U @ np.diag([1, 1, np.linalg.det(U @ Vt)]) @ Vt   # rotation behind published phi1, phi2
def frame(ra, dec, R): r = R @ unit(np.asarray(ra, float), np.asarray(dec, float)); return np.degrees(np.arctan2(r[1], r[0])), np.degrees(np.arcsin(r[2]))
def motion(d, R):
    """phi1, phi2, motions along and across, their errors and covariance"""
    a, e = np.radians(d.ra.values), np.radians(d.dec.values); pa = np.array([-np.sin(a), np.cos(a), 0 * a]); pd_ = np.array([-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)])
    f1, f2 = frame(d.ra, d.dec, R); x = np.radians(f1); p = R.T @ np.array([-np.sin(x), np.cos(x), 0 * x]); c, s = (p * pa).sum(0), (p * pd_).sum(0); va, vd, k = d.pmra_error**2, d.pmdec_error**2, d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error
    return f1, f2, (c * d.pmra + s * d.pmdec).values, (-s * d.pmra + c * d.pmdec).values, np.sqrt(c * c * va + s * s * vd + 2 * c * s * k).values, np.sqrt(s * s * va + c * c * vd - 2 * c * s * k).values, ((vd - va) * c * s + k * (c * c - s * s)).values
def sun(f1, f2, R):
    """motion of the Sun along, across, in sight"""
    a, b = np.radians(f1), np.radians(f2); V = R @ SUN; return np.array([-np.sin(a), np.cos(a), 0 * a]).T @ V, np.array([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)]).T @ V, np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]).T @ V
def data(t, n, R, fac=1., dscale=1., emax=8.):
    """columns for the fit. t: DR4 columns plus id, V, eV, feh, efeh. Sky motions in km/s at the mean distance, Sun taken out"""
    t = t[(t.ruwe.fillna(9) < 1.4) & (t.ipd_frac_multi_peak < 10)]; f1, f2, m1, m2, e1, e2, c = motion(t, R); fa, fb = FAC[n][0] * fac, FAC[n][1] * fac
    d = (np.full(len(t), 18.) if n == "C-19" else 10**((DM[n][0] + DM[n][1] * f1) / 5 - 2)) * dscale; sx = sun(f1, f2, R); k = K * d
    D = dict(x=(f1 - ME[n]["phi1"]) / (25. if n == "C-19" else 10.), V=t.V.values + sx[2], al=k * m1 + sx[0], ac=k * m2 + sx[1], fe=t.feh.values, eV=t.eV.values, ea=k * e1 * fa, eb=k * e2 * fb, cab=k * k * c * fa * fb, efe=np.hypot(t.efeh.values, .1), oa=k * m1, ob=k * m2, phi1=f1, phi2=f2, id=t.id.values)
    q = np.hypot(D["ea"], D["eb"]) / 1.414 < emax; q &= np.isfinite(D["fe"] + D["V"]); return {a: b[q] for a, b in D.items()}

# ---- stream model of all streams: core, wing (a share with all spreads larger), field; quadratic tracks. Spreads: sight, along, across, with a tie between along and across
g = lambda r, v: np.exp(-.5 * r * r / v) / np.sqrt(2 * np.pi * v)
def one(t, D, fb, lam=1.):
    x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); rV, ra, rb = D["V"] - t[1:4] @ P, D["al"] - t[4:7] @ P, D["ac"] - t[7:10] @ P; sV, sa, sb = np.exp(t[10:13]) * lam; r = np.tanh(t[13]); vv = sV**2 + D["eV"]**2; pV = (1 - fb) * g(rV, vv) + fb * g(rV, vv + 144.)
    a, b, c = sa * sa + D["ea"]**2, sb * sb + D["eb"]**2, r * sa * sb + D["cab"]; q = a * b - c * c; return pV * np.exp(-.5 * (b * ra**2 - 2 * c * ra * rb + a * rb**2) / q) / (2 * np.pi * np.sqrt(q)) * g(D["fe"] - t[14], np.exp(2 * t[15]) + D["efe"]**2)
def stream(t, D, fb=0.): w = .5 / (1 + np.exp(-t[16])); return (1 - w) * one(t, D, fb) + w * one(t, D, fb, 1.8 + np.exp(t[17]))
def lnL(t, D, bg, n, fb=0.):
    if np.abs(t[10:13]).max() > 5 or abs(t[13]) > 2.5: return -1e12
    f = 1 / (1 + np.exp(-t[0])); v = np.log(f * stream(t, D, fb) + (1 - f) * bg + 1e-300).sum(); m = ME[n]
    pr = ((t[1] - m["vg"]) / 25)**2 + ((t[4] - m["al"]) / 40)**2 + ((t[7] - m["ac"]) / 40)**2 + ((t[2:4] / np.array([80, 30]))**2).sum() + ((t[5:7] / np.array([80, 30]))**2).sum() + ((t[8:10] / np.array([30, 15]))**2).sum() + ((t[14] - FE0[n]) / .3)**2 + ((t[15] + 1.5) / .5)**2 + t[13]**2 + ((t[16] + .5) / 1.2)**2 + ((t[17] - .7) / .5)**2
    return v - .5 * pr + t[10:13].sum() - np.exp(t[10:13]).sum() / 40                    # flat in the spreads, mild cut above 40 km/s
def field(D, tv, seed=0, gap=25.):
    """field density: motions and [Fe/H] of stars more than gap from the stream speed, times a normal speed distribution fitted outside the gap; flat if there are too few"""
    from sklearn.mixture import GaussianMixture; x = D["x"]; r0 = np.stack([x * 0 + 1, x, x * x]).T @ tv; far = np.abs(D["V"] - r0) > gap
    if far.sum() < 60: return np.full(len(x), 1 / 100. / 200. / 200. / 2.)
    X = np.stack([D[c] for c in ("al", "ac", "fe")], 1); s = X[far].std(0); Y = X / s; b = min((GaussianMixture(k, reg_covar=.02, random_state=seed, n_init=2).fit(Y[far]) for k in (1, 2, 3, 4)), key=lambda m: m.bic(Y[far])); V, q = D["V"], r0[far]
    nl = lambda p: -(np.log(g(V[far] - p[0], np.exp(2 * p[1]))) - np.log(1 - ndtr((q + gap - p[0]) / np.exp(p[1])) + ndtr((q - gap - p[0]) / np.exp(p[1])))).sum(); z = minimize(nl, [np.mean(V), np.log(V.std())], method="Nelder-Mead").x; return np.exp(b.score_samples(Y)) / s.prod() * g(V - z[0], np.exp(2 * z[1]))
def fit(D, n, N=16000, seed=0, fb=0.):
    """samples of the parameters, and the membership of each star"""
    m = ME[n]; t = np.r_[-2. if n != "C-19" else 2.5, m["vg"], 0, 0, m["al"], 0, 0, m["ac"], 0, 0, 2., 2., 2., 0, FE0[n], -1.5, -.5, .7]
    for it in range(3):
        bg = field(D, t[1:4], seed); st = [t] + [np.r_[t[:10], np.log([a, a, a]), t[13:]] for a in (4., 15.)]; r = [minimize(lambda q: -lnL(q, D, bg, n, fb), s, method="Powell", options=dict(maxiter=12, ftol=1e-5)) for s in st]; t = min(r, key=lambda z: z.fun).x; f = 1 / (1 + np.exp(-t[0])); p = f * stream(t, D, fb); p = p / (p + (1 - f) * bg)
        if n == "C-19": break
    rng = np.random.default_rng(seed); c = np.diag(np.r_[.3, 2, 3, 3, 2, 4, 4, 2, 3, 3, .2, .25, .25, .3, .05, .2, .6, .3] * .25); L = lnL(t, D, bg, n, fb); out = []; acc = 0; sc = 1.
    for i in range(N):
        y = t + sc * c @ rng.normal(size=18); l = lnL(y, D, bg, n, fb)
        if np.log(rng.random()) < l - L: t, L = y, l; acc += 1
        out.append(t)
        if i % 400 == 399:
            sc *= np.exp(acc / 400 - .25); acc = 0
            if i in range(1199, N // 2, 400): c = np.linalg.cholesky(np.cov(np.array(out[i // 2:]).T) * 2.4**2 / 18 + 1e-9 * np.eye(18)); sc = min(max(sc, .3), 1.5)
    return np.array(out[N // 2:]), p
def result(X, D, p):
    """median, 2.5 and 97.5 percent. free: on the sky at right angles to the mean observed motion, where an error in distance does nothing"""
    w = p > .5; th = np.arctan2(np.average(D["ob"][w]), np.average(D["oa"][w])); a, b, r = np.exp(X[:, 11]), np.exp(X[:, 12]), np.tanh(X[:, 13]); S2 = lambda u, v: np.sqrt(u * u * a * a + v * v * b * b + 2 * u * v * r * a * b); q = lambda s: np.percentile(s, [50, 2.5, 97.5]); return dict(n=p.sum(), sight=q(np.exp(X[:, 10])), along=q(a), across=q(b), free=q(S2(-np.sin(th), np.cos(th))), theta=th)

# ---- full 3 x 3 spread (one bell curve plus 3 percent flat): the tie between sight and along
def cov(p): L = np.zeros((3, 3)); L[0, 0], L[1, 1], L[2, 2] = np.exp(p[:3]); L[1, 0], L[2, 0], L[2, 1] = p[3:6]; return L @ L.T
class Tie:
    def __init__(s, D):
        x = D["x"]; s.D, s.N = D, len(x); s.P = np.stack([x * 0 + 1, x, x * x], 1); s.Y = np.stack([D["V"], D["al"], D["ac"]], 1); E = np.zeros((s.N, 3, 3)); E[:, 0, 0] = D["eV"]**2; E[:, 1, 1] = D["ea"]**2; E[:, 2, 2] = D["eb"]**2; E[:, 1, 2] = E[:, 2, 1] = D["cab"]; s.E = E
    def lnL(s, t):
        if np.abs(t[:3]).max() > 4.5: return -1e12
        S = cov(t[:6]); C = S + s.E; r = s.Y - s.P @ t[6:15].reshape(3, 3); q = np.einsum("ij,ijk,ik->i", r, np.linalg.inv(C), r); d = np.exp(-.5 * q) / np.sqrt(np.linalg.det(C) * (2 * np.pi)**3); return np.log(.97 * d + .03 / 120**3).sum() - .5 * ((t[3:6] / 15)**2).sum() - np.sqrt(np.diag(S)).sum() / 40 + t[:3].sum()
    def sample(s, M=16000, seed=0):
        t = np.r_[1.8, 1.8, 1., 0, 0, 0, np.linalg.lstsq(s.P, s.Y, rcond=None)[0].ravel()]; t = minimize(lambda q: -s.lnL(q), t, method="Powell", options=dict(maxiter=15)).x; rng = np.random.default_rng(seed); c = np.diag(np.r_[.2, .2, .3, 2, 1, 1, np.full(9, 1.5)] * .3); L = s.lnL(t); o = []; sc = 1.; acc = 0
        for i in range(M):
            y = t + sc * c @ rng.normal(size=15); l = s.lnL(y)
            if np.log(rng.random()) < l - L: t, L = y, l; acc += 1
            o.append(t)
            if i % 400 == 399:
                sc *= np.exp(acc / 400 - .25); acc = 0
                if i in range(1199, M // 2, 400): c = np.linalg.cholesky(np.cov(np.array(o[i // 2:]).T) * 2.4**2 / 15 + 1e-9 * np.eye(15)); sc = min(max(sc, .3), 1.5)
        s.X = np.array(o[M // 2:]); return s.X
    def shuffle(s, n=20000):
        """weighted correlation of the residuals in sight and along, and the share of shuffled samples as low"""
        t = np.median(s.X, 0); r = s.Y - s.P @ t[6:15].reshape(3, 3); w = 1 / np.sqrt((36 + s.D["eV"]**2) * (49 + s.D["ea"]**2)); st = lambda a, b: (a * b * w).sum() / np.sqrt((a * a * w).sum() * (b * b * w).sum()); o = st(r[:, 0], r[:, 1]); rng = np.random.default_rng(1); return o, np.mean([st(r[:, 0], r[rng.permutation(s.N), 1]) <= o for _ in range(n)])
    def angle(s, k, ntrack=40):
        """direction of the tie (degrees; 0 = only sight, -90 = only along) for the stars k, tracks from the full fit"""
        A = []; rng = np.random.default_rng(0); tr = s.X[::20]
        for t0 in tr[rng.integers(0, len(tr), ntrack)]:
            r = (s.Y - s.P @ t0[6:15].reshape(3, 3))[k]; E = s.E[k]
            def lp(p):
                if np.abs(p[:3]).max() > 4.5: return -1e12
                S = cov(p); C = S + E; q = np.einsum("ij,ijk,ik->i", r, np.linalg.inv(C), r); d = np.exp(-.5 * q) / np.sqrt(np.linalg.det(C) * (2 * np.pi)**3); return np.log(.97 * d + .03 / 120**3).sum() - .5 * ((p[3:6] / 15)**2).sum() - np.sqrt(np.diag(S)).sum() / 40 + p[:3].sum()
            p = np.array([2., 1.5, .8, -4, 0, 0]); l = lp(p)
            for i in range(2500):
                y = p + rng.normal(size=6) * np.array([.15, .15, .3, 1.5, 1, 1]) * .7; m = lp(y)
                if np.log(rng.random()) < m - l: p, l = y, m
                if i > 500 and i % 50 == 0: A.append(np.linalg.eigh(cov(p)[:2, :2])[1][:, 1])
        A = np.array(A); a = np.degrees(np.arctan2(A[:, 1], A[:, 0])); return np.percentile((a + 45 + 90) % 180 - 90 - 45, [50, 2.5, 97.5])

# ---- slope of the speeds with phi2 (the place across the stream), full fit with wing and field, normal of the orbital plane
def design(D, slope):
    x = D["x"]; P = np.stack([x * 0 + 1, x, x * x], 1)
    if not slope: return P
    r = D["phi2"] - P @ np.linalg.lstsq(P, D["phi2"], rcond=None)[0]; return np.c_[P, r]                       # degrees from the middle line of the stars themselves
GR = np.linspace(.05, 30, 120)
def spread(y, e, P):
    """spread with the track integrated out: median, 2.5, 97.5 percent; track and errors at the median"""
    W = 1 / (GR[:, None]**2 + e**2); A = np.einsum("gi,ij,ik->gjk", W, P, P); b = np.einsum("gi,ij,i->gj", W, P, y); t = np.linalg.solve(A, b[..., None])[..., 0]; q = (W * (y - t @ P.T)**2).sum(1); l = .5 * np.log(W).sum(1) - .5 * np.linalg.slogdet(A)[1] - .5 * q; p = np.exp(l - l.max()); c = np.cumsum(p) / p.sum(); s = np.interp([.5, .025, .975], c, GR); i = np.argmin(np.abs(GR - s[0])); return s, t[i], np.sqrt(np.diag(np.linalg.inv(A[i])))
def tie(r1, r2, D): w = 1 / np.sqrt((36 + D["eV"]**2) * (49 + D["ea"]**2)); return (r1 * r2 * w).sum() / np.sqrt((r1 * r1 * w).sum() * (r2 * r2 * w).sum())
def measure(D):
    o = {}
    for k in (0, 1):
        P = design(D, k); s1, t1, e1 = spread(D["V"], D["eV"], P); s2, t2, e2 = spread(D["al"], D["ea"], P); s3, t3, e3 = spread(D["ac"], D["eb"], P); o["s%d" % k] = (s1, s2, s3); o["tie%d" % k] = tie(D["V"] - P @ t1, D["al"] - P @ t2, D)
        if k: o["b"] = (t1[3], t2[3], t3[3]); o["eb"] = (e1[3], e2[3], e3[3]); o["w2"] = P[:, 3].std()
    return o
class Full:
    """core with a full 3 x 3 spread, wing, field; tracks quadratic in phi1, with or without a slope in phi2"""
    def __init__(s, D, slope, bg, fb=0.):
        s.fb = fb; s.D, s.bg, s.P = D, bg, design(D, slope); s.k = s.P.shape[1]; s.Y = np.stack([D["V"], D["al"], D["ac"]], 1); n = len(D["x"]); E = np.zeros((n, 3, 3)); E[:, 0, 0], E[:, 1, 1], E[:, 2, 2] = D["eV"]**2, D["ea"]**2, D["eb"]**2; E[:, 1, 2] = E[:, 2, 1] = D["cab"]; s.E = E; s.fe = g(D["fe"] + 3.36, .2**2 + D["efe"]**2)
    def lnL(s, t):
        if np.abs(t[:3]).max() > 4.5: return -1e12
        S = cov(t[:6]); r = s.Y - s.P @ t[9:].reshape(3, s.k).T; f = 1 / (1 + np.exp(-t[6])); w = .5 / (1 + np.exp(-t[7])); L = 1.8 + np.exp(t[8]); d = 0
        for u, h, e in ((1 - w, 1., 0.), (w, L * L, 0.)) if not s.fb else (((1 - w) * (1 - s.fb), 1., 0.), (w * (1 - s.fb), L * L, 0.), ((1 - w) * s.fb, 1., 144.), (w * s.fb, L * L, 144.)): C = h * S + s.E; C[:, 0, 0] += e; q = np.einsum("ij,ijk,ik->i", r, np.linalg.inv(C), r); d = d + u * np.exp(-.5 * q) / np.sqrt(np.linalg.det(C) * (2 * np.pi)**3)
        return np.log(f * d * s.fe + (1 - f) * s.bg + 1e-300).sum() - .5 * ((t[3:6] / 15)**2).sum() - np.sqrt(np.diag(S)).sum() / 40 + t[:3].sum() - .5 * (((t[6] - 2.5) / 2)**2 + ((t[7] + .5) / 1.2)**2 + ((t[8] - .7) / .5)**2)
    def sample(s, M=60000, seed=0):
        t = np.r_[1.8, 1.8, .8, 0, 0, 0, 2.5, -.5, .7, np.linalg.lstsq(s.P, s.Y, rcond=None)[0].T.ravel()]; t = minimize(lambda q: -s.lnL(q), t, method="Powell", options=dict(maxiter=15)).x; n = len(t); rng = np.random.default_rng(seed); c = np.diag(np.r_[.2, .2, .3, 2, 1, 1, .5, .5, .3, np.full(n - 9, 1.5)] * .25); l = s.lnL(t); o = []; sc = 1.; a = 0
        for i in range(M):
            y = t + sc * c @ rng.normal(size=n); m = s.lnL(y)
            if np.log(rng.random()) < m - l: t, l = y, m; a += 1
            o.append(t)
            if i % 400 == 399:
                sc *= np.exp(a / 400 - .25); a = 0
                if i in range(1199, M // 2, 400): c = np.linalg.cholesky(np.cov(np.array(o[i // 2:]).T) * 2.4**2 / n + 1e-9 * np.eye(n)); sc = min(max(sc, .3), 1.5)
        s.X = np.array(o[M // 2:])[::10]; return s.X
def normal(R, D, q=1.):
    """components (sight, along, across) of the normal of the orbital plane at each star: place and speed of the stream there"""
    m = ME["C-19"]; f1, f2 = np.radians(D["phi1"]), np.radians(D["phi2"]); r = np.array([np.cos(f2) * np.cos(f1), np.cos(f2) * np.sin(f1), np.sin(f2)]); p = np.array([-np.sin(f1), np.cos(f1), 0 * f1]); w = np.array([-np.sin(f2) * np.cos(f1), -np.sin(f2) * np.sin(f1), np.cos(f2)]); x0 = (AG @ R.T).T @ SX; t = design(D, 0) @ np.linalg.lstsq(design(D, 0), np.stack([D["V"], D["al"], D["ac"]], 1), rcond=None)[0]; sx = sun(D["phi1"], D["phi2"], R); al, ac = (t[:, 1] - sx[0]) * q + sx[0], (t[:, 2] - sx[1]) * q + sx[1]; X = r * 18 * q + x0[:, None]; v = r * t[:, 0] + p * al + w * ac; n = np.cross(X.T, v.T); n /= np.linalg.norm(n, axis=1)[:, None]; return np.stack([(n * r.T).sum(1), (n * p.T).sum(1), (n * w.T).sum(1)], 1)
def chance(D, slope, n=20000, seed=5):
    """tie, and the share of shuffled samples as low when the track is fitted again each time"""
    rng = np.random.default_rng(seed); p = design(D, slope); H1, H2 = (np.eye(len(p)) - p @ np.linalg.solve((p.T * u) @ p, p.T * u) for u in (1 / (49 + D["eV"]**2), 1 / (49 + D["ea"]**2))); r1, r2 = H1 @ D["V"], H2 @ D["al"]; c = tie(r1, r2, D); return c, np.mean([tie(r1, H2 @ r2[rng.permutation(len(p))], D) <= c for _ in range(n)])
def slope_chance(D, n=20000, seed=5):
    """share of samples with shuffled phi2 in which the slopes in sight and along differ as much"""
    rng = np.random.default_rng(seed); P = design(D, 1); s = [x[0] for x in measure(D)["s1"]]; W = [1 / (s[0]**2 + D["eV"]**2), 1 / (s[1]**2 + D["ea"]**2)]
    def d(z): p = np.c_[P[:, :3], z]; a = [np.linalg.solve((p.T * w) @ p, (p.T * w) @ y)[3] for w, y in zip(W, (D["V"], D["al"]))]; return a[0] - a[1]
    o = d(P[:, 3]); return o, np.mean([abs(d(P[rng.permutation(len(P)), 3])) >= abs(o) for _ in range(n)])
def mocks(M, D, n, seed):
    """n samples of a model stream (table M) measured like the data: stars near the same phi1, the errors of the real stars"""
    rng = np.random.default_rng(seed); f1, f2, v, al, ac = (M[k].values.astype(float) for k in ("phi1", "phi2", "sight", "along", "across")); near = [np.argsort(np.abs(f1 - p))[:max(12, len(f1) // 40)] for p in D["phi1"]]; ea, eb = D["ea"], D["eb"]; r = D["cab"] / ea / eb; o = []
    for _ in range(n): j = np.array([rng.choice(k) for k in near]); c = rng.normal(size=(2, len(j))); o.append(measure(dict(x=(f1[j] - 10) / 25, phi2=f2[j], V=v[j] + rng.normal(size=len(j)) * D["eV"], al=al[j] + ea * c[0], ac=ac[j] + eb * (r * c[0] + np.sqrt(1 - r * r) * c[1]), eV=D["eV"], ea=ea, eb=eb)))
    return o

# ---- orbit: Hernquist bulge and nucleus, NFW halo, Miyamoto-Nagai disc
G, KM = 4.30091e-6, 1.0227122e-3
def acc(x):
    r = np.sqrt((x**2).sum(0)) + 1e-6; f = G * 5e9 / (r * (r + 1.)**2) + G * 1.71e9 / (r * (r + .07)**2) + G * 5.4e11 * 1.0440515532880157 * (np.log1p(r / 15.62) - r / (r + 15.62)) / r**3; zb = np.sqrt(x[2]**2 + .28**2); Q = (x[0]**2 + x[1]**2 + (3 + zb)**2)**1.5
    A = -f * x; A[:2] -= G * 6.8e10 / Q * x[:2]; A[2] -= G * 6.8e10 / Q * x[2] * (3 + zb) / zb; return A * KM
def run(s, T, dt=.5):
    x, v = s[:3].reshape(3, 1).copy(), s[3:].reshape(3, 1).copy(); h = np.sign(T) * dt; out = [np.r_[x[:, 0], v[:, 0]]]; A = acc(x)
    for _ in range(int(round(abs(T) / dt))): v = v + A * h / 2; x = x + v * KM * h; A = acc(x); v = v + A * h / 2; out.append(np.r_[x[:, 0], v[:, 0]])
    return np.array(out)
PH = np.array([-5., 5, 15, 25, 35])
def seen(tr, R):
    """an orbit as it would be measured at a fixed 18 kpc: sight, along, across at the places PH"""
    x = (AG @ R.T).T @ (tr[:, :3].T - SX[:, None]); d = np.sqrt((x**2).sum(0)); f1, f2 = np.degrees(np.arctan2(x[1], x[0])), np.degrees(np.arcsin(x[2] / d)); v = R @ AG.T @ (tr[:, 3:].T - SV[:, None]); a, b = np.radians(f1), np.radians(f2); r, p, q = np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]), np.array([-np.sin(a), np.cos(a), 0 * a]), np.array([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)]); sx = sun(f1, f2, R)
    y = ((v * r).sum(0) + sx[2], 18 / d * (v * p).sum(0) + sx[0], 18 / d * (v * q).sum(0) + sx[1]); i = j = np.argmin(np.hypot(f1 - 10, f2) + 100 * (np.abs(d - 18) > 6))
    while i > 0 and abs(f1[i - 1] - f1[i]) < 5 and -30 < f1[i] < 60: i -= 1
    while j < len(f1) - 1 and abs(f1[j + 1] - f1[j]) < 5 and -30 < f1[j] < 60: j += 1
    o = np.argsort(f1[i:j + 1]); return np.array([np.interp(PH, f1[i:j + 1][o], z[i:j + 1][o]) for z in y])
def directions(R, q=1.):
    """change of what is seen at a fixed place if (a) the orbit is turned by 0.01 rad inside its plane (other phase of the radial swing), (b) the star got 1 km/s more speed at the third pericentre back (energy)"""
    m = ME["C-19"]; x = sun(np.array([10.]), np.zeros(1), R); al, ac = (m["al"] - x[0][0]) * q + x[0][0], (m["ac"] - x[1][0]) * q + x[1][0]; c, z = np.cos(np.radians(10)), np.sin(np.radians(10)); M = AG @ R.T; s = np.r_[M @ np.array([c, z, 0]) * 18 * q + SX, M @ np.array([-z, c, 0]) * al + M @ np.array([0, 0, 1.]) * ac + M @ np.array([c, z, 0]) * m["vg"]]
    orb = np.concatenate([run(s, -400)[::-1], run(s, 400)[1:]]); base = seen(orb, R); L = np.cross(s[:3], s[3:]); L /= np.linalg.norm(L); c, z = np.cos(.01), np.sin(.01); T = lambda y: y * c + np.cross(L, y) * z + np.outer(y @ L, L) * (1 - c); turned = seen(np.c_[T(orb[:, :3]), T(orb[:, 3:])], R) - base
    b = run(s, -3000); r = np.linalg.norm(b[:, :3], axis=1); per = [i for i in range(1, len(r) - 1) if r[i] < r[i - 1] and r[i] <= r[i + 1]][2]; k = b[per].copy(); k[3:] *= 1 + 1 / np.linalg.norm(k[3:]); energy = seen(run(k, (per + 800) * .5)[max(per - 800, 0):], R) - base; return turned, energy
def mean_angle(y, phi):
    """direction in the plane sight/along at the places phi, averaged"""
    a = np.degrees(np.arctan(y[1] / y[0])); a = np.where(a > 80, a - 180, a); return np.polyval(np.polyfit(PH, a, 2), phi).mean()
