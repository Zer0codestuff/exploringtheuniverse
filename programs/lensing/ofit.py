"""Joint fit of a dense ground-based light curve (OGLE-IV I band), Gaia G photometry and Gaia epoch astrometry with one point lens.

Nonlinear parameters q = t0, ln tE, u0, phi, ln piE (barycentric frame, the observer enters through its own parallax factors: Earth for OGLE, Gaia for Gaia).
Linear parameters: source and blend flux of each light curve; five astrometric terms, theta_E and the offset of the blend (VIM, two terms). sign = -1 forces theta_E < 0 (impossible, the control).
fit(...) -> dict; see NM."""
import os, sys, numpy as np, pandas as pd
from numba import njit
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
from scan import qr, solve, FLOOR
from refine import lens_vec
import ephem
_E = None; GF = .003                                                               # floor of the Gaia G errors, mag (0.0005 for the bright channel A)
def earth(t, ra, de):
    """Parallax factors (east, north) of the geocentre at Julian years from J2017.5; same sign convention as ephem.factors."""
    global _E
    if _E is None:
        from astropy.coordinates import get_body_barycentric; from astropy.time import Time
        g = np.arange(-12., 9.5, 1 / 365.25); _E = g, get_body_barycentric("earth", Time(2457936.875 + g * 365.25, format="jd", scale="tdb")).xyz.to("au").value
    P = np.array([np.interp(t, _E[0], _E[1][i]) for i in range(3)]); a, d = np.radians(ra), np.radians(de)
    return P[0] * np.sin(a) - P[1] * np.cos(a), P[0] * np.cos(a) * np.sin(d) + P[1] * np.sin(a) * np.sin(d) - P[2] * np.cos(d)

@njit(cache=True, fastmath=True, error_model="numpy")
def amp(q, t, pE, pN, A):
    tE = np.exp(q[1]); pi = np.exp(q[4]); s = np.sin(q[3]); c = np.cos(q[3])
    for i in range(len(t)):
        x = (t[i] - q[0]) / tE; a = x * s + q[2] * c - pi * pE[i]; b = x * c - q[2] * s - pi * pN[i]; u2 = a * a + b * b + 1e-10; A[i] = (u2 + 2) / np.sqrt(u2 * (u2 + 4))

@njit(cache=True, fastmath=True, error_model="numpy")
def flux(A, f, w, r, mode=0.):
    """f = fs*A + fb with fs > 0 and -0.1 <= fb/(fs+fb); residuals in r. Returns fs, fb."""
    n = len(A)
    if n == 0: return 1., 0.
    s = 0.; sa = 0.; saa = 0.; sf = 0.; saf = 0.
    for i in range(n): v = w[i] * w[i]; s += v; sa += v * A[i]; saa += v * A[i] * A[i]; sf += v * f[i]; saf += v * A[i] * f[i]
    D = s * saa - sa * sa; fs = (s * saf - sa * sf) / (D + 1e-30); fb = (sf - fs * sa) / s
    if mode == 1. or fb < -.1 * abs(fs + fb) or fs <= 0: fs = max(saf / saa, 0.); fb = 0.
    for i in range(n): r[i] = (f[i] - fs * A[i] - fb) * w[i]
    return fs, fb

@njit(cache=True, fastmath=True, error_model="numpy")
def fluxk(A, f, w, k, r, mode):
    """Several light curves one after another, k = series number. Series 0 (OGLE) follows mode; the others (KMTNet difference photometry, arbitrary zero point) always have a free slope and offset."""
    n = len(A); i = 0; fs = 1.; fb = 0.
    while i < n:
        j = i
        while j < n and k[j] == k[i]: j += 1
        if k[i] == 0: fs, fb = flux(A[i:j], f[i:j], w[i:j], r[i:j], mode)
        else: linfree(A[i:j], f[i:j], w[i:j], r[i:j])
        i = j
    return fs, fb
@njit(cache=True, fastmath=True, error_model="numpy")
def linfree(A, f, w, r):
    s = 0.; sa = 0.; saa = 0.; sf = 0.; saf = 0.; n = len(A)
    for i in range(n): v = w[i] * w[i]; s += v; sa += v * A[i]; saa += v * A[i] * A[i]; sf += v * f[i]; saf += v * A[i] * f[i]
    a = max((s * saf - sa * sf) / (s * saa - sa * sa + 1e-30), 0.); b = (sf - a * sa) / (s + 1e-30)
    for i in range(n): r[i] = (f[i] - a * A[i] - b) * w[i]
    return a, b

@njit(cache=True, fastmath=True, error_model="numpy")
def useg(q, t, S, C, pE, pN):
    """Source minus lens separation along scan in theta_E."""
    tE = np.exp(q[1]); pi = np.exp(q[4]); s = np.sin(q[3]); c = np.cos(q[3]); r = np.empty(len(t))
    for i in range(len(t)): x = (t[i] - q[0]) / tE; r[i] = S[i] * (x * s + q[2] * c - pi * pE[i]) + C[i] * (x * c - q[2] * s - pi * pN[i])
    return r

@njit(cache=True, fastmath=True, error_model="numpy")
def res(q, V, Q, yp, w, O, G, sg, r, VIM):
    """r = [OGLE, Gaia G, astrometry]; returns fs, fb, gs, gb, theta_E, its error."""
    t, S, C, pE, pN = V; to, fo, wo, oE, oN, ko = O; tg, fg, wg, gE, gN = G; no = len(to); ng = len(tg); n = len(t)
    A = np.empty(no); amp(q, to, oE, oN, A); mode = VIM[2]; fs, fb = fluxk(A, fo, wo, ko, r[:no], mode); B = np.empty(ng); amp(q, tg, gE, gN, B); gs, gb = flux(B, fg, wg, r[no:no + ng], mode)
    f0 = gs / (gs + gb + 1e-30) if ng > 14 else fs / (fs + fb + 1e-30); K = np.empty((3, n)); d = np.empty(n); lens_vec(q, t, S, C, pE, pN, n, K[0], d); lu = 1. if mode == 3. else 0.; ux = useg(q, t, S, C, pE, pN)
    for i in range(n):                                                                  # source share of the light at each Gaia epoch: dilutes the shift and moves the blended centroid (VIM)
        a_ = f0 * 10 ** (-.4 * d[i]); g = a_ / (a_ + max(1 - f0, 0.)); K[0, i] *= g; K[0, i] -= (1 - g) * lu * ux[i]; K[0, i] *= w[i]; K[1, i] = S[i] * (1 - g) * w[i]; K[2, i] = C[i] * (1 - g) * w[i]
    for c in range(3):
        for a in range(5):
            s = 0.
            for i in range(n): s += Q[a, i] * K[c, i]
            for i in range(n): K[c, i] -= s * Q[a, i]
    M = np.zeros((3, 3)); v = np.zeros(3)
    for c in range(3):
        for i in range(n): v[c] += K[c, i] * yp[i]
        for e in range(c + 1):
            s = 0.
            for i in range(n): s += K[c, i] * K[e, i]
            M[c, e] = s; M[e, c] = s
    rg = 2.5e-5 if mode == 0. else 1e6; M[0, 0] += 1e-6; M[1, 1] += rg; M[2, 2] += rg                                # weak prior: blend within about 200 mas
    x = np.linalg.solve(M, v); eth = np.sqrt(np.linalg.inv(M)[0, 0]); th = x[0]
    if sg == 0. or th * sg < 0:
        th = 0.; dt = M[1, 1] * M[2, 2] - M[1, 2] ** 2; x[1], x[2] = (M[2, 2] * v[1] - M[1, 2] * v[2]) / dt, (M[1, 1] * v[2] - M[1, 2] * v[1]) / dt
    for i in range(n): r[no + ng + i] = yp[i] - th * K[0, i] - x[1] * K[1, i] - x[2] * K[2, i]
    VIM[0] = x[1]; VIM[1] = x[2]
    if len(VIM) > 3: VIM[3] = -.5 * np.log(np.linalg.det(M)) + np.log(rg)                             # marginalisation over theta_E (flat) and the blend offset (normal prior)
    return fs, fb, gs, gb, th, eth

def cols(q, V, f0, mode=0.):
    """Astrometric columns at every epoch: lens shift per theta_E, VIM east, VIM north."""
    n = len(V[0]); e = np.empty(n); d = np.empty(n); lens_vec(q, *V, n, e, d); a = f0 * 10 ** (-.4 * d); g = a / (a + max(1 - f0, 0.)); return e * g - (useg(q, *V) * (1 - g) if mode == 3. else 0.), V[1] * (1 - g), V[2] * (1 - g)

@njit(cache=True, error_model="numpy")
def lmo(q0, lo, hi, V, Q, yp, w, O, G, sg, nit, mode=0.):
    st = np.array([2e-5, 1e-4, 1e-4, 1e-3, 1e-3]); N = len(O[0]) + len(G[0]) + len(V[0]); r = np.empty(N); r1 = np.empty(N); J = np.empty((N, 5)); vm = np.zeros(3); vm[2] = mode; q = q0.copy(); lam = 1e-2; res(q, V, Q, yp, w, O, G, sg, r, vm); f = (r * r).sum()
    for it in range(nit):
        for j in range(5): z = q.copy(); z[j] += st[j]; res(z, V, Q, yp, w, O, G, sg, r1, vm); J[:, j] = (r1 - r) / st[j]
        H = J.T @ J; g = J.T @ r; ok = False
        for tr in range(8):
            B = H.copy()
            for j in range(5): B[j, j] += lam * H[j, j] + 1e-9
            z = np.minimum(np.maximum(q - np.linalg.solve(B, g), lo), hi); res(z, V, Q, yp, w, O, G, sg, r1, vm); f1 = (r1 * r1).sum()
            if f1 < f: ok = True; break
            lam *= 5
        if not ok: break
        dd = f - f1; q = z; f = f1; r[:] = r1; lam = max(lam / 5, 1e-8)
        if dd < 1e-3 * (1 + 1e-4 * f): break
    return f, q, H

def prep(v, ph, og, ra, de):
    """v: [t th w s x fw pE pN]; ph: Gaia (t, mag, err); og: OGLE (t, I, err). Errors rescaled later."""
    t, th, w, s, x, fw, pE, pN = v; S, C = np.sin(th), np.cos(th); W = 1 / np.sqrt(s ** 2 * np.maximum(x, 1) + FLOOR ** 2); X = np.array([S, C, fw, t * S, t * C])
    f = lambda m, e, m0: (10 ** (-.4 * (m - m0)), 10 ** (.4 * (m - m0)) / (.921034 * e))
    to, mo, eo = og[:3]; I0 = np.median(mo) if len(mo) else 18.; fo, wo = f(mo, np.hypot(eo, .003), I0); oE, oN = earth(to, ra, de); tg, mg, eg = ph; G0 = np.median(mg) if len(mg) else 18.; fg, wg = f(mg, np.hypot(eg, GF), G0); tw = tg - np.ceil(np.maximum(tg - 2.56, 0)) + np.ceil(np.maximum(-2.94 - tg, 0)); gE, gN = ephem.factors(tw * ephem.YR + ephem.TREF, ra, de) if len(tg) else (tg, tg)   # whole-year wrap for shifted light curves
    ko = np.zeros(len(to), np.int64)
    if len(og) > 3 and og[3]:
        for j, (a, b, c) in enumerate(og[3]): e = earth(a, ra, de); to = np.r_[to, a]; fo = np.r_[fo, b]; wo = np.r_[wo, 1 / c]; oE = np.r_[oE, e[0]]; oN = np.r_[oN, e[1]]; ko = np.r_[ko, np.full(len(a), j + 1, np.int64)]
    return dict(V=(t, S, C, pE, pN), X=X, y=w, W=W, O=(to, fo, wo, oE, oN, ko), G=(tg, fg, wg, gE, gN), I0=I0, G0=G0)
class Merged(list): """Visit-merged data: visits() then only adds sv."""
def visits(v, sv=0., gap=.004):
    """Merge transits of one visit (same scan direction within 4 deg, gaps under 1.5 d) into one datum with an extra common error sv in mas: residuals of successive transits are correlated in crowded fields."""
    if isinstance(v, Merged): z = Merged(v); z[3] = np.sqrt(np.asarray(v[3]) ** 2 + sv ** 2); return z
    t, th, w, s, x, fw, pE, pN = v; o = np.argsort(t); g = np.zeros(len(t), int); k = 0; f = 0
    for i in range(1, len(o)):
        a, b = o[i], o[i - 1]; d = (th[a] - th[o[f]] + np.pi) % (2 * np.pi) - np.pi
        if t[a] - t[b] > gap or abs(d) > .07: k += 1; f = i
        g[a] = k
    W = 1 / (s ** 2 * np.maximum(x, 1) + FLOOR ** 2); th = th.copy(); sW = np.bincount(g, W); m = lambda y: np.bincount(g, W * y) / sW
    return Merged([m(t), np.arctan2(m(np.sin(th)), m(np.cos(th))), m(w), np.sqrt(1 / sW + sv ** 2), np.ones(k + 1), m(fw), m(pE), m(pN)])
def fitv(v, ph, og, ra, de, S, sign=1, mode=0., nit=3):
    """fit() on visit-merged astrometry with sv set so that the astrometric chi2 per degree of freedom of the best model is 1. Returns D, fit, sv."""
    sv = 0.
    for i in range(nit):
        D = prep(visits(v, sv), ph, og, ra, de); p = fit(D, S if i == 0 else [p["q"]] + S[::5], sign, mode=mode); nd = max(p["nA"] - 8, 3)
        if i == nit - 1: break
        r2 = p["ca"] / nd; e2 = np.median(1 / D["W"] ** 2); sv = np.sqrt(max(sv ** 2 + e2 * (r2 - 1), 0.))
    return D, p, sv
NM = "chi2 co cg ca t0 tE u0 phi piE thE ethE plx fs gs etE epiE ephi nO nG nA so sg vimE vimN".split()
def fit(D, starts, sign, masks=None, nit=60, mode=0.):
    """sign: +1 real, -1 control, 0 no deflection. mode: 0 free blend at a free position, 1 no blend, 2 free blend at the source position, 3 the blend is the lens itself (luminous lens). masks (from a first fit) freeze outliers and error scales so that chi2 values are comparable."""
    O, G, V = D["O"], D["G"], D["V"]; n = len(V[0]); lo = np.array([-9., np.log(.01), -4., -1e3, np.log(1e-3)]); hi = np.array([7., np.log(12.), 4., 1e3, np.log(5.)])
    if masks is None: masks = dict(o=np.ones(len(O[0]), bool), g=np.ones(len(G[0]), bool), a=np.ones(n, bool), so=np.ones(9), sg=1.); rounds = 4
    else: rounds = 1
    best = None
    for rd in range(rounds):
        mo, mg, ma = masks["o"], masks["g"], masks["a"]; o = tuple(np.ascontiguousarray(z[mo]) for z in O); g = tuple(np.ascontiguousarray(z[mg]) for z in G); v = tuple(np.ascontiguousarray(z[ma]) for z in V); o = (o[0], o[1], o[2] / masks["so"][o[5]], o[3], o[4], o[5]); g = (g[0], g[1], g[2] / masks["sg"], g[3], g[4])
        w = np.ascontiguousarray(D["W"][ma]); X = np.ascontiguousarray(D["X"][:, ma]); m = len(w); Q = qr(X, w, np.ones(m, bool), m, 5); yp = D["y"][ma] * w
        for a in range(5): yp = yp - (Q[a] @ yp) * Q[a]
        S = starts if rd == 0 else [best[1]] + list(starts[:0]); R_ = [lmo(np.minimum(np.maximum(np.asarray(s, float), lo), hi), lo, hi, v, Q, yp, w, o, g, float(sign), 12 if len(S) > 4 else nit, mode) for s in S]; R_.sort(key=lambda z: z[0])
        if len(S) > 4: R_ = [lmo(z[1], lo, hi, v, Q, yp, w, o, g, float(sign), nit, mode) for z in R_[:4]]; R_.sort(key=lambda z: z[0])
        best = R_[0]; q = best[1]; N = len(o[0]) + len(g[0]) + m; r = np.empty(N); vm = np.zeros(3); vm[2] = mode; p = res(q, v, Q, yp, w, o, g, float(sign), r, vm)
        if rounds > 1 and rd < 3:
            f = np.empty(len(O[0])); A = np.empty(len(O[0])); amp(q, O[0], O[3], O[4], A); z = np.empty(len(A)); so = np.ones(9)
            for j in np.unique(O[5]):
                c_ = O[5] == j; fj = (p[0], p[1]) if j == 0 else linfree(A[c_ & mo], O[1][c_ & mo], O[2][c_ & mo], np.empty((c_ & mo).sum())); z[c_] = (O[1][c_] - fj[0] * A[c_] - fj[1]) * O[2][c_]; so[j] = max(1.4826 * np.median(np.abs(z[c_])), .3); z[c_] /= so[j]
            B = np.empty(len(G[0])); amp(q, G[0], G[3], G[4], B); y = (G[1] - p[2] * B - p[3]) * G[2]; s2 = max(1.4826 * np.median(np.abs(y)), .5) if len(y) else 1.
            f0 = (p[2] / (p[2] + p[3] + 1e-30)) if len(g[0]) > 14 else p[0] / (p[0] + p[1] + 1e-30); K = cols(q, V, f0, mode); yy = D["y"] - p[4] * K[0] - vm[0] * K[1] - vm[1] * K[2]; c = np.linalg.lstsq((D["X"][:, ma] * w).T, yy[ma] * w, rcond=None)[0]; ra_ = (yy - c @ D["X"]) * D["W"]
            masks = dict(o=np.abs(z) < 4, g=np.abs(y) < 4 * s2, a=np.abs(ra_) < 5, so=so, sg=s2)
    f, q, H = best; no, ng = len(o[0]), len(g[0]); cv = np.linalg.pinv(H); e = np.sqrt(np.maximum(np.diag(cv), 0)); f0 = (p[2] / (p[2] + p[3] + 1e-30)) if ng > 14 else p[0] / (p[0] + p[1] + 1e-30); K = cols(q, V, f0, mode); yy = D["y"] - p[4] * K[0] - vm[0] * K[1] - vm[1] * K[2]; c = np.linalg.lstsq((D["X"][:, ma] * w).T, yy[ma] * w, rcond=None)[0]
    u = dict(zip(NM, [f, (r[:no] ** 2).sum(), (r[no:no + ng] ** 2).sum(), (r[no + ng:] ** 2).sum(), q[0], np.exp(q[1]), q[2], q[3], np.exp(q[4]), p[4], p[5], c[2], p[0] / (p[0] + p[1]), p[2] / (p[2] + p[3]) if ng else np.nan, np.exp(q[1]) * e[1], np.exp(q[4]) * e[4], e[3], no, ng, m, masks["so"][0], masks["sg"], vm[0], vm[1]]))
    u["q"] = q; u["masks"] = masks; u["cov"] = cv; return u
def starts(t0, tE, u0): return [[t0, np.log(tE), s * max(u0, .01), f, np.log(p)] for s in (1, -1) for f in np.arange(6) * np.pi / 3 for p in (.03, .2)]
def ogle(ev):
    x = np.loadtxt(f"{R}/data/ogle/lc/{ev}.dat", usecols=(0, 1, 2)); x = x[(x[:, 2] > 0) & (x[:, 2] < .5)]; return (x[:, 0] - 2457936.875) / 365.25, x[:, 1], x[:, 2]
def kmt(ev):
    """Public KMTNet I-band light curves of an OGLE or KMT event as nightly means: list of (t, flux, error) per site and season; [] when absent. Magnitudes of the pySIS files, relative flux, error floor 0.3%."""
    import glob; L = []
    m = pd.read_parquet(R + "/data/kmt/match.parquet"); E = [ev] if ev.startswith("KMT") else m.kmt[m.ev == ev].tolist()
    for f in sorted(sum([glob.glob(f"{R}/data/kmt/lc/{e}/*_I.pysis") for e in E], [])):
        try: x = np.loadtxt(f, ndmin=2)
        except Exception: continue
        if len(x) < 40 or x.shape[1] < 7: continue
        x = x[(x[:, 4] > 0) & (x[:, 4] < 4 * np.median(x[:, 4])) & (x[:, 5] < 8) & (x[:, 3] < 90)]; m0 = np.median(x[:, 3]); y = 10 ** (-.4 * (x[:, 3] - m0)); e = y * .921 * x[:, 4]; n = np.floor(x[:, 0] - .2).astype(int); O = []
        for k in np.unique(n):
            a = n == k; md = np.median(y[a]); a &= np.abs(y - md) < 5 * np.maximum(e, 1.4826 * np.median(np.abs(y[a] - md)))
            if a.sum(): w = 1 / e[a] ** 2; q = a.sum(); sd = y[a].std(ddof=1) if q > 2 else 0; O.append((np.average(x[a, 0], weights=w), np.average(y[a], weights=w), np.hypot(max(1 / np.sqrt(w.sum()), sd / np.sqrt(q)), .003)))
        O = np.array(O)
        if len(O) > 15: L.append(((O[:, 0] + 2450000 - 2457936.875) / 365.25, O[:, 1], O[:, 2]))
    return L[:8]
def lc(ev, dt=0.):
    """(t, I, err, KMT series) of an event, shifted by dt years. With PUB=1 in the environment the OGLE EWS photometry (not free for publication) is left out; the OGLE catalogue light curves (names BLG*, GD*, DG*) and KMTNet stay."""
    e = np.empty(0); og = (e, e, e) if os.environ.get("PUB") == "1" and ev[:2] == "20" else ogle(ev); return (og[0] + dt, og[1], og[2], [(a + dt, b, c) for a, b, c in kmt(ev)])
