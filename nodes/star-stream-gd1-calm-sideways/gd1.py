"""GD-1: coordinates, stream model (thin part, wide part, field) and samplers."""
import numpy as np
from scipy.optimize import minimize
K = 4.740470464
RK = np.array([[-0.4776303088, -0.1738432154, 0.8611897727], [0.510844589, -0.8524449229, 0.111245042], [0.7147776536, 0.4930681392, 0.4959603976]])   # ICRS to GD-1 axes (Koposov+ 2010)
AG = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])   # ICRS to Galactic axes
SUN = RK @ AG.T @ np.array([12.9, 245.6, 7.78])                              # motion of the Sun, km/s, on GD-1 axes
W = dict(p=6., v=30., a=75., u=75.)                                         # half windows: place across (deg), velocity, motion along, motion across (km/s)
lg = np.log
def frame(d):
    """places (deg), motions and errors (mas/yr) along and across the stream"""
    a, e = np.radians(d.ra.values), np.radians(d.dec.values); r = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), np.sin(e)]); pa = np.array([-np.sin(a), np.cos(a), 0 * a]); pd_ = np.array([-np.sin(e) * np.cos(a), -np.sin(e) * np.sin(a), np.cos(e)])
    x = RK @ r; f1, f2 = np.arctan2(x[1], x[0]), np.arcsin(x[2]); p = RK.T @ np.array([-np.sin(f1), np.cos(f1), 0 * f1]); c, s = (p * pa).sum(0), (p * pd_).sum(0); va, vd, k = d.pmra_error**2, d.pmdec_error**2, d.pmra_pmdec_corr * d.pmra_error * d.pmdec_error
    return np.degrees(f1), np.degrees(f2), (c * d.pmra + s * d.pmdec).values, (-s * d.pmra + c * d.pmdec).values, np.sqrt(c * c * va + s * s * vd + 2 * c * s * k).values, np.sqrt(s * s * va + c * c * vd - 2 * c * s * k).values
def scale(m, e):
    """by how much the listed errors must be multiplied so that quasars stand still (normal core plus a small wide wing)"""
    def f(p): s = e * np.exp(p[0]); q = lambda s: np.exp(-.5 * ((m - p[1]) / s)**2) / s; w = 1 / (1 + np.exp(-p[2])); return -lg((1 - w) * q(s) + w * q(4 * s)).sum()
    r = minimize(f, [0., 0., -4.], method="Nelder-Mead", options=dict(maxiter=2500, xatol=1e-4, fatol=1e-3)); return np.exp(r.x[0]), r.x[1]
def select(m, fl, fa, dr3=False):
    """frozen selection; velocities in km/s at the distance of the stream track, the Sun's own motion taken out. The motion across is not used to select."""
    m = m[m.source_id.notna()].copy(); f1, f2, m1, m2, e1, e2 = frame(m); a, b = np.radians(f1), np.radians(f2); x3 = frame(m.assign(pmra=m.PM_RA, pmdec=m.PM_DEC, pmra_error=m.PM_RA_ERR, pmdec_error=m.PM_DEC_ERR))
    if dr3: m1, m2, e1, e2 = x3[2:]; fl = fa = 1.
    p = np.array([-np.sin(a), np.cos(a), 0 * a]); q = np.array([-np.sin(b) * np.cos(a), -np.sin(b) * np.sin(a), np.cos(b)]); d = SUN @ p / K / (m.PM_PHI1.values - x3[2])          # track distance from the authors' own correction for the Sun
    D = dict(x=m.phi1.values / 30 + 1, p=m.DELTA_PHI2.values, v=m.DELTA_VGSR.values, a=K * d * (m1 - (m.PM_PHI1 - m.DELTA_PM_PHI1).values) + SUN @ p, u=K * d * (m2 - (m.PM_PHI2 - m.DELTA_PM_PHI2).values) + SUN @ q, ev=m.V_ERR.values, ea=K * d * e1 * fl, eu=K * d * e2 * fa, phi1=m.phi1.values, feh=m.FEH.values, d=d)
    k = (m.phi1.between(-60, 0) & (m.ruwe.fillna(9) < 1.4) & (m.ipd_frac_multi_peak < 10)).values & (D["eu"] < (15 if dr3 else 5)); return {c: v[k] for c, v in D.items()}
def cut(D, k): return {c: v[k] for c, v in D.items()}
g = lambda r, s: np.exp(-.5 * (r / s)**2) / s / 2.50662827
def parts(t, D, floor=.5, fb=0., sb=12., skip=""):
    """densities of field, thin and wide part. t: 2 shares, ln spreads thin (place, V, along, across), ln spreads wide (same), track corrections (4 x 3), offsets of the wide part (4). fb = share of stars with an extra velocity scatter sb (pairs)"""
    st, sc, T, oc = t[2:6], t[6:10], t[10:22].reshape(4, 3), t[22:26]; x = D["x"]; P = np.stack([x * 0 + 1, x, x * x]); w = np.exp(np.r_[0, t[0], t[1]]); w /= w.sum(); A, B, C = w[0], w[1], w[2]
    for j, (q, e) in enumerate((("p", 0.), ("v", np.hypot(D["ev"], floor)), ("a", D["ea"]), ("u", D["eu"]))):
        if q in skip: continue
        r = D[q] - T[j] @ P; h = lambda r, s: (1 - fb) * g(r, s) + fb * g(r, np.hypot(s, sb)) if q == "v" and fb else g(r, s); A = A / (2 * W[q]); B = B * h(r, np.hypot(np.exp(st[j]), e)); C = C * h(r - oc[j], np.hypot(np.exp(sc[j]), e))
    return A, B, C
def lnL(t, D, **o):
    if np.exp(t[6]) < 1.5 * np.exp(t[2]) or np.abs(t[2:10]).max() > 12: return -1e12
    T = t[10:22].reshape(4, 3); pr = -.5 * ((T[:, 1:] / np.array([.5, 5, 10, 5])[:, None])**2).sum() - .5 * ((t[22:26] / np.array([1, 5, 20, 5]))**2).sum() - .5 * ((t[2:10] / 3)**2).sum(); v = lg(sum(parts(t, D, **o)) + 1e-300).sum() + pr; return v if np.isfinite(v) else -1e12
def run(D, n=16000, seed=0, **o):
    """maximum, then an adaptive Metropolis chain"""
    f = lambda t: lnL(t, D, **o); x = np.r_[1.8, 1.1, lg(.23), lg(2.3), lg(2.6), .3, lg(2.), lg(6.), lg(30.), lg(3.5), np.zeros(16)]; x = minimize(lambda t: -f(t), x, method="Powell", options=dict(maxiter=25, ftol=1e-5)).x; rng = np.random.default_rng(seed)
    c = .22 * np.diag(np.r_[.15, .15, .05, .12, .15, .2, .08, .15, .15, .15, .03, .05, .05, np.tile([.2, .3, .3], 3), .15, .5, 2, .4]); L = f(x); out = []; acc = 0; sc = 1.
    for i in range(n):
        y = x + sc * c @ rng.normal(size=26); l = f(y)
        if lg(rng.random()) < l - L: x, L = y, l; acc += 1
        out.append(x)
        if i % 400 == 399:
            sc *= np.exp(acc / 400 - .25); acc = 0
            if i in range(1199, n // 2, 400): c = np.linalg.cholesky(np.cov(np.array(out[i // 2:]).T) * 2.4**2 / 26 + 1e-9 * np.eye(26)); sc = min(max(sc, .3), 1.5)
    return np.array(out[n // 2:])
NAMES = dict(thin_width=2, thin_V=3, thin_along=4, thin_across=5, wide_width=6, wide_V=7, wide_along=8, wide_across=9)
def summ(S): return {k: np.exp(np.percentile(S[:, j], [50, 16, 84, 2.5, 97.5])) for k, j in NAMES.items()}          # median, 68 percent, 95 percent
def repeats(z, e2):
    """differences of two measurements of the same stars: floor per measurement, error scale, share and size of the extra scatter (pairs, bad spectra)"""
    def f(p): S = np.sqrt(np.exp(2 * p[3]) * e2 + 2 * np.exp(2 * p[0])); w = 1 / (1 + np.exp(-p[1])); return -lg(.995 * ((1 - w) * g(z, S) + w * g(z, np.hypot(S, np.exp(p[2]) * 1.41421))) + .005 / 400).sum() + .5 * ((p[2] - 2) / .7)**2 + .5 * (p[3] / .3)**2
    p = min((minimize(f, [l, -2, 2, 0], method="Nelder-Mead", options=dict(maxiter=5000, maxfev=5000)) for l in (-1, .5)), key=lambda r: r.fun).x; return np.exp(p[0]), np.exp(p[3]), 1 / (1 + np.exp(-p[1])), np.exp(p[2])
def gmm(v, it=300):
    """two Gaussians on velocities alone, no error correction (statistic of Carlberg+ 2026): narrow, wide, share of the wide one"""
    best = (-1e99,)
    for w, a, b in ((.3, 2.5, 7.), (.15, 3., 10.), (.5, 2., 5.)):
        ma = mb = np.median(v)
        for _ in range(it): A, B = (1 - w) * g(v - ma, a), w * g(v - mb, b); q = B / (A + B + 1e-300); w = q.mean(); ma, mb = (v * (1 - q)).sum() / (1 - q).sum(), (v * q).sum() / q.sum(); a, b = np.sqrt(((v - ma)**2 * (1 - q)).sum() / (1 - q).sum() + 1e-3), np.sqrt(((v - mb)**2 * q).sum() / q.sum() + 1e-3)
        L = lg(A + B + 1e-300).sum()
        if L > best[0]: best = (L, a, b, w) if b > a else (L, b, a, 1 - w)
    return np.array(best[1:])
def ratio(x, e, fb, share=.37, warm=3.28, cold=7.05):
    """ln likelihood ratio: wide part of the warm dark matter streams against that of the cold ones, errors, pairs and field included"""
    def nl(p, wide): a = min(np.exp(p[0]), wide); w = share or 1 / (1 + np.exp(-p[3])); b = 1 / (1 + np.exp(-p[2])); f = lambda s: (1 - fb) * g(x - p[1], np.hypot(e, s)) + fb * g(x - p[1], np.sqrt(e * e + s * s + 144)); return -lg((1 - b) * ((1 - w) * f(a) + w * f(wide)) + b / 60 + 1e-300).sum() + .5 * ((p[2] + 3.2) / .7)**2 + .5 * (p[0] / 5)**2 + (0 if share else .5 * ((p[3] + .5) / .8)**2)
    fit = lambda wd: min(minimize(nl, [q, 0, -3.2, -.5], args=(wd,), method="Nelder-Mead", options=dict(maxiter=3000)).fun for q in (-1, .7))
    if np.isscalar(warm): return fit(cold) - fit(warm)
    G = np.linspace(1, 14, 53); L = -np.array([fit(w) for w in G]); L -= L.max(); av = lambda m, s: (np.exp(L) * g(G - m, s)).sum() / g(G - m, s).sum(); return lg(av(*warm) / av(*cold))      # (value, scatter between simulations): averaged over the scatter
def single(y, e, half=75.):
    """one bell curve plus field stars, no wide part: median, 68 and 95 percent range of the spread (km/s)"""
    s = np.exp(np.linspace(-3.5, 3.5, 141)); mu = np.linspace(np.median(y) - 4, np.median(y) + 4, 25); f = np.linspace(.0, .5, 21); P = np.zeros(len(s))
    for i, a in enumerate(s): d = g(y[None] - mu[:, None], np.hypot(a, e)); P[i] = np.logaddexp.reduce(np.array([lg((1 - b) * d + b / 2 / half + 1e-300).sum(1) for b in f]).ravel())
    P = np.exp(P - P.max()) * s; c = np.cumsum(P) / P.sum(); return np.interp([.5, .16, .84, .025, .975], c, s)       # flat in the spread
