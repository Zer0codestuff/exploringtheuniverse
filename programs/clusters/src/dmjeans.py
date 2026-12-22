"""Goal 2: number density of the tracers, depth, dispersion profile with depth term, spherical Jeans models with anisotropy: stars, stars + dark matter, modified gravity.
dmjeans.py cluster gmax k"""
import sys, os, json, numpy as np, pandas as pd, emcee
sys.path[:0] = ["programs/clusters/src"]; import dmprof as M; from scipy.optimize import minimize, least_squares
G = 4.30091e-3; rg = np.geomspace(.1, 400, 260); LG = np.log(rg); from numba import njit
def nu(p, r, rt): a, g1, g2 = np.exp(p[0]), p[1], p[2]; return (1 + (r / a) ** 2) ** (-g1 / 2) * (1 + (r / (6 * a)) ** 2) ** (-(g2 - g1) / 2) * np.clip(1 - (r / (1.6 * rt)) ** 2, 0, 1) ** 1.0
def project(f, R):                                                        # surface density of a tabulated f(r)
    u = np.linspace(0, 1, 300) ** 2 * 400; z = u[None]; r = np.sqrt(R[:, None] ** 2 + z ** 2); y = np.interp(r, rg, f, right=0); return 2 * np.trapezoid(y, z, axis=1), np.sqrt(np.trapezoid(y * z ** 2, z, axis=1) / np.maximum(np.trapezoid(y, z, axis=1), 1e-300))
def density(d, q):
    rj = q.rJnow; sp = np.hypot(d.vr, d.vt); w = np.maximum(12., 5 * q.sig0 / np.sqrt(1 + d.r / q.rhm)) * .8; x = d[(sp < w)]; ring = d.r > 1.05 * rj; ar = np.pi * ((np.radians(min(1.35 * q.ang, 2.6)) * q.D * 1e3) ** 2 - (1.05 * rj) ** 2); dens = (.5 + ((sp > 7) & (sp < 16) & ring).sum()) / ar / (np.pi * (16 ** 2 - 7 ** 2))
    b = np.r_[np.geomspace(1.2 * q.rhm, rj, 13)]; n = np.histogram(x.r, b)[0]; A = np.pi * np.diff(b ** 2); R = np.sqrt(b[1:] * b[:-1]); bg = dens * np.pi * np.interp(R, d.r.sort_values(), np.maximum(12., 5 * q.sig0 / np.sqrt(1 + d.r.sort_values() / q.rhm)) * .8) ** 2 * A
    def nl(p): s, _ = project(nu(p, rg, rj), R); mu = np.exp(p[3]) * s * A + bg + 1e-9; return (mu - n * np.log(mu)).sum() + .5 * ((p[1] - 2.5) / .7) ** 2 + .5 * ((p[2] - 4) / 2) ** 2
    s0 = project(nu([np.log(q.rhm * .6), 3, 4], rg, rj), R)[0]; r = min((minimize(nl, [np.log(q.rhm * a), g, g + 1, np.log(max(n.sum(), 1) / (s0 * A).sum())], method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-3, fatol=1e-3)) for a in (.4, 1.) for g in (2.5, 3.5)), key=lambda z: z.fun); s, sz = project(nu(r.x, rg, rj), R); return r.x, pd.DataFrame(dict(R=R, n=n, mu=np.exp(r.x[3]) * s * A + bg, bg=bg, sz=sz)), dens
def fit(x, k, Vw, fe, sz, q):
    """dispersion (R, T), rotation, field share with the depth term: variance (V_t sz / D)^2 along the bulk motion"""
    vt0 = M.KM * q.D * np.array([q.pmra, q.pmdec]); s, c = np.sin(x.ph.values), np.cos(x.ph.values); dr, dt = (vt0[0] * s + vt0[1] * c) * sz / q.D / 1e3, (vt0[0] * c - vt0[1] * s) * sz / q.D / 1e3; er2, et2 = (k * x.er.values) ** 2 + dr ** 2, (k * x.et.values) ** 2 + dt ** 2; cv = dr * dt; vr, vt = x.vr.values, x.vt.values; lf = -np.log(np.pi * Vw ** 2)
    def nl(p):
        f = np.clip(1 / (1 + np.exp(-p[0])), 1e-7, 1 - 1e-7); a, b = er2 + np.exp(2 * p[1]), et2 + np.exp(2 * p[2]); D = a * b - cv ** 2; u, v = vr, vt - p[3]; lc = -np.log(2 * np.pi) - .5 * np.log(D) - .5 * (b * u * u - 2 * cv * u * v + a * v * v) / D
        return -np.logaddexp(np.log1p(-f) + lc, np.log(f) + lf).sum() + .5 * ((f - fe[0]) / fe[1]) ** 2 + .5 * (p[0] / 12) ** 2 + .5 * ((min(p[1], 0)) / 1.5) ** 2 + .5 * ((min(p[2], 0)) / 1.5) ** 2
    b = min((minimize(nl, [p0, np.log(s0), np.log(s0), 0], method="Nelder-Mead", options=dict(maxiter=3000, xatol=1e-3, fatol=1e-3)) for p0 in (-5, -1) for s0 in (1.2, 4.)), key=lambda r: r.fun)
    # profile the two dispersions on a grid for honest errors
    O = []
    for j in (1, 2):
        L = np.linspace(np.log(.15), np.log(15), 50)
        for it in range(2):
            g = np.array([nl(np.r_[b.x[:j], l, b.x[j + 1:]]) for l in L])
            if it == 0: k_ = L[g < g.min() + 12]; st = L[1] - L[0]; L = np.linspace(k_[0] - st, k_[-1] + st, 50)
        w = np.exp(-(g - g.min()) + L); w /= w.sum(); m = (w * np.exp(L)).sum(); O += [m, np.sqrt((w * (np.exp(L) - m) ** 2).sum())]
    return dict(f=1 / (1 + np.exp(-b.x[0])), sr=O[0], esr=O[1], st=O[2], est=O[3], mt=b.x[3])
def profile(d, q, k, dens, tab, bins=None, depth=True):
    rj = q.rJnow; sp = np.hypot(d.vr, d.vt); b = bins if bins is not None else np.unique(np.r_[np.array([1., 1.5, 2., 3.]) * q.rhm, np.array([.25, .33, .42, .53, .67, .85, 1.0]) * rj]); b = b[np.r_[True, np.diff(b) > .05 * rj]]; R = []
    for lo, hi in zip(b[:-1], b[1:]):
        Vw = max(12., 5 * q.sig0 / np.sqrt(1 + lo / q.rhm)); x = d[d.r.between(lo, hi) & (sp < Vw)]
        if len(x) < 10: continue
        nfe = dens * np.pi * (hi ** 2 - lo ** 2) * np.pi * Vw ** 2; fe = min(nfe / len(x), .95); sz = np.interp(x.r.median(), tab.R, tab.sz) if depth else 0.; z = fit(x, k, Vw, (fe, np.hypot(.3 * fe, 1. / len(x))), sz, q); R.append(dict(r=x.r.median(), n=len(x), nfe=nfe, err=np.median(np.hypot(x.er, x.et)) / 1.414, sz=sz, dep=np.hypot(q.pmra, q.pmdec) * M.KM * sz / 1e3 / 1.414, **z))
    return pd.DataFrame(R)
SPR = float(os.environ.get("SPR", .15)); _m = {}
def mstar(q, pn, s, rt):                                                  # enclosed mass fraction of the stars: tracer shape stretched so that its half-mass radius is s * rhm
    k = (tuple(pn), rt)
    if k not in _m: y = nu(pn, rg, rt) * rg ** 2; c = np.r_[0, np.cumsum(.5 * (y[1:] + y[:-1]) * np.diff(rg))]; c /= c[-1]; _m[k] = (c, np.interp(.5, c, rg))
    c, rh = _m[k]; return np.interp(rg * rh / (s * q.rhm), rg, c)
@njit(cache=True, fastmath=True)
def _jeans(v, g, be, I, R, rmax, l0, dl):
    n = len(v); s2 = np.zeros(n); c = 0.0
    for i in range(n - 2, -1, -1): r0, r1 = np.exp(l0 + i * dl), np.exp(l0 + (i + 1) * dl); c += .5 * (I[i] * v[i] * g[i] + I[i + 1] * v[i + 1] * g[i + 1]) * (r1 - r0); s2[i] = c / I[i]
    a = np.zeros(len(R)); b = np.zeros(len(R)); m = 90
    for k in range(len(R)):
        N = 0.0; q = 0.0
        for h in range(m):
            u = (h + .5) / m; z = u * u * rmax; w = 2 * u; r2 = R[k] ** 2 + z * z; x = (.5 * np.log(r2) - l0) / dl; i = int(x)
            if i >= n - 1: break
            f = x - i; V = s2[i] * (1 - f) + s2[i + 1] * f; B = be[i] * (1 - f) + be[i + 1] * f; N += w * (v[i] * (1 - f) + v[i + 1] * f); q = R[k] ** 2 / r2; a[k] += w * V * (1 - B + B * q); b[k] += w * V * (1 - B)
        a[k] /= N; b[k] /= N
    return a, b
_c = {}
def jeans(pn, rt, Menc, b0, ra, R, mond=None):
    """projected second moments along R and T. beta(r) = b0 r^2/(r^2+ra^2). mond = external field [km2/s2/pc] applies the quasi-linear boost."""
    key = (tuple(pn), rt); v = _c.get(key)
    if v is None: v = _c[key] = nu(pn, rg, rt) + 1e-30
    g = G * Menc / rg ** 2
    if mond is not None: a0 = 3.7; gt = np.sqrt(g ** 2 + mond ** 2); g = g * (.5 + np.sqrt(.25 + a0 / gt))
    be = b0 * rg ** 2 / (rg ** 2 + ra ** 2); I = (rg ** 2 + ra ** 2) ** b0; return _jeans(v, g, be, I, R, 1.6 * rt, LG[0], LG[1] - LG[0])
def run(n, gmax=18., k=1.15, verbose=True, data=None, depth=True, steps=2500):
    d, q = data if data is not None else M.load(n, gmax); pn, tab, dens = density(d, q); p = profile(d, q, k, dens, tab, depth=depth); rt = q.rJnow; R = p.r.values
    if verbose: print(n, "density", np.round(pn, 2)); print(tab.round(2).to_string(index=False)); print(p.round(2).to_string(index=False), flush=True)
    m2r, m2t = p.sr ** 2, p.st ** 2 + p.mt ** 2; er, et = 2 * p.sr * np.hypot(p.esr, .02 * p.sr), np.hypot(2 * p.st * np.hypot(p.est, .02 * p.st), 2 * p.mt * p.est); O = {}
    def model(th, kind):
        lm, s, b0, lra = th[:4]; Me = np.exp(lm) * mstar(q, pn, np.exp(s), rt); 
        if kind == "dark": Me = Me + np.exp(th[4]) * (np.minimum(rg, rt) / 50.) ** 2
        if kind == "darkfree": Me = Me + th[4] * (np.minimum(rg, rt) / 50.) ** 2
        return jeans(pn, rt, Me, b0, np.exp(lra), R, mond=229 ** 2 / (q.Rgc * 1e3) if kind == "mond" else None)
    def lp(th, kind):
        if abs(th[2]) > .9 or not 0 < th[3] < 5 or abs(th[0] - np.log(q.M)) > 2: return -np.inf
        if kind == "dark" and not np.log(10) < th[4] < np.log(1e7): return -np.inf
        a, b = model(th, kind)
        if not np.all(a > 0) or not np.all(b > 0): return -np.inf
        return -.5 * (((a - m2r) / er) ** 2 + ((b - m2t) / et) ** 2).sum() - .5 * (th[1] / SPR) ** 2 - .5 * ((th[3] - np.log(3 * q.rhm)) / .7) ** 2
    x0 = [np.log(q.M), 0, .1, np.log(3 * q.rhm)]
    for kind in ("stars", "darkfree", "mond"):
        x = x0 + ([0.] if kind == "darkfree" else []); r = minimize(lambda t: -lp(t, kind) if np.isfinite(lp(t, kind)) else 1e9, x, method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-3, fatol=1e-3, initial_simplex=np.vstack([x] + [np.array(x) + np.eye(len(x))[i] * ([.2, .1, .2, .3, 2e4][i]) for i in range(len(x))]))); nd = len(x)
        e = emcee.EnsembleSampler(24, nd, lp, args=(kind,)); p0 = r.x + np.random.default_rng(1).normal(size=(24, nd)) * np.array([.05, .05, .05, .1, 5e3][:nd]); e.run_mcmc(p0, steps); c = e.get_chain(discard=steps // 3, flat=True); O[kind] = dict(chi2=2 * r.fun, M=np.exp(np.percentile(c[:, 0], [16, 50, 84])).tolist(), beta=np.percentile(c[:, 2], [16, 50, 84]).tolist())
        if kind == "darkfree": O[kind]["Md50"] = np.percentile(c[:, 4], [2.5, 16, 50, 84, 95, 97.5]).tolist(); O["ratio"] = np.percentile(c[:, 4] / np.exp(c[:, 0]), [2.5, 50, 97.5]).tolist()
    O["Mcat"] = q.M; O["ndata"] = 2 * len(p)
    if verbose: print(json.dumps({a: (b if not isinstance(b, dict) else {x: np.round(y, 2).tolist() for x, y in b.items()}) for a, b in O.items()}, indent=0), flush=True)
    return O, p, tab, pn
if __name__ == "__main__":
    for n in sys.argv[1].split(","): run(n, float(sys.argv[2]), float(sys.argv[3]))
