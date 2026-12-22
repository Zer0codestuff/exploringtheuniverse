"""Re-derives the headline numbers from the tables in data/ (numpy, scipy, dynesty; about 5 minutes on 4 cores). Own code, independent of the search pipeline.
astrometry.csv   Gaia DR4 epoch astrometry of 6054502667204629760, one row per transit: along-scan position w [mas], scan angle, along-scan parallax factor, parallax factors east and north of Gaia; t in Julian years from J2017.5 TCB
gaia_g.csv       Gaia G per transit
window_variance.csv  excess along-scan variance [mas^2] of the raw Gaia windows (EPOCH_IMAGE) per visit, for the target and 107 matched reference stars, after subtraction of the mean of the other stars in the same visit"""
import os
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np, pandas as pd, multiprocessing as mp
from scipy.optimize import least_squares
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"); a = pd.read_csv(H + "/astrometry.csv").sort_values("t").reset_index(drop=True); g = pd.read_csv(H + "/gaia_g.csv")
k = np.zeros(len(a), int); f = 0
for i in range(1, len(a)):
    d = (a.scan_angle[i] - a.scan_angle[f] + np.pi) % (2 * np.pi) - np.pi; k[i] = k[i - 1] + (a.t[i] - a.t[i - 1] > .004 or abs(d) > .07); f = i if k[i] != k[i - 1] else f
W = 1 / a.sigma.values ** 2; sW = np.bincount(k, W); mg = lambda y: np.bincount(k, W * y) / sW; th = np.arctan2(mg(np.sin(a.scan_angle)), mg(np.cos(a.scan_angle)))
t, S, C, w, s, F, E, N = mg(a.t), np.sin(th), np.cos(th), mg(a.w), 1 / np.sqrt(sW), mg(a.parallax_factor), mg(a.pE), mg(a.pN); G = 1e3 * (g.mag.median() - g.mag.values); eg = 1e3 * g.err.values
X5 = np.array([S, C, F, t * S, t * C]).T
def u(q, t, E, N): x = (t - q[0]) / np.exp(q[1]); p = np.hypot(q[3], q[4]); h = np.arctan2(q[3], q[4]); s_, c_ = np.sin(h), np.cos(h); return x * s_ + q[2] * c_ - p * E, x * c_ - q[2] * s_ - p * N      # source minus lens, in Einstein radii; (q3, q4) = parallax vector
def light(q): x, y = u(q, g.t.values, g.pE.values, g.pN.values); z = x * x + y * y; return 2500 * np.log10((z + 2) / np.sqrt(z * (z + 4)))
def shift(q): x, y = u(q, t, E, N); return (S * x + C * y) / (x * x + y * y + 2)
def lin(cols, sel): X = np.column_stack([X5] + cols)[sel] / s[sel, None]; b = np.linalg.lstsq(X, w[sel] / s[sel], rcond=None)[0]; return w[sel] / s[sel] - X @ b, b, X
def rphot(q, amp=1.): y = G - amp * light(q); return (y - y.mean()) / eg
ALL = np.ones(len(t), bool)
def fit(use, sel=ALL, starts=None):
    """use: 'a' astrometry only, 'ap' both. theta_E and the five astrometric terms are linear."""
    def fun(q):
        r, b, _ = lin([shift(q)], sel)
        if b[-1] < 0: r = lin([], sel)[0]                                                               # theta_E must be positive
        return np.concatenate([r] + ([rphot(q)] if "p" in use else []))
    best = None
    for q0 in starts if starts is not None else [[a_, np.log(b), s_ * c_, p * np.sin(h), p * np.cos(h)] for a_ in np.arange(-2.7, 2.5, .13) for b in (.05, .15) for s_, c_ in ((1, 2.5), (-1, 2.5)) for p in (.1,) for h in (0, 2.1, 4.2)]:
        kw = dict(x_scale=[.02, .1, .1, .1, .1], bounds=([-3.2, np.log(.01), -6, -1, -1], [2.8, np.log(3), 6, 1, 1]), max_nfev=80)
        if lin([shift(np.array(q0))], sel)[1][-1] < 0: q0 = np.array(q0) * np.array([1, 1, 1, -1, -1])
        try: r = least_squares(fun, q0, **kw)
        except np.linalg.LinAlgError: continue
        if lin([shift(r.x)], sel)[1][-1] > 0 and (best is None or r.cost < best.cost): best = r
    return best
def member(u0):
    """Best astrometry-only lens at a fixed impact parameter: chi2, t0, tE [d], theta_E, forecast peak [mmag], light-curve chi2 of that forecast with no free amplitude."""
    best = None
    for sg in (1, -1):
        for t0 in (-.55, -.45):
            for te in (.04, .1, .2):
                for h in (0., 1.57, 3.14, 4.71):
                    full = lambda x: np.array([x[0], x[1], sg * u0, x[2], x[3]]); q0 = np.array([t0, np.log(te), .05 * np.sin(h), .05 * np.cos(h)])
                    if lin([shift(full(q0))], ALL)[1][-1] < 0: q0[2:] *= -1
                    def fun(x): r, b, _ = lin([shift(full(x))], ALL); return r if b[-1] > 0 else lin([], ALL)[0]
                    r = least_squares(fun, q0, x_scale=[.02, .1, .1, .1], bounds=([-3, np.log(.005), -1, -1], [2.6, np.log(3), 1, 1]), max_nfev=40)
                    if best is None or r.cost < best[0]: best = (r.cost, full(r.x))
    q = best[1]; return 2 * best[0], 2017.5 + q[0], np.exp(q[1]) * 365.25, lin([shift(q)], ALL)[1][-1], 2500 * np.log10((u0 ** 2 + 2) / u0 / np.sqrt(u0 ** 2 + 4)), (rphot(q) ** 2).sum()
def kepler(P, e, tau): M = 2 * np.pi * (t - tau) / P; M -= 2 * np.pi * np.round(M / 2 / np.pi); x = M + e * np.sin(M); [x := x - (x - e * np.sin(x) - M) / (1 - e * np.cos(x)) for _ in range(60)]; A, B = np.cos(x) - e, np.sqrt(1 - e * e) * np.sin(x); return [A * S, A * C, B * S, B * C]
def orbit(P):
    best = 1e9
    for e in (.1, .5, .85):
        for h in range(8):
            r = least_squares(lambda q: lin(kepler(np.exp(q[0]), q[1], q[2]), ALL)[0], [np.log(P), e, (h + .5) / 8 * min(P, 6.) + (0 if P < 6 else -3)], bounds=([np.log(.03), 0, -30], [np.log(40), .98, 30]), max_nfev=40); best = min(best, 2 * r.cost)
    return best
MM = np.array([.102, .162, .23, .37, .44, .50, .57, .70, .88, 1.0, 1.33, 1.61, 1.88]); MG = np.array([14.26, 12.45, 11.21, 10.05, 9.29, 8.82, 8.16, 6.83, 5.55, 4.64, 3.26, 2.51, 1.98])                       # Pecaut & Mamajek table
if __name__ == "__main__":
    c0 = (lin([], ALL)[0] ** 2).sum(); A = fit("a"); J = fit("ap", starts=[A.x] + [[A.x[0] + h, np.log(.1), z, p, 0.] for h in (0, .05) for z in (3, -3) for p in (.1, -.1)]); q = J.x; r, b, X = lin([shift(q)], ALL); e = np.sqrt(np.linalg.inv(X.T @ X)[-1, -1])
    print(f"{len(a)} transits, {len(t)} visits. Astrometric chi2: no lens {c0:.1f}, lens (joint fit) {(r ** 2).sum():.1f}; theta_E {b[-1]:.2f} +- {e:.2f} mas; t0 {2017.5 + q[0]:.3f}, tE {np.exp(q[1]) * 365.25:.0f} d, |u0| {abs(q[2]):.2f}")
    print(f"Astrometry ALONE: chi2 {2 * A.cost:.1f} at t0 {2017.5 + A.x[0]:.3f}, but the impact parameter is free along a flat valley (flat light curve: chi2 {(rphot(q, 0) ** 2).sum():.0f}, {len(G)} points):")
    UU = [1., 1.5, 2., 2.5, 3., 3.2, 3.5, 4., 5., 6.]
    with mp.get_context("spawn").Pool(4) as p: K = p.map(member, UU)
    for u_, m in zip(UU, K): print("   |u0| %.1f  chi2 %.1f  t0 %.3f  tE %.0f d  theta_E %.2f  forecast peak %5.1f mmag  light-curve chi2 %.0f" % (u_, *m))
    def pac(x): z = ((g.t.values - x[0]) / np.exp(x[1])) ** 2 + x[2] ** 2; return (G - x[3] - 2500 * np.log10((z + 2) / np.sqrt(z * (z + 4)))) / eg
    r_ = least_squares(pac, [-.4, np.log(.12), 2.5, 0.]); cv = np.sqrt(np.diag(np.linalg.inv(r_.jac.T @ r_.jac))); print(f"Light curve ALONE: t0 {2017.5 + r_.x[0]:.3f} +- {cv[0]:.3f}, tE {np.exp(r_.x[1]) * 365.25:.0f} +- {np.exp(r_.x[1]) * 365.25 * cv[1]:.0f} d, |u0| {abs(r_.x[2]):.2f} +- {cv[2]:.2f}, chi2 {2 * r_.cost:.0f}")
    D = light(q); y = G - G.mean(); X = np.column_stack([X5, np.interp(t, g.t[np.argsort(g.t.values)], D[np.argsort(g.t.values)]) * S, np.interp(t, g.t[np.argsort(g.t.values)], D[np.argsort(g.t.values)]) * C]) / s[:, None]; z = w / s - X @ np.linalg.lstsq(X, w / s, rcond=None)[0]; print(f"Brightening neighbour (shift proportional to the brightening, free offset): chi2 {(z ** 2).sum():.1f}")
    L = []
    for i in range(len(t)): sel = ALL.copy(); sel[i] = False; o = fit("ap", sel, [q]); rr, bb, _ = lin([shift(o.x)], sel); L.append(((lin([], sel)[0] ** 2).sum() - (rr ** 2).sum(), bb[-1], t[i]))
    L = np.array(L); i = L[:, 0].argmin(); print(f"One visit left out: gain in chi2 between {L[i, 0]:.1f} (visit {2017.5 + L[i, 2]:.2f}) and {L[:, 0].max():.1f}; theta_E {L[:, 1].min():.2f} to {L[:, 1].max():.2f}")
    with mp.get_context("spawn").Pool(4) as p: O = p.map(orbit, np.geomspace(.04, 20, 140))
    print(f"Best Kepler orbit with any period from 11 d: chi2 {min(O):.1f} with 7 more parameters (lens: 1 free amplitude on the light-curve shape, {(r ** 2).sum():.1f})")
    import dynesty
    lo = np.array([q[0] - .3, q[1] - 1, -5, -1, -1]); hi = np.array([q[0] + .3, q[1] + 1, 5, 1, 1])
    def ll(x): z, b_, X = lin([shift(x)], ALL); iv = np.linalg.inv(X.T @ X)[-1, -1]; return -.5 * ((z ** 2).sum() + (rphot(x) ** 2).sum()) + .5 * np.log(iv) - (0 if b_[-1] > 0 else 50), np.array([b_[-1], np.sqrt(iv)])
    n = dynesty.NestedSampler(ll, lambda x: lo + x * (hi - lo), 5, nlive=600, sample="rwalk", walks=40, blob=True, rstate=np.random.default_rng(1)); n.run_nested(dlogz=.2, print_progress=False); R = n.results; pr = np.exp(R.logwt - R.logz[-1]); rg = np.random.default_rng(2); i = rg.choice(len(pr), 6000, p=pr / pr.sum()); Q = R.samples[i]; T = np.abs(R.blob[i, 0] + R.blob[i, 1] * rg.normal(size=6000)); pi = np.hypot(Q[:, 3], Q[:, 4]); M = T / 8.144 / pi; ps = lin([shift(q)], ALL)[1][2]; pl = T * pi + ps; mu = T / np.exp(Q[:, 1])
    qq = lambda x: "%.2f (%.2f to %.2f)" % tuple(np.quantile(x, [.5, .16, .84])); print("Posterior: theta_E", qq(T), " parallax piE", qq(pi), " M", qq(M), f" 1% lower {np.quantile(M, .01):.2f}  P(M>3) {np.mean(M > 3):.2f}; relative motion", qq(mu), "mas/yr; lens distance pc", "%.0f (%.0f to %.0f)" % tuple(np.quantile(1000 / pl, [.5, .16, .84])))
    V = pd.read_csv(H + "/window_variance.csv"); ang = np.arctan2(Q[:, 3], Q[:, 4]); vE, vN = mu * np.sin(ang), mu * np.cos(ang)
    def flux(x, m, t0): X = np.column_stack([((x.t - t0) * (m[0] * np.sin(x.scan_angle) + m[1] * np.cos(x.scan_angle))) ** 2, np.ones(len(x)), np.sin(2 * x.scan_angle), np.cos(2 * x.scan_angle)]); y = x.excess_variance.values; o = np.ones(len(y), bool); [o := np.abs(y - X @ np.linalg.lstsq(X[o], y[o], rcond=None)[0]) < 4 * 1.4826 * np.median(np.abs(y - X @ np.linalg.lstsq(X[o], y[o], rcond=None)[0])) for _ in range(3)]; b_ = np.linalg.lstsq(X[o], y[o], rcond=None)[0]; return b_[0] / .84, X[o], y[o], b_
    m0 = np.array([np.median(vE), np.median(vN)]); ft, X, y, b_ = flux(V[V.target == 1], m0, q[0]); fr = np.array([flux(x, m0, q[0])[0] for _, x in V[V.target == 0].groupby("source_id") if len(x) > 30]); print(f"Lens light: flux fraction {ft:.4f}; the same fit on {len(fr)} reference stars: median {np.median(fr):.4f}, 68% scatter {(np.quantile(fr, .84) - np.quantile(fr, .16)) / 2:.4f}")
    x = V[V.target == 1]; x = x[np.isin(x.excess_variance, y)]; B = np.linalg.qr(np.column_stack([np.ones(len(x)), np.sin(2 * x.scan_angle), np.cos(2 * x.scan_angle)]))[0]; P = lambda z: z - (z @ B) @ B.T; r0 = P(x.excess_variance.values); sg = r0.std(ddof=3); D2 = ((x.t.values - Q[:, :1]) * (vE[:, None] * np.sin(x.scan_angle.values) + vN[:, None] * np.cos(x.scan_angle.values))) ** 2
    def lr(f_): Z = P(D2 * (f_ * (1 - f_) * .84)[:, None]); return np.exp((Z @ r0 - .5 * (Z * Z).sum(1)) / sg ** 2)
    ff = np.linspace(0, .06, 301); p_ = np.array([lr(np.full(6000, v)).mean() for v in ff]); lim = ff[np.searchsorted(np.cumsum(p_) / p_.sum(), .95)]; print(f"  over the whole posterior: flux fraction < {lim:.4f} (95%), so the lens is fainter than G = {14.98 - 2.5 * np.log10(lim):.1f}")
    gl = np.interp(np.log(M), np.log(MM), MG) + .57 - 5 * np.log10(pl / 100); f_ = 10 ** (-.4 * (gl - 14.98)); f_ = np.minimum(f_ / (1 + f_), .5); print(f"  evidence for a main-sequence lens relative to a dark one of the same mass: {lr(f_).mean():.1e}")

    import runpy; runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_decam.py"), run_name="__main__")
