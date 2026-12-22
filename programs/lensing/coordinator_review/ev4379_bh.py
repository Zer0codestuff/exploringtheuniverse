"""Is lens 4379409552792501376 heavier than a neutron star? Coordinator check with my own model (ev4379.py) and errors taken from the data itself.
Positions and G are averaged per visit, one constant extra error per kind is set so that the best fit has reduced chi2 = 1 at visit level. Then: chi2 profile against mass, positions and light separately, a free extra polynomial in G, and mock events of a 1.5 and 2.0 solar mass lens with resampled visit residuals."""
import sys, numpy as np
exec(open('programs/lensing/coordinator_review/ev4379.py').read().split("Lo = starts")[0])
# visit averages of G; positions keep transits (angles differ) but share the visit error
vg = np.cumsum(np.r_[0, np.diff(tg) > .01]); ug = np.unique(vg); st = lambda f: np.array([f(vg == k) for k in ug])
TG = st(lambda m: tg[m].mean()); W_ = np.hypot(g.e.values, .0015) ** -2; GM = st(lambda m: np.average(mg[m], weights=W_[m])); GE0 = st(lambda m: W_[m].sum() ** -.5); PG = P(TG); uv = np.unique(vis); S0 = np.hypot(a.s.values, .02)
def pos(z, w_, sg, full=False):  # z = A(2) B(2) piE; visit offsets with prior sg[1] are marginalised through the covariance
    x, y = path(z, t, (pe, pn)); M = np.column_stack([X5, (sn * x + cs * y) / (x * x + y * y + 2)]); L = LI[0] ; Mw = L @ M; ww = L @ w_; c = np.linalg.lstsq(Mw, ww, rcond=None)[0]; r = ww - Mw @ c; return (r, c, M @ c) if full else r
LI = [None]
def setcov(k): LI[0] = np.linalg.inv(np.linalg.cholesky(np.diag((k[0] * S0) ** 2) + k[1] ** 2 * np.equal.outer(vis, vis)))
def lig(z, m_, e_, poly=0, full=False):
    dm = -2.5 * np.log10(A(*path(z, TG, PG))); X = np.column_stack([TG ** i for i in range(poly + 1)]) / e_[:, None]; r = (m_ - dm) / e_; c = np.linalg.lstsq(X, r, rcond=None)[0]; r = r - X @ c; return (r, dm + (X @ c) * e_) if full else r
z0 = q.copy(); setcov((1., .0)); e_ = np.hypot(GE0, .0015)
fit = lambda f, z: min((least_squares(f, z * np.r_[1, 1, 1, 1, h], x_scale=np.r_[.05, .05, .3, .3, .03], max_nfev=400) for h in (.3, 1., 3.)), key=lambda r: r.cost)
for it in range(4):
    b = fit(lambda z: np.r_[pos(z, w, None), lig(z, GM, e_)], z0); z0 = b.x; r1 = pos(z0, w, None); r2 = lig(z0, GM, e_); n1 = (r1 ** 2).sum() / (len(t) - 6 - 3); n2 = (r2 ** 2).sum() / (len(TG) - 1 - 3)
    if it == 0: k1 = 1.
    k1 *= n1 ** .5; setcov((k1, 0.)); e_ = e_ * n2 ** .5
rr = (w - pos(z0, w, None, True)[2]) ; same = [np.prod(rr[vis == k][:2]) for k in uv if (vis == k).sum() > 1]; print('position errors x %.2f (floor .02), transit scatter %.3f mas; product of residuals within a visit / variance %.2f +- %.2f; G error per visit %.2f mmag' % (k1, rr.std(), np.mean(same) / rr.var(), 1 / len(same) ** .5, 1e3 * np.median(e_)))
def thE(z): return pos(z, w, None, True)[1][5]
def prof(w_, m_, poly=0, only=None, Ms=(1., 1.2, 1.4, 1.7, 2., 2.3, 3., 5., 8., 20.), z=None):
    z = z0 if z is None else z; F = lambda y: np.r_[pos(y, w_, None) if only != 'light' else np.zeros(1), lig(y, m_, e_, poly) if only != 'pos' else np.zeros(1)]; B = fit(F, z); out = [2 * B.cost]; y = z.copy()
    for M in sorted(Ms, reverse=True):
        def G(v): y_ = np.r_[v[:4], v[4] / (8.144 * M)]; return np.r_[F(y_), (pos(y_, w_, None, True)[1][5] - v[4]) / .001 if only != 'light' else (v[4] - 2.91) / .08]
        R_ = min((least_squares(G, np.r_[y[:4], h], x_scale=np.r_[.05, .05, .3, .3, .1], max_nfev=300) for h in (2.8, 3.0)), key=lambda r: r.cost); y = np.r_[R_.x[:4], R_.x[4] / (8.144 * M)]; out.append(2 * R_.cost)
    return B.x, out[0], dict(zip(sorted(Ms, reverse=True), np.array(out[1:]) - out[0]))
f_ = lambda d: '  '.join('%.1f:%.1f' % kv for kv in sorted(d.items()))
bx, c0_, d0 = prof(w, GM); print('best piE %.3f thE %.2f M %.1f chi2 %.1f (%d transits + %d visits of G)' % (bx[4], thE(bx), thE(bx) / 8.144 / bx[4] if bx[4] > 0 else np.inf, c0_, len(t), len(TG))); print('chi2 loss by mass, all      ', f_(d0))
for lab, kw in (('positions only', dict(only='pos')), ('light only (thE 2.91)', dict(only='light')), ('with parabola in G', dict(poly=2)), ('with cubic in G', dict(poly=3))): print('chi2 loss by mass,', lab, f_(prof(w, GM, **kw)[2]))
L = {M: np.exp(-.5 * v) for M, v in d0.items()}
# posterior on a grid of piE by profile likelihood, two priors
gM = np.r_[np.linspace(1, 3, 11), 4, 5, 7, 10, 15, 25, 50]; gp = 2.91 / 8.144 / gM; dd = prof(w, GM, Ms=gM)[2]; lk = np.array([np.exp(-.5 * dd[M]) for M in gM]); o = np.argsort(gp); pg = np.linspace(0, gp.max(), 3000); lg = np.interp(pg, gp[o], lk[o])
for lab, pr in (('flat scalar', 1.), ('flat vector', pg)): c = np.cumsum(lg * pr); c = c / c[-1]; m_of = 2.91 / 8.144 / np.maximum(pg, 1e-6); print(lab, 'M median %.1f, 68%% %.1f to %.1f, 95%% above %.2f; P(M<1.4) %.4f P(M<2.3) %.3f P(M<3) %.3f' % (*[2.91 / 8.144 / np.interp(v, c, pg) for v in (.5, .84, .16, .975)], *[1 - np.interp(2.91 / 8.144 / v, pg, c) for v in (1.4, 2.3, 3)]))
# mocks: truth = best fit at mass M, residuals resampled by visit
rng = np.random.default_rng(5); rp = w - pos(bx, w, None, True)[2]; rl, ml = lig(bx, GM, e_, 0, True); rG = rl * e_
for M in (1.5, 2.0, 2.3):
    def G(v): y_ = np.r_[v[:4], v[4] / (8.144 * M)]; return np.r_[pos(y_, w, None), lig(y_, GM, e_), (thE(y_) - v[4]) / .001]
    v = least_squares(G, np.r_[bx[:4], 2.95], x_scale=np.r_[.05, .05, .3, .3, .1], max_nfev=400).x; y = np.r_[v[:4], v[4] / (8.144 * M)]; mw = pos(y, w, None, True)[2]; mG = lig(y, GM, e_, 0, True)[1]; n = 0; N = 120; bp = []
    for i in range(N):
        sig = np.concatenate([np.full((vis == k).sum(), rng.choice([-1, 1])) for k in uv]); w2 = mw + 1.07 * rng.permutation(rp) * sig; G2 = mG + 1.03 * rng.choice(rG, len(rG)) * rng.choice([-1, 1], len(rG))
        F = lambda z: np.r_[pos(z, w2, None), lig(z, G2, e_)]; B = min((least_squares(F, np.r_[y[:4], p], x_scale=np.r_[.05, .05, .3, .3, .03], max_nfev=200) for p in (y[4], .05)), key=lambda r: r.cost); bp.append(B.x[4])
    bp = np.array(bp); print('mock lens of %.1f Msun (piE %.3f): fitted piE %.3f +- %.3f; as small as the real one (%.3f): %d of %d' % (M, y[4], np.median(bp), bp.std(), bx[4], (bp <= bx[4]).sum(), N))
