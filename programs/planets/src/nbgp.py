"""Timing data alone: maximum likelihood with correlated spot noise, with and without the companion; then the same on simulated spot-noise-only data (false alarm rate). usage: nbgp.py nsim"""
import sys; NSIM = int(sys.argv[1]); sys.argv = [sys.argv[0], 'timing', '1', '1']; sys.path.insert(0, 'programs/planets/src'); import nbmcmc as Q; from nbmcmc import *; from scipy.optimize import minimize
n1 = np.round((tp - T0) / P0); n2 = np.round((ts - ts[50]) / P0); X1 = np.column_stack([np.ones(len(tp)), n1 - n1.mean()]); X2 = np.column_stack([np.ones(len(ts)), n2 - n2.mean()])
def ll(rp, rs, h, C=None):
    """gaussian-process likelihood of both series; linear ephemeris (own phase and period) and optional extra columns fitted by generalised least squares"""
    tau = 10 ** h[2]; t = 0
    for r, e, s, D, X in ((rp, e0p, h[0], Dp, X1), (rs, e0s, h[1], Ds, X2)):
        K = (10 ** s / 86400) ** 2 * np.exp(-D / tau); K[np.diag_indices(len(r))] += e ** 2 + (5 / 86400) ** 2; L = np.linalg.cholesky(K); z, Z = np.linalg.solve(L, r), np.linalg.solve(L, X); z = z - Z @ np.linalg.lstsq(Z, z, rcond=None)[0]; t += -.5 * z @ z - np.log(np.diag(L)).sum()
    return t
def noise(rp, rs, h0=(1.5, 1.6, 1.3)):
    f = lambda h: -ll(rp, rs, h) if np.all(np.abs(np.array(h) - [1.2, 1.2, 1.4]) < [1.3, 1.3, 1.3]) else 1e9; b = min((minimize(f, h, method='Nelder-Mead', options=dict(maxiter=300, xatol=.01, fatol=.05)) for h in (h0, (1.2, 1.3, 2.2))), key=lambda r: r.fun); return -b.fun, b.x
S0 = [x[1] for x in json.load(open('programs/planets/out/nbfit.json'))]
def comp(rp, rs, h, starts, rounds=2):
    """best companion signal on top: model times are added to the observed residuals"""
    best = (-np.inf, None, h)
    for q0 in starts:
        q = np.array(q0[:9]); hh = h
        for _ in range(rounds):
            Lp = []
            for e, s, D in ((e0p, hh[0], Dp), (e0s, hh[1], Ds)): K = (10 ** s / 86400) ** 2 * np.exp(-D / 10 ** hh[2]); K[np.diag_indices(len(e))] += e ** 2 + (5 / 86400) ** 2; Lp.append(np.linalg.inv(np.linalg.cholesky(K)))
            Z = [L @ X for L, X in zip(Lp, (X1, X2))]; Qq = [np.linalg.qr(z)[0] for z in Z]
            def g(p):
                if not (0 < p[0] < 1 and np.hypot(p[2], p[3]) < .9 and 100 < p[1] < 6000 and np.hypot(p[5], p[6]) < .5): return np.full(len(tp) + len(ts), 30.)
                x, y = sig(p); o = []
                for r, m, L, u in ((rp, x, Lp[0], Qq[0]), (rs, y, Lp[1], Qq[1])): z = L @ (r - m); o.append(z - u @ (u.T @ z))
                return np.concatenate(o)
            f = least_squares(g, q, x_scale=[.01, 20, .1, .1, 40, .001, .02, 1, 1], max_nfev=40); q = f.x; x, y = sig(q); l, hh = noise(rp - x, rs - y, hh)
        if l > best[0]: best = (l, q, hh)
    return best
def sig(p):
    """companion-induced shifts [d] of every eclipse relative to the same binary without the companion (sign: positive = late)"""
    b = [*p[:7], P0 + p[7] / 1e5, T0 + p[8] / 1e3]; x1, y1 = model(b, M1, M2, tp, ts); b0 = list(b); b0[0] = 1e-9; x0, y0 = model(b0, M1, M2, tp, ts); return x1 - x0, y1 - y0
rp0, rs0 = tp - (X1 @ np.linalg.lstsq(X1, tp, rcond=None)[0]), ts - (X2 @ np.linalg.lstsq(X2, ts, rcond=None)[0])
def rstart(rng, n): return [[.02, np.exp(rng.uniform(np.log(300), np.log(2500))), *(rng.uniform(.1, .7) * np.array([np.cos(w := rng.uniform(0, 6.28)), np.sin(w)])), TREF + rng.uniform(0, 1000), -.043, .15, 0, 0] for _ in range(n)]
def simu(k):
    rng = np.random.default_rng(k); l, h = NO; o = []
    for e, s, D in ((e0p, h[0], Dp), (e0s, h[1], Ds)): K = (10 ** s / 86400) ** 2 * np.exp(-D / 10 ** h[2]); K[np.diag_indices(len(e))] += e ** 2 + (5 / 86400) ** 2; o.append(np.linalg.cholesky(K) @ rng.normal(size=len(e)))
    l0, h0 = noise(*o); l1 = comp(*o, h0, rstart(rng, 8), 1)[0]; return l1 - l0
NO = noise(rp0, rs0)
if __name__ == '__main__':
    print('no companion lnL %.1f log10(sigma pri, sec [s], tau [d])' % NO[0], NO[1].round(2), flush=True); rng = np.random.default_rng(7); A = comp(rp0, rs0, NO[1], S0[:6] + rstart(rng, 6)); print('companion lnL %.1f, gain %.1f' % (A[0], A[0] - NO[0]), 'm %.1f P %.0f e %.2f' % (A[1][0] * 1047.6, A[1][1], np.hypot(A[1][2], A[1][3])), A[2].round(2), flush=True)
    with Pool(2) as p: G = np.array(p.map(simu, range(NSIM)))
    print('spot noise only: gain median %.1f 95%% %.1f max %.1f; n >= real %d of %d' % (np.median(G), np.percentile(G, 95), G.max(), (G >= A[0] - NO[0]).sum(), NSIM))
