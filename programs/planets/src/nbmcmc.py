"""Posterior of the TIC 140659978 companion. mode joint | timing | (astrometry alone: astpost.py). Correlated spot noise per eclipse type (exponential kernel), total stellar mass free with a prior.
usage: nbmcmc.py mode steps nproc -> out/nbmcmc_<mode>.npz"""
import sys; mode, NS, NPR = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); sys.argv = sys.argv[:1]; sys.path.insert(0, 'programs/planets/src'); import nbjoint as J; from nbjoint import *; import emcee
QM = .85; MM, SM = 1.70, .15; e0p, e0s = a.e.values / 86400, b.e.values / 86400; Dp, Ds = np.abs(tp[:, None] - tp), np.abs(ts[:, None] - ts)
def gp(r, e, s, D, tau):
    K = s * s * np.exp(-D / tau); K[np.diag_indices(len(r))] += e ** 2 + (5 / 86400) ** 2; L = np.linalg.cholesky(K); z = np.linalg.solve(L, r); return -.5 * z @ z - np.log(np.diag(L)).sum()
def lp(q):
    m, P, ec, es, tq, ec1, es1, dP, dT, i3, dO, Om, Mt, l1, l2, lt = q; e = np.hypot(ec, es)
    if not (0 < m < 2 and 300 < P < 3000 and e < .92 and abs(tq - TREF) < 1500 and 0 < i3 < 180 and abs(dO) < 1.8 and np.hypot(ec1, es1) < .6 and .8 < Mt < 2.6 and -1 < l1 < 2.5 and -1 < l2 < 2.5 and 0 < lt < 2.7): return -np.inf
    J.MT = Mt; N.M1 = Mt / (1 + QM); N.M2 = Mt - Mt / (1 + QM); p = -np.log(m) - np.log(P) - np.log(max(e, .01)) + np.log(np.sin(np.radians(i3))) - .5 * ((Mt - MM) / SM) ** 2
    try: x, y = model([m, P, ec, es, tq, ec1, es1, P0 + dP / 1e5, T0 + dT / 1e3], N.M1, N.M2, tp, ts, i3 if mode == 'joint' else 90., dO * 100 if mode == 'joint' else 0.); tau = 10 ** lt; p += gp(x, e0p, 10 ** l1 / 86400, Dp, tau) + gp(y, e0s, 10 ** l2 / 86400, Ds, tau)
    except Exception: return -np.inf
    if mode == 'joint': r = ast(q, i3, Om); p -= .5 * r @ r
    return p if np.isfinite(p) else -np.inf
if __name__ == '__main__':
    S0 = json.load(open('programs/planets/out/nbjoint.json')) if mode == 'joint' else [(x[0], x[1] + [90., 0., 1.]) for x in json.load(open('programs/planets/out/nbfit.json'))]; rng = np.random.default_rng(5); W = []
    for k in range(64): q = np.array(S0[k % 12][1]); q[11] %= 2 * np.pi; W.append(np.r_[q * (1 + 1e-3 * rng.normal(size=12)) + 1e-4 * rng.normal(size=12), rng.normal(1.7, .1), rng.normal(1.4, .1), rng.normal(1.5, .1), rng.uniform(.8, 1.6)])
    W = np.array(W)
    with Pool(NPR) as p:
        s = emcee.EnsembleSampler(64, 16, lp, pool=p, moves=[(emcee.moves.DEMove(), .6), (emcee.moves.DESnookerMove(), .1), (emcee.moves.StretchMove(), .3)])
        for i, st in enumerate(s.sample(W, iterations=NS)):
            if i % 500 == 499: print(i, st.log_prob.max().round(1), np.median(st.log_prob).round(1), 'm3 med %.1f' % (np.median(st.coords[:, 0]) * 1047.6), flush=True); np.savez(f'programs/planets/out/nbmcmc_{mode}.npz', c=s.get_chain(), l=s.get_log_prob())
