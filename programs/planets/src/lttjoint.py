"""Joint light-travel + astrometry fit for the short-period eclipsing binary Gaia 1651602052744098560 (TIC from ETV table). Timing: offset, slope, optional curvature and a correlated noise (exponential kernel),
all unknown; outer orbit shared. k = timing amplitude / amplitude expected for a dark companion.   usage: lttjoint.py mode(joint|astro|timing) quad(1|2|3) steps nproc"""
import os, sys; os.environ['SMP'] = 'eb'; sys.path.insert(0, 'programs/planets/src'); from ucdblind import *; import build, emcee
from tiltfit import pos, NU; S = 1651602052744098560; PLX, M, T175, AUS = 1.4847, 2.37, 936.875, 499.005
b = build.one(S); ra, de = pos(S); nu = np.nanmedian(b.nu.astype(float)); C = 3 + 2 * (np.interp(nu, NU[0], NU[1]) - 1.15); ST = Star(b, np.clip(C, 1, 6), np.nan, ra, de, cal={k: v for k, v in np.load(O + 'calib_ebc.npz').items()}['c0'], K=KU, floor=FL, clip=7.)
W = 1 / ST.e0; ma = ST.X.shape[1]; Q, _ = np.linalg.qr(np.vstack([ST.X * W[:, None], np.diag(ST.prior)])); Y = np.r_[ST.y0 * W, np.zeros(ma)]; Y = Y - Q @ (Q.T @ Y); NA = ST.n; CA0 = (Y ** 2).sum(); SC = None
t = pd.read_csv(f'data/planets/eb/etv/{S}.csv'); T, y, e = t.t.values, t.dt.values, t.err.values; DT = abs(T[:, None] - T)
def astres(P, e_, tp, a, w, ci, Om):
    co, so, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w); ti = a * np.array([cw * co - sw * so * ci, cw * so + sw * co * ci, -sw * co - cw * so * ci, -sw * so + cw * co * ci]); k = np.r_[kcols(ST.b, P, e_, 2 * np.pi * ((tp - T175) / P)) @ ti, np.zeros(ma)]; k[:NA] *= W; return Y - (k - Q @ (Q.T @ k))
def ltt(P, e_, tp, w):
    """(r/a) sin(nu + w) of the binary's own orbit at the timing epochs; positive = farther = late"""
    Mn = np.mod(2 * np.pi * (T - tp) / P, 2 * np.pi); E = kepler(Mn, e_); return (np.cos(E) - e_) * np.sin(w) + np.sqrt(1 - e_ ** 2) * np.sin(E) * np.cos(w)
NQ = 2
def gpl(m, ls, lt):
    K = 10 ** (2 * ls) * np.exp(-DT / 10 ** lt); K[np.diag_indices(len(T))] += e ** 2 + 1; L = np.linalg.cholesky(K); X = np.vander((T - 2700) / 1000, NQ + 1); A = np.linalg.solve(L, X); r = np.linalg.solve(L, y - m); G = A.T @ A; c = np.linalg.solve(G, A.T @ r); z = r - A @ c; return -.5 * z @ z - np.log(np.diag(L)).sum() - .5 * np.linalg.slogdet(G)[1]
def lnp(q, mode):
    lP, ec, es, tp, la, ci, Om, lk, ls, lt = q; e_ = ec * ec + es * es; P = np.exp(lP); w = np.arctan2(es, ec)
    if not (400 < P < 3000 and e_ < .9 and abs(tp - 2700) < P / 2 + 50 and abs(ci) < 1 and -4 < la < 0 and abs(lk) < 2.5 and -.5 < ls < 2.2 and .5 < lt < 3.5 and abs(Om) < 4): return -np.inf
    a = np.exp(la); p = 0.
    if mode != 'timing': r = astres(P, e_, tp, a, w, ci, Om); p -= .5 * (r @ r) / SA
    if mode != 'astro': p += gpl(np.exp(lk) * a / PLX * AUS * np.sqrt(1 - ci * ci) * ltt(P, e_, tp, w), ls, lt)
    return p
SA = 1.
if __name__ == '__main__':
    mode, NQ, NS, NPR = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); q0 = ST.orbit(1020.); SA = max(1, q0['chi'] / (NA - ma - 7)); print('Gaia n', NA, 'chi2 without', round(CA0, 1), 'with orbit', round(q0['chi'], 1), {k: round(float(q0[k]), 3) for k in ('P', 'e', 'a', 'inc')}, 'noise scale', round(SA, 2)); rng = np.random.default_rng(1); best = []
    from scipy.optimize import minimize as mz
    for k in range(60):
        x0 = [np.log(rng.uniform(930, 1060)), *rng.normal(0, .4, 2), 2700 + rng.uniform(-500, 500), np.log(.1), rng.choice([-.6, .6]), rng.uniform(-3, 3), 0, 1, 2]; r = mz(lambda q: -lnp(q, mode) if np.isfinite(lnp(q, mode)) else 1e6, x0, method='Nelder-Mead', options=dict(maxiter=4000, maxfev=4000, adaptive=True)); best.append((r.fun, r.x))
    best.sort(key=lambda z: z[0]); [print(round(b_[0], 1), 'P %.0f e %.2f w %.0f tp %.0f a %.3f i %.0f Om %.0f k %.2f noise %.1f s %.0f d' % (np.exp(v[0]), v[1] ** 2 + v[2] ** 2, np.degrees(np.arctan2(v[2], v[1])), v[3], np.exp(v[4]), np.degrees(np.arccos(v[5])), np.degrees(v[6]), np.exp(v[7]), 10 ** v[8], 10 ** v[9])) for b_ in best[:8] for v in [b_[1]]]
    X0 = np.array([best[k % 6][1] * (1 + 1e-3 * rng.normal(size=10)) + 1e-3 * rng.normal(size=10) for k in range(60)])
    with Pool(NPR) as p: s = emcee.EnsembleSampler(60, 10, lnp, args=(mode,), pool=p, moves=[(emcee.moves.DEMove(), .7), (emcee.moves.DESnookerMove(), .1), (emcee.moves.StretchMove(), .2)]); s.run_mcmc(X0, NS)
    c = s.get_chain(discard=NS // 3, flat=True); l = s.get_log_prob(discard=NS // 3, flat=True); np.savez(f'{O}ltt_{mode}_{NQ}.npz', c=c, l=l); P = np.exp(c[:, 0]); i = np.degrees(np.arccos(c[:, 5])); a = np.exp(c[:, 4]) / PLX; f = a / (P / 365.25) ** (2 / 3); m = np.full(len(f), .05)
    for _ in range(60): m = f * (M + m) ** (2 / 3)
    pc = lambda v: np.percentile(v, [2.5, 16, 50, 84, 97.5]).round(3); print('tau', s.get_autocorr_time(tol=0).max().round(), 'max lnL', l.max().round(1)); [print(n, pc(v)) for n, v in (('P', P), ('e', c[:, 1] ** 2 + c[:, 2] ** 2), ('i', i), ('minimum tilt |i-90|', abs(i - 90)), ('k', np.exp(c[:, 7])), ('timing amplitude s', np.exp(c[:, 7]) * a * AUS * np.sin(np.radians(i))), ('m if dark MJ', m / MJS), ('noise s', 10 ** c[:, 8]))]
