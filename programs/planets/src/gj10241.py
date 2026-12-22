"""Why verify.py refits GJ 10241 to a higher mass: profile of chi2 and mass over eccentricity on the shipped transit table."""
import sys; sys.path.insert(0, 'nodes/giants-around-smallest-stars'); import numpy as np, pandas as pd, orbitfit as of; from scipy.optimize import least_squares
H = 'nodes/giants-around-smallest-stars/data/'; d = pd.read_csv(H + 'detections.csv'); T = pd.read_csv(H + 'detections_astrometry.csv')
r = d[d.name == sys.argv[1]].iloc[0]; t = T[T.source_id == r.source_id].dropna(axis=1, how='all'); nu = [c for c in t if c.startswith('nuis') and not c.endswith('sigma')]; S, C = np.sin(t.scan_angle.values), np.cos(t.scan_angle.values); X = np.column_stack([S, C, t.parallax_factor, t.t * S, t.t * C] + [t[c] for c in nu]); m = len(nu); P = np.zeros((m, X.shape[1])); P[np.arange(m), 5 + np.arange(m)] = [1 / t[c + '_sigma'].iloc[0] for c in nu]; Q = np.linalg.qr(np.vstack([X / t.sigma.values[:, None], P]))[0]
def res(q): E, N = of.offsets(q, t.t.values, r.star_mass, 1e3 / r.distance_pc)[:2]; z = np.r_[(t.w - S * E - C * N) / t.sigma, np.zeros(m)]; return z - Q @ (Q.T @ z)
g = np.random.default_rng(0)
for e in (0, .1, .2, .3, .4, .5, .6, .7, .8, .85, .9, .95):
    b = None
    for k in range(12):
        f = least_squares(lambda v: res([v[0], e * np.cos(v[1]), e * np.sin(v[1]), v[2], np.tanh(v[3]), v[4], v[5]]), [np.log(r.period_fit) + .01 * g.normal(), *g.uniform(0, 6.28, 2), g.uniform(-1, 1), g.uniform(0, 6.28), np.log(r.mass_fit * 318)], x_scale=[.01, 1, 1, .5, 1, .5], max_nfev=60)
        if b is None or f.cost < b.cost: b = f
    print('e %.2f chi2 %.2f P %.2f cos i %.2f m %.2f' % (e, 2 * b.cost, np.exp(b.x[0]), np.tanh(b.x[3]), np.exp(b.x[5]) / 317.83))
