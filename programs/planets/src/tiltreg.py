"""What sets the aligned share? Mixture likelihood: aligned part (tilt < 10 deg) with probability logistic(b.x), rest with a common tilt distribution fitted jointly."""
import sys; sys.path.insert(0, 'programs/planets/src'); from tiltmix import *; from scipy.optimize import minimize
d, C = load(); k = d.ratio.between(10, 2e4).values; d, C = d[k].reset_index(drop=True), C[k]; h = np.histogram(C, X)[0] + 1.; w = h / h.mean(); L, E = templates(d, w); A, R = L[:, 0], L[:, 1:]
z = lambda x: np.log10(np.asarray(x, float)); V = dict(Pout=z(d.period), Pin=z(d.pin), m=z(d.m), M=z(d.M), e=d.eccentricity.values, m_tot=z(d.M + d.m / 1047.6)); V = {a: b - b.mean() for a, b in V.items()}
def fit(names, ret=False):
    Xm = np.column_stack([np.ones(len(d))] + [V[n] for n in names]); nb = Xm.shape[1]
    def nll(q): f = 1 / (1 + np.exp(-Xm @ q[:nb])); u = np.exp(np.r_[0, q[nb:]]); u /= u.sum(); return -np.log(f * A + (1 - f) * (R @ u)).sum()
    r = minimize(nll, np.r_[-1, np.zeros(nb - 1), np.zeros(4)], method='BFGS'); er = np.sqrt(np.diag(r.hess_inv)); return r.fun, r.x[:nb], er[:nb], np.exp(np.r_[0, r.x[nb:]]) / np.exp(np.r_[0, r.x[nb:]]).sum()
b0 = fit([])[0]
for n in (['Pout'], ['Pin'], ['m'], ['M'], ['e'], ['Pout', 'Pin'], ['Pout', 'Pin', 'm'], ['Pout', 'Pin', 'M'], ['Pout', 'Pin', 'm', 'M', 'e']):
    f, q, e, u = fit(n); print('%-22s 2dlnL %.1f ' % ('+'.join(n), 2 * (b0 - f)), ' '.join('%s %.2f+-%.2f' % (a, b, c) for a, b, c in zip(['c'] + n, q, e)), '| rest', u.round(2), flush=True)
V['ratio'] = V['Pout'] - V['Pin']; f, q, e, u = fit(['ratio']); print('ratio only 2dlnL %.1f' % (2 * (b0 - f)), q, e)
