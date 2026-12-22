"""Mass of 4379409552792501376 from Gaia + ASAS-SN V (peak) + ZTF tail with the archive's colour term and an extra season error of SYS mmag (default 4). Blend: lens light fraction free (0 to .15) or zero."""
import sys, io, json, contextlib
src = open('programs/lensing/coordinator_review/ev4379.py').read().split("print('LIGHT ONLY")[0].replace("Lo = starts(rlight, 200, 1); ", "").rsplit('\n', 1)[0]
exec(src.split("Lo = starts")[0]); z2 = open('programs/lensing/coordinator_review/ev4379_ztf.py').read().split("for lab, corr in")[0].split('"""', 2)[2]; exec(z2); SY = float(sys.argv[1]) if len(sys.argv) > 1 else 4.
d['m'] = d.mag + d.clrcoeff * d.gr; base = d[d['T'] > 2.4].groupby(['sid', 's', 'f']).m.median().rename('b'); h = d.merge(base, left_on=['sid', 's', 'f'], right_index=True); h['r'] = 1e3 * (h.b - h.m); o = h[(h.sid != S) & h.gr.between(-.2, 1.2)]; zp = o.groupby(['s', 'f', 'mjd']).r.agg(['median', 'size']); m = h[h.sid == S].merge(zp[zp['size'] >= 8], left_on=['s', 'f', 'mjd'], right_index=True); m['q'] = m.r - m['median']; m['bin'] = np.round(m['T'] * 12)
Q = m[(m['T'] < 2.4)].groupby(['f', 'bin']).agg(T=('T', 'mean'), y=('q', 'median'), n=('q', 'size')).reset_index(); sc = m[m['T'] > 2.4].groupby('f').q.apply(lambda x: 1.48 * (x - x.median()).abs().median()); Q['e'] = Q.f.map(sc) * 1.25 / np.sqrt(Q.n); print('single-epoch scatter', sc.round(1).to_dict(), 'monthly points', len(Q)); QT, Qy, Qe = Q['T'].values, Q.y.values, Q.e.values; QP = P(QT); fil = (Q.f == 'zg').values; first = QT < 1.4
Cq = np.diag(Qe ** 2) + SY ** 2 * (np.equal.outer(fil, fil) & np.equal.outer(first, first)); Ci = np.linalg.inv(Cq)
if 'a.fw' and True: s = np.hypot(a.s.values, .06)
def lp(z, ztf=True):
    if not 0 <= z[4] < 1.5 or not 0 < z[5] < 20: return -np.inf
    x, y = path(z, t, (pe, pn)); dd = w - z[5] * (sn * x + cs * y) / (x * x + y * y + 2); W = 1 / s ** 2 / np.sqrt(nv); N = X5.T @ (W[:, None] * X5); b = X5.T @ (W * dd); chi = (W * dd * dd).sum() - b @ np.linalg.solve(N, b); L = -.5 * chi - .5 * (np.minimum(rlight(z) ** 2, 25)).sum()
    if ztf: v = Qy - 2500 * np.log10(A(*path(z, QT, QP))); L -= .5 * v @ Ci @ v
    return L
z0 = np.r_[q, c[5]]; q_ = lambda v: '%.3f (%.3f to %.3f; 95%% %.3f to %.3f)' % tuple(np.percentile(v, [50, 16, 84, 2.5, 97.5]))
for use in (False, True):
    W0 = z0 + np.random.default_rng(3).normal(size=(48, 6)) * np.array([.02, .02, .05, .05, .02, .05]); W0[:, 4] = abs(W0[:, 4]); Sm = emcee.EnsembleSampler(48, 6, lp, args=(use,)); Sm.run_mcmc(W0, 9000); C = Sm.get_chain(discard=3000, thin=10, flat=True); Ms = C[:, 5] / (8.144 * C[:, 4]); b = C[np.argmax([lp(v, use) for v in C[::20]]) * 20]
    pr = C[:, 5] * C[:, 4]; print('ZTF' if use else 'Gaia only', '(season error %.0f mmag)' % SY, 'thE', q_(C[:, 5]), '| piE', q_(C[:, 4]), '| M', q_(Ms), '| pi_rel', q_(pr), '| P(M>1.4) %.2f P(M>2.2) %.2f P(M>3) %.3f P(M>5) %.3f' % tuple((Ms > v).mean() for v in (1.4, 2.2, 3, 5)), '| tail chi2 %.1f for %d' % ((lambda v: v @ Ci @ v)(Qy - 2500 * np.log10(A(*path(b, QT, QP)))), len(Q)))
