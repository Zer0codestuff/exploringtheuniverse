"""What sets the alignment of tertiaries. Every system has a likelihood for tilt < 20 deg and for a random tilt (inner inclination from its own depth); the aligned share is a logistic function of the covariates.
Controls: non-eclipsing orbits that borrow the inner inclination of their matched binary. usage: tiltlaw.py"""
import sys; sys.path.insert(0, 'programs/planets/src'); sys.argv = sys.argv[:1]; from tiltgeo import *; import tiltgeo
d, c, own = load(); Z = np.load('data/planets/eb/inner_0.5_1.0.npz'); j_ = np.isin(Z['sid'], d.index); d = d.loc[Z['sid'][j_]]; IN = Z['inner'][j_].astype(float); d['depth'] = d.derived_primary_ecl_depth.astype(float); al = np.r_[iso[:2], 0, 0, 0, 0] / iso[:2].sum(); BB = ((10, 100), (100, 200), (200, 400), (400, 800), (800, 1600), (1600, 3200), (3200, 1e4))
def like(x, I, cc):
    La, Li = np.zeros(len(x)), np.zeros(len(x)); r = x.ratio.values
    for lo, hi in BB:
        k = (r >= lo) & (r < hi); w = weights(cc, x, lo, hi, 0); L, E = templates2(x[k], I[k], w); f = lambda p: L @ (p * E / (p * E).sum()); La[k], Li[k] = f(al), f(iso)
    return La, Li
def nll(b, A, La, Li): s = 1 / (1 + np.exp(-np.clip(A @ b, -30, 30))); return -np.log(s * La + (1 - s) * Li).sum() + .002 * (b[1:] ** 2).sum()
def law(A, La, Li, nb=40):
    f = lambda i: minimize(nll, np.r_[-1, np.zeros(A.shape[1] - 1)], args=(A[i], La[i], Li[i]), method='BFGS'); r = f(np.arange(len(A))); g = np.random.default_rng(4); return r.x, np.array([f(g.integers(0, len(A), len(A))).x for _ in range(nb)]).std(0), -r.fun
def share(k, La, Li):
    s = np.linspace(0, 1, 401)[:, None]; l = np.log(s * La[k] + (1 - s) * Li[k]).sum(1); p = np.exp(l - l.max()); q = np.cumsum(p) / p.sum(); return np.interp([.16, .5, .84], q, s[:, 0])
if __name__ == '__main__':
    La, Li = like(d, IN, c); print('own controls' if own else 'catalogue controls'); np.savez('data/planets/eb/tiltlike.npz', sid=d.index.values, La=La, Li=Li)
    m = pd.Series(np.arange(len(d)), d.index); y = c[c['match'].isin(d.index)].copy(); y['ratio'] = d.ratio.reindex(y['match']).values; Ca, Ci = like(y, IN[m[y['match']].values], y)
    print('extra aligned share (tilt < 20 deg beyond random) by ratio'); r = d.ratio.values
    for lo, hi in BB: k = (r >= lo) & (r < hi); kc = y.ratio.between(lo, hi).values; print('%6d-%5d n %4d  %.2f (%.2f-%.2f)   control orbits n %4d %.2f (%.2f-%.2f)' % (lo, hi, k.sum(), *share(k, La, Li)[[1, 0, 2]], kc.sum(), *share(kc, Ca, Ci)[[1, 0, 2]]))
    lg = lambda v: np.log10(v) - np.median(np.log10(v)); q3 = d.m / 1047.6 / d.M; V = dict(ratio=lg(d.ratio), Pout=lg(d.period), Pin=lg(d.pin), M=lg(d.M), m3=lg(d.m.clip(.01)), q3=lg(q3.clip(.01)), depth=lg(d.depth), signif=lg(d.significance), dist=-lg(d.parallax), ecc=(d.e0 - d.e0.median()))
    for nm in (['ratio'], ['Pout', 'Pin'], ['Pout', 'Pin', 'M'], ['Pout', 'Pin', 'M', 'm3'], ['Pout', 'Pin', 'M', 'm3', 'ecc'], ['Pout', 'Pin', 'M', 'm3', 'ecc', 'depth', 'signif', 'dist']):
        b, e, l = law(np.column_stack([np.ones(len(d))] + [V[k].values for k in nm]), La, Li); print('  lnL %.1f  ' % (l - np.log(Li).sum()), '  '.join('%s %+.2f+-%.2f' % z for z in zip(nm, b[1:], e[1:])), flush=True)
    for nm, v, ed in (('dark mass of the companion [M_J]', d.m, (40, 300, 500, 700, 1000, 6000)), ('inner-pair mass [Msun]', d.M, (.8, 1.4, 1.8, 2.5, 3.6)), ('outer eccentricity', d.e0, (0, .1, .2, .3, .45, .6, 1)), ('outer period [d]', d.period, (80, 200, 400, 700, 1000, 1500, 2500))):
        print(nm); 
        for lo, hi in zip(ed[:-1], ed[1:]): print('   %5g to %5g:' % (lo, hi), '  '.join('%.2f (%.2f-%.2f, n %d)' % (*share(k, La, Li)[[1, 0, 2]], k.sum()) if (k := (v.values >= lo) & (v.values < hi) & (r >= a) & (r < b)).sum() > 15 else '-' for a, b in ((10, 400), (400, 1600), (1600, 1e4))))
