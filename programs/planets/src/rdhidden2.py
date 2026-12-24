"""Joint fit of brightness and orbit for 312030271703261440, and the rival: two equal white dwarfs, or any split, in the inner orbit."""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, rdhidden as H; from scipy.optimize import brentq, minimize; A0, EA, MGT = .816231, .015367, 15.83332 + 5 * np.log10(6.0623 / 100); M1, EM1 = .420, .015
def morb(m, mg, m1): b = 10 ** (-.4 * (mg - MGT)); return (m + m1) ** (1 / 3) * (m / (m + m1) - b)
def lnj(q): l = H.lnp(q[:9]); return l if not np.isfinite(l) else l - .5 * ((morb(q[0], H.wd(q[0], 10 ** q[1])['G'], q[9]) - A0) / EA) ** 2 - .5 * ((q[9] - M1) / EM1) ** 2
def lnpair(q, orbit=True):                                           # q: mass of each (two equal), logT, ...
    m, l1 = q[0], q[1]
    if not (.3 < m < 1.33): return -np.inf
    w0 = H.wd; k = [0]
    def two(mm, T): k[0] += 1; o = w0(mm, T); return {b: v - .7526 for b, v in o.items()} if k[0] == 1 else o
    H.wd = two
    try: l = H.lnp([max(m, .401), *q[1:9]])
    finally: H.wd = w0
    return l - .5 * ((morb(2 * m, w0(m, 10 ** l1)['G'] - .7526, q[9]) - A0) / EA) ** 2 - .5 * ((q[9] - M1) / EM1) ** 2 if np.isfinite(l) and orbit else l
if __name__ == '__main__':
    rng = np.random.default_rng(2); s = np.array([.03, .02, .02, .02, .008, .15, .03, .04, .01, .015]); q = np.array([1.2, np.log10(21000), .83, np.log10(14000), .015, 20.3, 0, 0, 0, .42]); l = lnj(q); K = []; S = np.diag(s ** 2) * .3
    for i in range(80000):
        if i in (5000, 10000, 15000): S = np.cov(np.array(K[-4000:]).T) + np.diag((s * .02) ** 2)
        p = rng.multivariate_normal(q, S * 2.38 ** 2 / 10 * (1 if i % 10 else .05)); n = lnj(p)
        if np.log(rng.random()) < n - l: q, l = p, n
        K.append(q)
    K = np.array(K[18000:]); J = K[::60]; X = [H.wd(a[0], 10 ** a[1]) for a in J]; pc = lambda x: '%.3f (68%% %.3f to %.3f; 95%% %.3f to %.3f)' % tuple(np.percentile(x, [50, 16, 84, 2.5, 97.5])); L = [lnj(a) for a in J]
    print('ONE white dwarf, brightness and orbit: mass', pc(K[:, 0]), 'T', pc(10 ** K[:, 1]), 'M_G', pc([x['G'] for x in X]), 'cooling', pc([10 ** x['age'] / 1e9 for x in X]), 'wide mass', pc(K[:, 2]), 'wide cooling', pc([10 ** H.wd(a[2], 10 ** a[3])['age'] / 1e9 for a in J]), 'best ln L %.1f' % max(L)); b = J[int(np.argmax(L))]; print('  at the best point the orbit asks for A = %.3f, model %.3f' % (A0, morb(b[0], H.wd(b[0], 10 ** b[1])['G'], b[9])))
    for orb in (True, False):
        best = None
        for m in np.arange(.45, 1.3, .1):
            for T in (9000, 14000, 20000):
                r = minimize(lambda z: -max(lnpair(z, orb), -1e6), [m, np.log10(T), .83, np.log10(13800), .015, 20.3, 0, 0, 0, .42], method='Nelder-Mead', options=dict(maxiter=4000, maxfev=4000, initial_simplex=None)); best = r if best is None or r.fun < best.fun else best
        print('TWO equal white dwarfs, orbit used' if orb else 'TWO equal, brightness only', 'best ln L %.1f' % -best.fun, 'each %.2f Msun T %.0f' % (best.x[0], 10 ** best.x[1]), flush=True)
