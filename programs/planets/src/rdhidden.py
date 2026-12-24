"""312030271703261440: joint fit of the hidden and the wide white dwarf (hydrogen grid, Bedard et al. models of the Montreal group). Ultraviolet zero points and extinction are common to both stars, so the wide one calibrates the hidden one.
Data: SDSS u (both), g (wide), Gaia G BP RP (wide), Swift U, UVW2 (both), GALEX FUV, NUV (sum). Free: T and mass of both, extinction, red dwarf u. The mass comes from the brightness at the measured parallax, not from the orbit."""
import sys; sys.path[:0] = ['.', 'programs/planets/src']; import numpy as np, rdglow as W; from scipy.interpolate import RegularGridInterpolator as RGI
C = dict(u=24, g=25, G=37, BP=38, RP=39, FUV=40, NUV=41, age=48); Tg = np.log10(np.geomspace(5000, 60000, 200)); Gd = {}
for b, c in C.items():
    Z = []
    for m in W.MS: t = W.T[m]; i = np.argsort(t[:, 0]); Z.append(np.interp(Tg, np.log10(t[i, 0]), np.log10(np.maximum(t[i, c], 1)) if b == 'age' else t[i, c]))
    Gd[b] = RGI((W.MS, Tg), np.array(Z), bounds_error=False, fill_value=np.nan)
def wd(m, T): x = np.array([m, np.log10(T)]); o = {b: float(f(x)[0]) for b, f in Gd.items()}; o['W2'] = o['FUV'] + (o['NUV'] - o['FUV']) * np.log(2000 / 1528) / np.log(2271 / 1528); o['U'] = o['u']; return o
KX = dict(u=4.24, U=4.9, W2=8.3, FUV=7.9, NUV=7.6, g=3.30, G=2.4, BP=3.0, RP=1.8); PLX, EP = 6.0623, .035; add = lambda *m: -2.5 * np.log10(sum(10 ** (-.4 * np.array(m)))) 
def lnp(q, full=False):
    m1, l1, m2, l2, ebv, hu, zu, zw, dm = q
    if not (.4 < m1 < 1.33 and .4 < m2 < 1.33 and 0 <= ebv < .08): return -np.inf
    a, b = wd(m1, 10 ** l1), wd(m2, 10 ** l2)                       # a hidden, b wide
    if not np.isfinite(a['W2'] + b['W2']): return -np.inf
    D = 5 * np.log10(100 / PLX) + dm; f = lambda s, k: s[k] + D + KX[k] * ebv
    R = [(add(f(a, 'u'), hu), 18.118, .03), (add(f(a, 'U'), hu) + zu, 18.065, .04), (f(a, 'W2') + zw, 17.89, .035), (f(b, 'u'), 18.324, .03), (f(b, 'g'), 18.020, .02), (f(b, 'G'), 18.1326, .015), (f(b, 'BP'), 18.0975, .02), (f(b, 'RP'), 18.1577, .02), (f(b, 'U') + zu, 18.24, .04), (f(b, 'W2') + zw, 18.38, .04), (add(f(a, 'NUV'), f(b, 'NUV')), 17.32, .08), (add(f(a, 'FUV'), f(b, 'FUV')), 17.04, .08)]
    if full: return [(round(x, 2), y, s) for x, y, s in R]
    return -.5 * sum(((x - y) / s) ** 2 for x, y, s in R) - .5 * ((hu - 20.35) / .35) ** 2 - .5 * (zu / .1) ** 2 - .5 * (zw / .15) ** 2 - .5 * (dm / (2.17 * EP / PLX)) ** 2 - ebv / .02
if __name__ == '__main__':
    rng = np.random.default_rng(1); s = np.array([.05, .02, .04, .02, .008, .15, .03, .04, .01]); ch = []
    for c in range(4):
        q = np.array([rng.uniform(.7, 1.25), np.log10(rng.uniform(13000, 24000)), .8, np.log10(13000), .01, 20.35, 0, 0, 0]); l = lnp(q); K = []; S = np.diag(s ** 2)
        for i in range(40000):
            if i in (4000, 8000, 12000): S = np.cov(np.array(K[-3000:]).T) + np.diag((s * .02) ** 2)
            p = rng.multivariate_normal(q, S * 2.38 ** 2 / 9 * (1 if i < 12000 or i % 10 else .05)); n = lnp(p)
            if np.log(rng.random()) < n - l: q, l = p, n
            K.append(q)
        ch.append(np.array(K[14000:])); print('chain', c, 'hidden mass %.2f +- %.2f T %.0f' % (ch[-1][:, 0].mean(), ch[-1][:, 0].std(), (10 ** ch[-1][:, 1]).mean()), flush=True)
    K = np.concatenate(ch); np.save('data/planets/hv/hidden.npy', K[::10]); pc = lambda x: '%.3f (68%% %.3f to %.3f; 95%% %.3f to %.3f)' % tuple(np.percentile(x, [50, 16, 84, 2.5, 97.5])); J = K[::40]; A = np.array([[10 ** wd(q[0], 10 ** q[1])['age'] / 1e9, 10 ** wd(q[2], 10 ** q[3])['age'] / 1e9, wd(q[0], 10 ** q[1])['G']] for q in J])
    for n, x in (('hidden mass', K[:, 0]), ('hidden T', 10 ** K[:, 1]), ('wide mass', K[:, 2]), ('wide T', 10 ** K[:, 3]), ('E(B-V)', K[:, 4]), ('host u', K[:, 5]), ('zero U', K[:, 6]), ('zero W2', K[:, 7]), ('hidden cooling Gyr', A[:, 0]), ('wide cooling Gyr', A[:, 1]), ('hidden M_G', A[:, 2])): print('%-20s' % n, pc(x))
    b = K[np.argmax([lnp(q) for q in J]) * 40]; print('best', lnp(b), lnp(b, True))
