"""Recovery test of tiltgeo.py: give the real binaries (real periods, depths, inclination errors, inner inclinations drawn from the disc model) outer orbits with a known tilt distribution, apply the control detection
weight, and deconvolve with independently drawn inner inclinations. usage: tiltinj.py"""
import sys; sys.path.insert(0, 'programs/planets/src'); sys.argv = sys.argv[:1]; from tiltgeo import *
d, c, own = load(); Z = np.load('data/planets/eb/inner_0.5_1.0.npz'); d = d.loc[Z['sid']]; IN = Z['inner'].astype(float); rat = d.ratio.values; g = np.random.default_rng(7); cen = (X[1:] + X[:-1]) / 2
T = {'isotropic': iso, '20% within 10 deg': .2 * np.eye(6)[0] + .8 * iso, '30% at 10 to 20 deg': .3 * np.eye(6)[1] + .7 * iso, '70% within 10 deg': .7 * np.eye(6)[0] + .3 * iso}
for lo, hi in ((10, 100), (400, 800), (1600, 3200)):
    k = (rat >= lo) & (rat < hi); x = d[k]; n = len(x); w = weights(c, x, lo, hi, 0); wm = w / w.max(); A, B = IN[k][:, :150], IN[k][:, 150:]
    for nm, p in T.items():
        res = []
        for rep in range(5):
            o = np.full(n, np.nan); need = np.arange(n)
            while len(need):          # each binary keeps drawing until its orbit is "detected"
                j = g.choice(6, len(need), p=p); cm = g.uniform(np.cos(TB[j + 1]), np.cos(TB[j])); ci = A[need, g.integers(0, 150, len(need))]; co = ci * cm + np.sqrt(1 - ci ** 2) * np.sqrt(1 - cm ** 2) * np.cos(g.uniform(0, 2 * np.pi, len(need))); ok = g.random(len(need)) < np.interp(abs(co), cen, wm); o[need[ok]] = co[ok]; need = need[~ok]
            e = x.eci0.clip(.0035, .2).values / np.sqrt(np.clip(1 - x.ci0.values ** 2, .03, 1)); y = x.assign(ci0=np.cos(np.arccos(np.clip(o, -1, 1)) + g.normal(size=n) * e)); res.append(fit(*templates2(y, B, w), 0)[0])
        r = np.array(res); print('%5d-%5d n %4d %-20s true %s | found %s +- %s | below 20 deg true %.2f found %.2f +- %.2f' % (lo, hi, n, nm, ' '.join('%.2f' % v for v in p), ' '.join('%.2f' % v for v in r.mean(0)), ' '.join('%.2f' % v for v in r.std(0)), p[:2].sum(), r[:, :2].sum(1).mean(), r[:, :2].sum(1).std()), flush=True)
