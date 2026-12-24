"""Wide white dwarf 312030267408341504: T, log g and velocity from its DESI DR1 spectrum (Koester DA models); red dwarf: velocity from LAMOST lines. -> out/hwdesi.txt"""
import numpy as np; from scipy.interpolate import RegularGridInterpolator as RGI; from scipy.ndimage import gaussian_filter1d; from scipy.optimize import least_squares; out = open('programs/planets/out/hwdesi.txt', 'w'); C = 299792.458
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
z = np.load('data/planets/hwd/koester.npz'); T, g, W = z['T'], z['g'], z['W']; uT, ug = np.unique(T), np.unique(g); cube = np.full((len(uT), len(ug), len(W)), np.nan)
for a, b, f in zip(T, g, z['f']): cube[np.searchsorted(uT, a), np.searchsorted(ug, b)] = f
ok = np.isfinite(cube).all((1, 2)); uT, cube = uT[ok], cube[ok]; m = cube[0, 0]; k = abs(W - 4862) < 6; say('grid', uT.min(), uT.max(), ug, 'H beta core of the model at', W[k][m[k].argmin()], '(air 4861.3, vacuum 4862.7)'); air = W[k][m[k].argmin()] < 4862.1
d = np.load('data/planets/hwd/desi_wide.npz'); w = np.concatenate([d['wB'], d['wR']]); f = np.concatenate([d['fB'], d['fR']]); iv = np.concatenate([d['iB'], d['iR']]); vac = W if not air else W * (1.0002735182 + 131.4182 / W ** 2 + 2.76249e8 / W ** 4); lines = dict(Ha=(6564.6, 160), Hb=(4862.7, 130), Hg=(4341.7, 95), Hd=(4102.9, 70), He=(3971.2, 50), H8=(3890.2, 32), H9=(3836.5, 24)); I = RGI((uT, ug), cube)
def model(p, x, sg): y = I((p[0], p[1])); y = gaussian_filter1d(y, sg); return np.interp(x, vac * (1 + p[2] / C), y)
def res(p, use=None, weight=None):
    r = []
    for n, (c, h) in lines.items():
        if use and n not in use: continue
        k = (abs(w - c) < h) & (iv > 0); x, y, s = w[k], f[k], np.sqrt(iv[k]); M = model(p, x, .75); X = np.stack([M, M * (x - c) / h], -1); q = np.linalg.lstsq(X * s[:, None], y * s, rcond=None)[0]; r.append((y - X @ q) * s)
    return np.concatenate(r)
B = ([uT.min() + 1, 8.0, -300], [uT.max() - 1, 9.49, 400]); best = None
for T0 in (12500, 14000, 16000, 20000):
    r = least_squares(res, [T0, 8.4, 50], bounds=B, x_scale=[300, .05, 10]); say('start', T0, 'T %.0f log g %.2f v %.0f chi2 %.0f of %d' % (*r.x, 2 * r.cost, len(r.fun))); best = r if best is None or r.cost < best.cost else best
c = np.sqrt(np.diag(np.linalg.inv(best.jac.T @ best.jac)) * max(1, 2 * best.cost / len(best.fun))); say('WIDE STAR: T %.0f +- %.0f, log g %.3f +- %.3f, velocity %.0f +- %.0f km/s (formal; 1D atmospheres)' % (best.x[0], c[0], best.x[1], c[1], best.x[2], c[2]))
for u in (('Ha',), ('Hb',), ('Hg', 'Hd'), ('He', 'H8', 'H9')): r = least_squares(lambda v: res([best.x[0], best.x[1], v[0]], u), [50.], x_scale=10); say('   velocity from', u, '%.0f +- %.0f' % (r.x[0], np.linalg.inv(r.jac.T @ r.jac)[0, 0] ** .5))
np.savez('data/planets/hwd/widefit.npz', x=best.x, c=c)
# LAMOST lines, vacuum
l = np.load('data/planets/hwd/lamost.npz'); w, f, iv = l['w'], l['f'], l['iv']; s = lambda c: c * 1.0002735182 + 131.4182 / c + 2.76249e8 / c ** 3 if 0 else c * (1.0002735182 + 131.4182 / c ** 2 + 2.76249e8 / c ** 4)
say('LAMOST single lines (air wavelengths in the list, vacuum in the fit)')
for n, cs, sg in (('Na I 8183 8195', (8183.26, 8194.82), 2.4), ('K I 7665 7699', (7664.90, 7698.96), 2.4), ('Ca II 8542 8662', (8542.09, 8662.14), 2.4), ('H alpha', (6562.80,), 2.4)):
    cs = [s(q) for q in cs]; k = np.zeros(len(w), bool)
    for q in cs: k |= (abs(w - q) < 22)
    k &= iv > 0; x, y, e = w[k], f[k], np.sqrt(iv[k]); V = np.arange(-400, 401, 5.); ch = []
    for v in V: X = np.stack([np.exp(-.5 * ((x - q * (1 + v / C)) / sg) ** 2) for q in cs] + [np.where(abs(x - q) < 22, (x - q) ** i, 0) for q in cs for i in range(3)], -1); q_ = np.linalg.lstsq(X * e[:, None], y * e, rcond=None)[0]; ch.append((((y - X @ q_) * e) ** 2).sum())
    ch = np.array(ch); i = np.clip(ch.argmin(), 1, len(V) - 2); p = np.polyfit(V[i - 1:i + 2] - V[i], ch[i - 1:i + 2], 2); say('  ', n, 'v %.0f +- %.0f, chi2 drop against the edge %.0f' % (V[i] - p[1] / 2 / p[0], p[0] ** -.5, ch[0] - ch[i]))
