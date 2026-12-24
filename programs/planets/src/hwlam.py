"""Share of the hidden star in the LAMOST spectrum: dM4 templates of the same instrument (7 single stars of the same red colour) x cubic + hot white dwarf (Koester 24000 K, log g 9.25) or flat light; 3950 to 5650 A. -> out/hwlam.txt"""
import gzip, io, glob, numpy as np; from astropy.io import fits; from scipy.ndimage import gaussian_filter1d; from scipy.optimize import minimize; out = open('programs/planets/out/hwlam.txt', 'w')
def say(*a): print(*a, flush=True); print(*a, file=out, flush=True)
def rd(f): t = fits.open(io.BytesIO(gzip.open(f).read()))[1].data; return tuple(np.ravel(t[c]).astype(float) for c in ('WAVELENGTH', 'FLUX', 'IVAR'))
z = np.load('data/planets/hwd/koester.npz'); i = np.where((z['T'] == 24000) & (z['g'] == 9.25))[0][0]; W = np.arange(3950, 5650, 1.5); wd = gaussian_filter1d(np.interp(W, z['W'] * 1.00028, z['f'][i]), 2); wd /= np.interp(4700, W, wd)
def on(f): w, y, v = rd(f); k = v > 0; return np.interp(W, w[k], y[k]), np.interp(W, w, v)
TT = {f: on(f)[0] for f in sorted(glob.glob('data/planets/hwd/lam/*.gz'))}; y, iv = on('data/planets/hwd/lamost_7710060.fits'); x = (W - 4800) / 850; X4 = np.stack([x ** n for n in range(4)], -1)
MASK = np.min([abs(W - c * 1.0003) for c in (4861.35, 4340.47, 4101.74, 3970.07)], 0) > 12  # emission lines of the red dwarf left out
def fit(y, iv, t, h, H=True):
    """y = t (cubic) + a h (straight line): share of the hot light at 4700 A; the cubic of the hot part has the same response as the template"""
    s = np.sqrt(iv * 1.5) * MASK; t = t / np.median(t); best = None
    for fr in np.arange(0, .95, .01) if H else [0.]:
        m = ((1 - fr) * t / np.interp(4700, W, t) + fr * h)[:, None] * X4; q = np.linalg.lstsq(m * s[:, None], y * s, rcond=None)[0]; c = (((y - m @ q) * s) ** 2).sum(); best = (c, fr) if best is None or c < best[0] else best; c0 = c if fr == 0 else c0
    return best[1], c0 - best[0], best[0]
for h, n in ((wd, 'white dwarf'), (np.ones_like(W), 'flat light')): R = [fit(y, iv, t, h) for t in TT.values()]; say(n, 'share at 4700 A by template', [round(r[0], 2) for r in R], 'chi2 gain', [round(r[1]) for r in R], 'chi2', [round(r[2]) for r in R], 'of', len(W) * 1.0)
g = np.random.default_rng(1); K = list(TT); nz = 1 / np.sqrt(np.maximum(iv, 1e-9)); C = []; D = []
for r in range(28): a = K[r % 7]; s = TT[a] / np.median(TT[a]) * np.median(y); f0 = 0. if r < 14 else .4; s = (1 - f0) * s + f0 * np.interp(4700, W, s) * wd; yy = s + nz * g.standard_normal(len(W)); q = [fit(yy, iv, TT[b], wd) for b in K if b != a]; (C if r < 14 else D).append((np.median([z[0] for z in q]), np.median([z[1] for z in q])))
say('controls: single stars with the same noise, share found', np.round(sorted(c[0] for c in C), 2), 'chi2 gain', np.round(sorted(c[1] for c in C)), '| with 40% hot light added', np.round(sorted(c[0] for c in D), 2))
