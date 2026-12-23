"""Legacy Surveys image of a lens candidate: quasar point(s) + Sersic galaxy + optional further points, all bands together.
usage: legfit.py <image.fits> <psf.fits> <ra> <dec>"""
import sys, numpy as np; from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares; from scipy.signal import fftconvolve; from scipy.ndimage import shift as sh
def psfs(f):
    h = fits.open(f); P = []
    for x in h:
        if x.data is not None: P += [np.nan_to_num(np.asarray(q, float)) for q in (x.data if x.data.ndim == 3 else [x.data])]
    return [p / p.sum() for p in P]
class Fit:
    def __init__(s, img, psf, ra, dec, R=20):
        h = fits.open(img)[0]; s.w = WCS(h.header).celestial; x, y = s.w.all_world2pix(ra, dec, 0); s.x0, s.y0 = float(x), float(y); a, b = int(round(s.x0)), int(round(s.y0)); s.pix = .262
        s.D = h.data[:, b - R:b + R + 1, a - R:a + R + 1].astype(float); s.sky = []; s.R = R; s.fx, s.fy = s.x0 - a, s.y0 - b; s.P = psfs(psf); s.nb = len(s.D)
        for k in range(s.nb): v = h.data[k]; m = np.median(v); s.sky.append((m, 1.4826 * np.median(np.abs(v[v < m + .1] - m)) if 0 else 1.4826 * np.median(np.abs(v[v <= m] - m))))
        g = np.arange(-R, R + 1); s.X, s.Y = np.meshgrid(g, g); s.o = 5; q = (np.arange((2 * R + 1) * s.o) - (s.o - 1) / 2) / s.o - R; s.XX, s.YY = np.meshgrid(q, q); s.cache = {}
        s.PF = []
        for p in s.P: c = p.shape[0] // 2; r = min(c, R); s.PF.append(p[c - r:c + r + 1, c - r:c + r + 1])
    def point(s, k, E, N):
        px, py = s.fx - E / s.pix, s.fy + N / s.pix; p = s.PF[k]; r = p.shape[0] // 2; o = np.zeros((2 * s.R + 1,) * 2); o[s.R - r:s.R + r + 1, s.R - r:s.R + r + 1] = p; ky, kx = np.fft.fftfreq(o.shape[0])[:, None], np.fft.fftfreq(o.shape[1])[None]
        return np.fft.ifft2(np.fft.fft2(o) * np.exp(-2j * np.pi * (kx * px + ky * py))).real
    def gal(s, E, N, re, q, pa, n):
        px, py = s.fx - E / s.pix, s.fy + N / s.pix; t = np.radians(pa); dx, dy = -(s.XX - px), s.YY - py; u = dx * np.sin(t) + dy * np.cos(t); v = dx * np.cos(t) - dy * np.sin(t); r = np.sqrt(u * u + (v / q) ** 2) * s.pix / np.sqrt(1 / q) ; bn = 2 * n - 1 / 3 + .009876 / n
        I = np.exp(-bn * (np.maximum(r, 1e-3) / re) ** (1 / n)); m = 2 * s.R + 1; I = I.reshape(m, s.o, m, s.o).mean((1, 3)); return I / I.sum()
    def model(s, p, pts, gal=True, full=False):
        """p: dE, dN (quasar), then galaxy E N logre q pa n, then positions of further points; linear fluxes per band."""
        res, F, Mo = [], [], []; g = s.gal(p[2], p[3], np.exp(p[4]), p[5], p[6], p[7]) if gal else None; j = 8 if gal else 2
        for k in range(s.nb):
            A = [s.point(k, p[0], p[1])] + ([fftconvolve(g, s.PF[k], "same")] if gal else []) + [s.point(k, p[j + 2 * i] , p[j + 1 + 2 * i]) for i in range(pts)] + [np.ones_like(s.D[k])]
            M = np.array([a.ravel() for a in A]).T; e = np.sqrt(s.sky[k][1] ** 2 + s.pn[k] ** 2 * np.maximum(s.D[k], 0) + (s.pf * np.maximum(s.D[k], 0)) ** 2).ravel(); m = (np.hypot(s.X, s.Y).ravel() < s.rad) & s.good.ravel(); from scipy.optimize import nnls
            c, _ = nnls(np.c_[M, -M[:, -1]][m] / e[m, None], s.D[k].ravel()[m] / e[m]); y = np.c_[M, -M[:, -1]] @ c; r = (s.D[k].ravel() - y) / e; res.append(r[m]); F.append(c); Mo.append((y.reshape(s.D[k].shape), r.reshape(s.D[k].shape), np.sqrt(np.diag(np.linalg.pinv((M[m] / e[m, None]).T @ (M[m] / e[m, None]))))))
        return (np.concatenate(res), F, Mo) if full else np.concatenate(res)
    pn = (.0, .0, .0); pf = .02; rad = 13; good = None
mag = lambda f: 22.5 - 2.5 * np.log10(max(f, 1e-4))
if __name__ == "__main__":
    s = Fit(*sys.argv[1:3], float(sys.argv[3]), float(sys.argv[4])); s.good = np.ones_like(s.X, bool); print("sky", np.round(s.sky, 4).tolist(), "psf fwhm", [round(2.355 * np.sqrt((p > p.max() / 2).sum() / np.pi / 2 / np.log(2)) * .262 / 1.0, 2) for p in s.PF])
    def go(p0, pts, gal=True, bd=None):
        lo, hi = [-.3, -.3] + ([-2.2, -.6, np.log(.05), .15, -400, .5] if gal else []) + [-5, -5] * pts, [.3, .3] + ([-.4, 1.4, np.log(4), 1, 400, 6] if gal else []) + [5, 5] * pts
        r = least_squares(lambda p: s.model(p, pts, gal), p0, bounds=(lo, hi), x_scale=[.1, .1] + ([.1, .1, .3, .2, 20, 1] if gal else []) + [.3, .3] * pts); x, F, Mo = s.model(r.x, pts, gal, True)
        return (x ** 2).sum(), len(x), r.x, F, Mo
    a = go([0, 0], 0, False); print("one point: chi2", a[0].round(0), a[1], a[2].round(3))
    b = min((go([0, 0, -1.24, .43, np.log(r), q, t, n], 0) for r, q, t, n in ((.5, .8, 20, 4), (1, .4, 17, 1), (.7, .6, 100, 2))), key=lambda v: v[0]); print("+ galaxy: chi2", b[0].round(0), b[2].round(3), [[round(mag(f), 2) for f in F[:2]] for F in b[3]])
    c = min((go([0, 0, -1.24, .43, np.log(.5), .8, t, 3], 0 + 0) for t in (0, 90)), key=lambda v: v[0])
    R = []
    for E, N in ((-2.5, -.6), (-1.35, 1.35), (-.46, 1.41), (-3.3, .3), (-1.5, -.8), (.8, -.5)): R.append(go([*b[2], E, N], 1)); print("+ point started at", E, N, "chi2", R[-1][0].round(0), R[-1][2].round(2), [round(mag(F[2]), 2) for F in R[-1][3]])
    d = min(R, key=lambda v: v[0]); T = [go([*d[2], E, N], 2) for E, N in ((-1.35, 1.35), (-2.5, -.6), (-.46, 1.41), (-3.3, .3))]; t = min(T, key=lambda v: v[0]); print("+ two points: chi2", t[0].round(0), t[2].round(2), [[round(mag(f), 2) for f in F[:4]] for F in t[3]])
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; f, ax = plt.subplots(3, 5, figsize=(17, 10))
    for k in range(3):
        for ax_, im in zip(ax[k], (s.D[k], a[4][k][1], b[4][k][1], d[4][k][1], t[4][k][1])): v = (-.05, np.percentile(s.D[k], 99.5)) if im is s.D[k] else (-6, 6); ax_.imshow(im, origin="lower", vmin=v[0], vmax=v[1], cmap="gray" if im is s.D[k] else "RdBu_r"); ax_.plot(s.R + s.fx, s.R + s.fy, "g+"); ax_.plot(s.R + s.fx + 1.24 / .262, s.R + s.fy + .43 / .262, "kx")
    f.tight_layout(); f.savefig(sys.argv[1].replace(".fits", "_fit.png"), dpi=60)
