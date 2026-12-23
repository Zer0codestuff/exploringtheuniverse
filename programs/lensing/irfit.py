"""Hubble F160W: quasar (one or two points) + host + galaxies (Sersic) + further points, fitted to the four dithered flt frames together. Detector frame of the first exposure, 4x oversampled STScI point-spread function.
class Fit(files, ra, dec, half) ; .run(gal=[(E, N)], host=True, pts=[(E, N)...], pair=(sep, pa, share)) -> residual images and parameters (arcsec, relative fluxes)"""
import numpy as np, warnings; warnings.filterwarnings("ignore"); from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import spline_filter, map_coordinates; from scipy.signal import fftconvolve; from scipy.optimize import least_squares; from scipy.special import gammaincinv
H = "data/lensing/qso/hst/"
class Fit:
    def __init__(s, files, ra, de, half=28, psf=H + "STDPSF_F160W.fits"):
        P = fits.open(psf, ignore_missing_end=True)[0].data[4].astype(float); s.P = P; s.B = spline_filter(P); s.h = half; s.D = []; g = (np.arange(-4 * half - 40, 4 * half + 41)) / 4.; s.gy, s.gx = np.meshgrid(g, g, indexing="ij"); s.g0 = g[0]
        for f in files:
            h = fits.open(f); w = WCS(h[1].header, h); x, y = w.all_world2pix([[ra, de]], 0)[0]; x0, y0 = int(round(x)), int(round(y)); k = (slice(y0 - half, y0 + half + 1), slice(x0 - half, x0 + half + 1)); yy, xx = np.mgrid[y0 - half:y0 + half + 1, x0 - half:x0 + half + 1]; d, e, q = h[1].data[k].astype(float), h[2].data[k].astype(float), h[3].data[k]
            c = np.cos(np.radians(de)); a = w.all_world2pix([[ra + 1 / 3600 / c, de], [ra, de + 1 / 3600]], 0) - [x, y]; s.J = a.T      # arcsec (E, N) -> pixel
            m = np.isfinite(d) & (e > 0) & ((q & ~(8192 | 64)) == 0); s.D.append(dict(d=d, e=e, m=m, x=xx - x, y=yy - y))
        s.n = len(files); s.Ji = np.linalg.inv(s.J); s.dx = np.zeros((s.n, 2))
    def pt(s, D, x, y): return map_coordinates(s.B, [50 + 4 * (D["y"] - y), 50 + 4 * (D["x"] - x)], order=3, prefilter=False)
    def sersic(s, x, y, re, n, q, pa):      # re in pixels, pa in the pixel frame; centre handled by 5x5 averaging of the inner cells
        b = gammaincinv(2 * n, .5); c, t = np.cos(pa), np.sin(pa)
        def I(dx, dy): u, v = dx * c + dy * t, -dx * t + dy * c; return np.exp(-b * ((np.sqrt(u * u * q + v * v / q + 1e-6) / re) ** (1 / n) - 1))
        X, Y = s.gx - x, s.gy - y; M = I(X, Y); k = (np.abs(X) < 1.6) & (np.abs(Y) < 1.6); o = (np.arange(7) - 3) / 28.; M[k] = np.mean([[I(X[k] + a, Y[k] + d) for a in o] for d in o], (0, 1)); M = fftconvolve(M, s.P / s.P.sum(), "same"); return spline_filter(M / M.sum() * 16)
    def at(s, C, D, dx): return map_coordinates(C, [4 * (D["y"] - dx[1] - s.g0), 4 * (D["x"] - dx[0] - s.g0)], order=3, prefilter=False)
    def model(s, X, full=False):
        i = 2 * s.n; sh = X[:i].reshape(-1, 2); q0 = [np.zeros(2)]; comp = []
        if s.pair: S, pa, f = s.pair; v = s.J @ (S * np.array([np.sin(np.radians(pa)), np.cos(np.radians(pa))]))
        G = []
        if s.host: G.append(s.sersic(0, 0, *np.exp(X[i:i + 1]), 1.0, 1., 0.)); i += 1
        for _ in range(s.ng): p = X[i:i + 6]; G.append(s.sersic(p[0], p[1], np.exp(p[2]), np.exp(p[3]), 1 / (1 + np.exp(-p[4])), p[5])); i += 6
        pts = [X[i + 2 * j:i + 2 * j + 2] for j in range(s.npt)] + s.fixed; out = []; A = []; Y = []; W = []
        for k, D in enumerate(s.D):
            t = sh[k]; Q = s.pt(D, *t) if not s.pair else (1 - f) * s.pt(D, *(t - f * v)) + f * s.pt(D, *(t + (1 - f) * v)); a = [Q] + [s.at(g, D, t) for g in G] + [s.pt(D, *(t + p)) for p in pts]; bg = [np.ones_like(Q) * (j == k) for j in range(s.n)]; A.append(np.array(a + bg)[:, D["m"]]); Y.append(D["d"][D["m"]]); W.append(1 / np.sqrt(D["e"] ** 2 + (s.pe * s.F0 * Q) ** 2)[D["m"]])
        A, Y, W = np.concatenate(A, 1), np.concatenate(Y), np.concatenate(W); C = np.linalg.inv((A * W ** 2) @ A.T + 1e-12 * np.eye(len(A))); F = C @ (A @ (Y * W ** 2)); r = (Y - F @ A) * W
        if not full: return r
        return r, F, np.sqrt(np.diag(C)), A
    def run(s, gal=(), host=True, pts=(), pair=None, fixed=(), pe=.03, X0=None):
        s.pair, s.host, s.ng, s.npt, s.fixed, s.pe = pair, host, len(gal), len(pts), [s.J @ np.array(p) for p in fixed], pe; D = s.D[0]; s.F0 = D["d"][s.h - 2:s.h + 3, s.h - 2:s.h + 3].sum() * 1.3
        X = [*s.dx.ravel()] + ([np.log(3.)] if host else []); lo = [-3] * (2 * s.n) + ([np.log(.8)] if host else []); hi = [3] * (2 * s.n) + ([np.log(12)] if host else [])
        for g in gal: p = s.J @ np.array(g); X += [*p, np.log(3.), np.log(2.), 1., .5]; lo += [p[0] - 3, p[1] - 3, np.log(.3), np.log(.5), -2, -4]; hi += [p[0] + 3, p[1] + 3, np.log(25), np.log(6), 5, 4]
        for g in pts: p = s.J @ np.array(g); X += [*p]; lo += [p[0] - 2.5, p[1] - 2.5]; hi += [p[0] + 2.5, p[1] + 2.5]
        R = least_squares(s.model, X if X0 is None else X0, bounds=(lo, hi), x_scale="jac", max_nfev=60); r, F, eF, A = s.model(R.x, True); s.X = R.x; s.F, s.eF, s.r = F, eF, r; s.chi, s.dof = (r ** 2).sum(), len(r) - len(X) - len(F); C = np.linalg.pinv(R.jac.T @ R.jac) * max(1, s.chi / s.dof); s.eX = np.sqrt(np.diag(C)); return s
    def maps(s, keep=1):      # residual (and data) averaged on the sky grid, N up E left, 0.064 arcsec; everything but the first `keep` components can be left in
        g = np.arange(-3.2, 3.21, .064); E, N = np.meshgrid(g[::-1], g); O = []; i = 0
        for which in ("d", "r"):
            t = 0; i = 0
            for k, D in enumerate(s.D):
                z = np.zeros_like(D["d"]); n = D["m"].sum(); z[D["m"]] = D["d"][D["m"]] if which == "d" else s.r[i:i + n] * 1.; i += n; p = np.einsum("ab,bij->aij", s.J, np.array([E, N])) + s.X[2 * k:2 * k + 2][:, None, None]; t = t + map_coordinates(z, [p[1] + s.h + (0 - D["y"][s.h, s.h]), p[0] + s.h - D["x"][s.h, s.h]], order=1)
            O.append(t / s.n)
        return g, O
