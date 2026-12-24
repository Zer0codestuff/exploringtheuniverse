"""Swift UVOT images of 312030271703261440 and its wide white dwarf: two point sources at fixed Gaia separation, field offset free, PSF = Moffat with free width. Fluxes in counts/s and AB magnitudes (UVOT zero points)."""
import sys, numpy as np, warnings; warnings.simplefilter('ignore'); from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares; D = 'data/planets/hv/swift/'
ZP = dict(uuu=(19.36, 'U'), uw2=(19.11, 'UVW2'))      # AB zero points, Breeveld et al. 2011
P = np.array([[13.450294909, 29.704850467, 49.48, 1.81], [13.44848, 29.70439, 49.64, .63]])
for f in ('sw00047961002uuu', 'sw00082382001uw2'):
    H = fits.open(D + f + '_sk.img'); E = fits.open(D + f + '_ex.img.gz'); zp, nm = ZP[f[-3:]]
    for i in range(1, len(H)):
        h = H[i].header; w = WCS(h); mjd = h.get('TSTART', 0) / 86400 + 51910; y = 2000 + (mjd - 51544.5) / 365.25; p = P.copy(); p[:, 1] += (y - 2017.5) * P[:, 3] / 3.6e6; p[:, 0] += (y - 2017.5) * P[:, 2] / 3.6e6 / np.cos(np.radians(p[:, 1])); x, yy = w.all_world2pix(p[:, 0], p[:, 1], 0); sc = abs(h['CDELT2']) * 3600; n = int(18 / sc); cx, cy = int(x.mean()), int(yy.mean())
        if not (n < cx < h['NAXIS1'] - n and n < cy < h['NAXIS2'] - n): print(f, i, 'outside'); continue
        a = H[i].data[cy - n:cy + n + 1, cx - n:cx + n + 1].astype(float); ex = E[min(i, len(E) - 1)].data[cy - n:cy + n + 1, cx - n:cx + n + 1].astype(float); Y, X = np.mgrid[cy - n:cy + n + 1, cx - n:cx + n + 1]
        def psf(x0, y0, fw, b=3.5): al = fw / 2 / np.sqrt(2 ** (1 / b) - 1); return (b - 1) / np.pi / al ** 2 * (1 + ((X - x0) ** 2 + (Y - y0) ** 2) / al ** 2) ** -b
        def mod(q): return ex.max() * (q[0] * psf(x[0] + q[3], yy[0] + q[4], q[5]) + q[1] * psf(x[1] + q[3], yy[1] + q[4], q[5]) + q[2]) * ex / ex.max()
        def dev(q): m = np.maximum(mod(q), 1e-6); return np.sign(a - m) * np.sqrt(2 * np.maximum(m - a + np.where(a > 0, a * np.log(np.maximum(a, 1e-9) / m), 0), 0)).ravel() if False else (np.sign(a - m) * np.sqrt(2 * np.maximum(m - a + np.where(a > 0, a * np.log(np.maximum(a, 1e-9) / m), 0), 0))).ravel()
        r = least_squares(dev, [1., 1., 1e-3, 0, 0, 2.6 / sc], bounds=([0, 0, 0, -4 / sc, -4 / sc, 1.8 / sc], [500, 500, 5, 4 / sc, 4 / sc, 4 / sc]), x_scale=[.5, .5, 1e-3, .5, .5, .5]); C = np.linalg.inv(r.jac.T @ r.jac); e = np.sqrt(np.diag(C)); q = r.x
        print(nm, 'exposure %.0f s (at the star %.0f) epoch %.2f pixel %.2f arcsec | red dwarf %.2f +- %.2f, white dwarf %.2f +- %.2f counts/s | AB %.2f +- %.2f, %.2f +- %.2f | difference %.2f | shift %.1f %.1f arcsec, FWHM %.1f, chi2 %.0f of %d' % (h.get('EXPOSURE', 0), np.median(ex), y, sc, q[0], e[0], q[1], e[1], zp - 2.5 * np.log10(q[0]), 1.086 * e[0] / q[0], zp - 2.5 * np.log10(q[1]), 1.086 * e[1] / q[1], -2.5 * np.log10(q[0] / q[1]), q[3] * sc, q[4] * sc, q[5] * sc, 2 * r.cost, a.size))
        g = np.array([a[np.hypot(X - x[k] - q[3], Y - yy[k] - q[4]) < 3 / sc].sum() for k in (0, 1)]); print('   raw counts within 3 arcsec:', g)
