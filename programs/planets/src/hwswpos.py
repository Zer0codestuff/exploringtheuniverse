"""Place of the light at 200 nm and in U: the red dwarf's source and the wide white dwarf fitted with separate positions; separation against Gaia moved to the date of the image"""
import sys; sys.path.insert(0, 'nodes/heavy-white-dwarf-beside-red-dwarf'); import light as L, numpy as np; from scipy.optimize import least_squares
for s in L.swift():
    a = s['image']; n = (a.shape[0] - 1) // 2; Y, X = np.mgrid[:a.shape[0], :a.shape[1]]; x, y, sc = s['x'], s['y'], s['scale']
    def psf(x0, y0, fw, b=3.5): al = fw / 2 / np.sqrt(2 ** (1 / b) - 1); return (b - 1) / np.pi / al ** 2 * (1 + ((X - x0) ** 2 + (Y - y0) ** 2) / al ** 2) ** -b
    def dev(q): m = np.maximum(q[0] * psf(x[0] + q[3], y[0] + q[4], q[5]) + q[1] * psf(x[1] + q[6], y[1] + q[7], q[5]) + q[2], 1e-6); return (np.sign(a - m) * np.sqrt(2 * np.maximum(m - a + np.where(a > 0, a * np.log(np.maximum(a, 1e-9) / m), 0), 0))).ravel()
    A = a.sum() / 2; r = least_squares(dev, [A, A, a.min() + .1, 0, 0, 2.6 / sc, 0, 0], x_scale=[A / 10, A / 10, .1, .2, .2, .2, .2, .2]); c = np.sqrt(np.diag(np.linalg.inv(r.jac.T @ r.jac))); print(s['band'], round(s['year'], 2), 'counts %.0f %.0f' % tuple(r.x[:2]), 'shift of the red dwarf source relative to the wide star, minus Gaia: x %.3f y %.3f arcsec, errors %.3f %.3f' % ((r.x[3] - r.x[6]) * sc, (r.x[4] - r.x[7]) * sc, np.hypot(c[3], c[6]) * sc, np.hypot(c[4], c[7]) * sc))
