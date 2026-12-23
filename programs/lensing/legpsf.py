"""Empirical point-spread function of a Legacy Surveys coadd from Gaia stars in the field. usage: legpsf.py <name> <ra> <dec> [layer]"""
import sys; sys.path.insert(0, "."); import numpy as np, requests, os; from astropy.io import fits; from astropy.wcs import WCS; from gdr4 import tap
nm, ra, de = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); lay = sys.argv[4] if len(sys.argv) > 4 else "ls-dr9"; D = "data/lensing/qso/cut/"; f = f"{D}{nm}_{lay}_wide.fits"
if not os.path.exists(f): r = requests.get(f"https://www.legacysurvey.org/viewer/cutout.fits?ra={ra}&dec={de}&layer={lay}&pixscale=0.262&size=1000&bands=grz", timeout=200); r.raise_for_status(); open(f, "wb").write(r.content)
h = fits.open(f)[0]; w = WCS(h.header).celestial; g = tap.tap(f"select source_id, ra, dec, pmra, pmdec, phot_g_mean_mag as gmag, bp_rp, ruwe from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.052))")
x, y = w.all_world2pix(g.ra - g.pmra.fillna(0) * 0 / 3.6e6, g.dec, 0); R = 20; P = []; print(len(g), "stars")
for k in range(3):
    S = []
    for i in range(len(g)):
        if not (16.3 if k else 16.0) < g.gmag[i] < 19.6 or np.hypot(x[i] - x, y[i] - y)[np.arange(len(g)) != i].min() < 28 or np.hypot(g.ra[i] - ra, g.dec[i] - de) < 1e-3: continue
        a, b = int(round(x[i])), int(round(y[i]))
        if min(a, b) < R + 3 or max(a, b) > 999 - R - 3: continue
        t = h.data[k, b - R:b + R + 1, a - R:a + R + 1].astype(float)
        if not np.isfinite(t).all() or (t == 0).mean() > .2: continue
        yy, xx = np.mgrid[-R:R + 1, -R:R + 1]; rr = np.hypot(xx, yy); t = t - np.median(t[rr > 16]); 
        cx, cy = 0., 0.
        for _ in range(8): W = np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / 2 / 2.5 ** 2) * t; cx += 2 * ((W * xx).sum() / W.sum() - cx) * .8; cy += 2 * ((W * yy).sum() / W.sum() - cy) * .8
        ky, kx = np.fft.fftfreq(2 * R + 1)[:, None], np.fft.fftfreq(2 * R + 1)[None]; u = np.fft.ifft2(np.fft.fft2(t) * np.exp(2j * np.pi * (kx * cx + ky * cy))).real; F = u[rr < 12].sum()
        if F > 0: S.append((u / F, F, g.gmag[i], cx - (x[i] - a), cy - (y[i] - b)))
    U = np.array([s[0] for s in S]); m = np.median(U, 0); q = np.array([np.abs(u - m).sum() for u in U]); k_ = q < 1.6 * np.median(q); W = np.array([s[1] for s in S])[k_]; p = np.average(np.clip(U[k_], m - .003, m + .003), 0, np.minimum(W, 40)); p[rr > 17] = 0; p /= p.sum(); P.append(p)
    c = 2 * np.sqrt((p > p.max() / 2).sum() / np.pi) * .262; print("grz"[k], "stars", k_.sum(), "of", len(U), "fwhm", round(c, 2), "scatter of shape in core", np.round(np.std(U[k_], 0)[rr < 3].mean() / m[rr < 3].mean(), 3), "centre offset E,N mas", np.round([-262 * np.median([s[3] for s in S]), 262 * np.median([s[4] for s in S])], 0))
fits.HDUList([fits.PrimaryHDU(np.array(P))]).writeto(f"{D}{nm}_{lay}_psf.fits", overwrite=True)
