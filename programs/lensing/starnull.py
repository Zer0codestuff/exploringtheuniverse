"""Null for images 3 and 4: every Gaia star of similar brightness on the CFHT r chips gets the same treatment (star + two free points).
Counts how many have two extra points of the measured signal within 2 arcsec. Also the density of sources of that brightness."""
import sys; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, warnings; warnings.simplefilter("ignore"); import cfhtfit as C; from gdr4 import tap; from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares
ra, de = 232.194744, 36.630981; D = "data/lensing/qso/cadc/j1528w/"; W = [D + f for f in ("2159332p.fits", "2159191p.fits")]
st = tap.tap(f"select source_id, ra, dec, phot_g_mean_mag as gmag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.13)) and phot_g_mean_mag < 20.9")
R = []
for f in W:
    for s in st[(st.gmag > 17.8) & (st.gmag < 20.8)].itertuples():
        if np.hypot((s.ra - ra) * .8, s.dec - de) < 1e-3: continue
        try: fr = C.Frame(f, s.ra, s.dec, st)
        except Exception: continue
        if fr.D.max() > 45000 or fr.ns < 6 or not np.isfinite(fr.P).all() or not np.isfinite(fr.D).all() or (fr.D == -fr.sky).any(): continue
        a = C.fit([fr], 0, (0, 0, 0.), list(fr.dast), False); res = a["out"][0]["res"]; E, N = np.einsum("ij,jkl", fr.Ji, np.array([C.xx - fr.fx, C.yy - fr.fy])); E, N = E - a["x"][0], N - a["x"][1]; r = np.hypot(E, N)
        from scipy.ndimage import gaussian_filter; g = gaussian_filter(res, 1.2); X = []
        for _ in range(2): q = np.where((r > .7) & (r < 2.) & np.all([np.hypot(E - x, N - y) > .7 for x, y in X] or [r > 0], 0), g, -9); k = np.unravel_index(q.argmax(), q.shape); X.append((E[k], N[k]))
        b = C.fit([fr], 2, (0, 0, 0.), [*a["x"], *X[0], *X[1]], False); o = b["out"][0]; sn = o["c"][1:3] / o["ec"][1:3]; rr = [np.hypot(*b["x"][2 + 2 * i:4 + 2 * i]) for i in (0, 1)]; ok = [.6 < q < 2.2 for q in rr]
        R.append((fr.name, s.source_id, s.gmag, o["mag"][0], *(sn * ok), *o["mag"][1:3], *rr, b["chi2"] / b["n"])); print(fr.name, s.source_id, round(s.gmag, 2), "S/N of two points", np.round(sn, 1), "r", np.round(rr, 2), "mag", np.round(o["mag"][1:3], 2), flush=True)
R = np.array([r[4:6] for r in R]); lo = R.min(1); print("star tests", len(R), "both points S/N > 11:", (lo > 11).sum(), "> 5:", (lo > 5).sum(), "one point > 11:", (R.max(1) > 11).sum(), "largest weaker S/N", lo.max().round(1))
# density of sources down to r 23.7 on the better frame
from scipy.ndimage import label, gaussian_filter, median_filter
for h in fits.open(W[0]):
    if h.data is None or h.data.ndim != 2: continue
    d = h.data.astype(float); zp = float(h.header["PHOT_C0"]) + 2.5 * np.log10(float(h.header["EXPTIME"])); b = median_filter(d[::8, ::8], 13).repeat(8, 0).repeat(8, 1)[:d.shape[0], :d.shape[1]]; b = b if b.shape == d.shape else np.median(d); g = gaussian_filter(d - b, 1.3); from scipy.ndimage import maximum_filter
    fr = C.Frame(W[0], ra, de, st); pk = gaussian_filter(fr.P, 1.3).max(); pkm = (g == maximum_filter(g, 7)) & (g > 10 ** (-.4 * (23.7 - zp)) * pk); A = d.size * .185 ** 2 / 3600; n = pkm.sum(); lam = n / A / 3600 * np.pi * 2 ** 2; print("sources r < 23.7:", n, "in", round(A, 1), "sq arcmin; expected within 2 arcsec", round(lam, 4), "chance of two or more", round(1 - np.exp(-lam) * (1 + lam), 6))
