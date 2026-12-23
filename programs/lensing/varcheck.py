"""Did quasar, images 3 and 4 and galaxy change between the CFHT and the Legacy r image? Zero points from field stars; dates of the exposures; Gaia G at these dates."""
import sys; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, pandas as pd, requests, warnings; warnings.simplefilter("ignore"); from astropy.io import fits; from astropy.wcs import WCS; from gdr4 import tap, epochs
import cfhtfit as C; ra, de = 232.194744, 36.630981; D = "data/lensing/qso/cadc/j1528w/"
g = tap.tap(f"select source_id, ra, dec, phot_g_mean_mag as gmag, bp_rp from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.13)) and phot_g_mean_mag < 20.9")
def ap(f, rad):
    o = {}
    for h in fits.open(f):
        if h.data is None or h.data.ndim != 2: continue
        w = WCS(h.header); x, y = w.all_world2pix(g.ra, g.dec, 0); p = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600; zp = float(h.header.get("PHOT_C0", 26.3)) + 2.5 * np.log10(float(h.header["EXPTIME"]))
        for i in range(len(g)):
            a, b, n = int(round(x[i])), int(round(y[i])), int(12 / p)
            if min(a, b) < n + 1 or a > h.data.shape[1] - n - 2 or b > h.data.shape[0] - n - 2 or not 17.3 < g.gmag[i] < 20.3 or np.hypot(x - x[i], y - y[i])[np.arange(len(g)) != i].min() * p < 9: continue
            t = h.data[b - n:b + n + 1, a - n:a + n + 1].astype(float); Y, X = np.mgrid[-n:n + 1, -n:n + 1]; r = np.hypot(X - (x[i] - a), Y - (y[i] - b)) * p
            if (t == 0).mean() > .02 or t.max() > 45000: continue
            F = (t - np.median(t[(r > 7) & (r < 11)]))[r < rad].sum(); o[g.source_id[i]] = zp - 2.5 * np.log10(max(F, 1e-3))
    return pd.Series(o)
L = ap(D + "legacy_r.fits", 4.)
for f in ("2159332p", "2159191p"):
    d = pd.concat([L, ap(D + f + ".fits", 4.)], axis=1, keys=["L", "C"]).dropna(); d["c"] = g.set_index("source_id").bp_rp.reindex(d.index); d = d[np.isfinite(d.c)]; q = d.L - d.C; k = np.abs(q - q.median()) < .15; c = np.polyfit(d.c[k] - 1.2, q[k], 1); print(f, "stars", k.sum(), "Legacy - CFHT zero point %.3f +- %.3f at BP-RP 1.2, slope %.3f" % (c[1], q[k].std() / k.sum() ** .5, c[0]))
r = requests.get(f"https://www.legacysurvey.org/viewer/exposures/?ra={ra}&dec={de}&layer=ls-dr9", timeout=90).text; import re; t = re.sub("<[^>]+>", " ", r); print(re.findall(r"\b(?:r|g|z)\b\s+\S*\s*[^\n]{0,120}20\d\d-\d\d-\d\d", t)[:12]); print(sorted(set(re.findall(r"20\d\d-\d\d-\d\d", t))))
open("data/lensing/qso/cut/exp1528.txt", "w").write(t)
