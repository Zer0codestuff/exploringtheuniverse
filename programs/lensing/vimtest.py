"""Deflection against a brightening neighbour: vimtest.py source_id ... Models, all with 5 astrometric terms and one common lens light curve or its own free shape:
L   point lens, no blend (deflection tied to light curve)      V  light curve amplified blend at a free offset, no deflection
F   photocentre shift = offset vector x observed flux excess (any variable neighbour, shape taken from the light curve itself, 2 free numbers)
P   lens deflection only, light curve ignored. Prints 2 ln L of the astrometry and light curve, visit-merged."""
import sys, os, numpy as np
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import nestA, ofit, mc
for sid in sys.argv[1:]:
    D, S, m = nestA.setup(sid); f = {n: ofit.fit(D, S, g, m, mode=k) for n, g, k in (("L", 1, 1.), ("V", 0, 0.), ("LV", 1, 0.), ("Lum", 1, 3.), ("0", 0, 1.))}
    for n, p in f.items(): print(n, "chi2 %.1f  phot %.1f  astr %.1f | t0 %.2f tE %.3f u0 %.2f piE %.3f thE %.2f+-%.2f fs %.3f vim %.1f %.1f" % tuple(p[k] for k in "chi2 cg ca t0 tE u0 piE thE ethE gs vimE vimN".split()), "n", p["nG"], p["nA"])
    t, sn, c, *_ = D["V"]; W, X, y = D["W"], D["X"], D["y"]; tg, fg, wg = D["G"][:3]; k = m["g"]; tg, fg = tg[k], fg[k] / np.median(fg[k])
    e = np.array([np.median(fg[np.abs(tg - a) < .012]) if (np.abs(tg - a) < .012).any() else np.nan for a in t]) - 1; e = np.where(np.isfinite(e), e, 0)
    def chi(Z): x, *_ = np.linalg.lstsq((Z * W).T, y * W, rcond=None); return (((y - x @ Z) * W) ** 2).sum(), x
    a, _ = chi(X); b, x = chi(np.vstack([X, sn * e, c * e])); print("F  astr no shift %.1f -> observed flux excess x offset %.1f, offset %.1f %.1f mas" % (a, b, x[5], x[6]))
    from refine import lens_vec
    q = f["L"]["q"]; z = np.empty(len(t)); d = np.empty(len(t)); lens_vec(q, *D["V"], len(t), z, d); b, x = chi(np.vstack([X, z])); print("   lens column with light-curve-driven shape %.1f, theta_E %.2f" % (b, x[5]))
