"""Second object next to a quasar pair in a ground image: pair + one or two free points, limits by injected points.
usage: ptonly.py <ra> <dec> <pairE> <pairN> <share> <files...>  (KiDS/VIKING/PS1/Legacy stacks rescaled first with scale=<factor>,<zp>)"""
import sys; sys.path[:0] = [".", "programs/lensing"]; import os, numpy as np, warnings; warnings.simplefilter("ignore"); from astropy.io import fits; import cfhtfit as C
ra, de = map(float, sys.argv[1:3]); pair = (float(sys.argv[3]) / 1000, float(sys.argv[4]) / 1000, float(sys.argv[5])); A = sys.argv[6:]; sc = [a for a in A if a.startswith("scale=")]; F = [a for a in A if not a.startswith("scale=")]
if sc:
    k, zp = map(float, sc[0][6:].split(",")); G = []
    for f in F:
        h = [x for x in fits.open(f) if x.data is not None and x.data.ndim == 2][0]; o = fits.PrimaryHDU((np.nan_to_num(h.data) * k).astype("f4"), h.header); o.header["GAIN"] = 1e9; o.header["PHOT_C0"] = zp; o.header["EXPTIME"] = 1.; g = f.replace(".fits", "_s.fts"); o.writeto(g, overwrite=True); G.append(g)
    F = G
for f in F:
    try: fr = C.setup(ra, de, [f])[0]
    except Exception as e: print(f, "failed", repr(e)[:100]); continue
    a = C.fit([fr], 0, pair, list(fr.dast), False); res = a["out"][0]["res"]; E, N = np.einsum("ij,jkl", fr.Ji, np.array([C.xx - fr.fx, C.yy - fr.fy])); E, N = E - a["x"][0], N - a["x"][1]; sc_ = a["chi2"] / a["n"]
    print(f"\n{f.split('/')[-1]} fwhm {fr.fwhm:.2f} stars {fr.ns} quasar mag {a['out'][0]['mag'][0]:.2f} chi2 {a['chi2']:.0f}/{a['n']} offset from the stars' frame {a['x'] - fr.dast}")
    T = []
    for rr in (.4, .7, 1., 1.4, 1.9, 2.5):
        for t in np.arange(0, 360, 45): T.append((rr * np.sin(np.radians(t)), rr * np.cos(np.radians(t))))
    R = sorted((C.fit([fr], 1, pair, [*a["x"], *t], False) for t in T[::3]), key=lambda v: v["chi2"]); b = R[0]; o = b["out"][0]; print("  best second point E,N", b["x"][2:4].round(2), "mag %.2f" % o["mag"][1], "share %.4f" % (o["c"][1] / o["c"][0]), "chi2 gain %.0f" % (a["chi2"] - b["chi2"]))
    L = {}
    for r_ in (.5, .8, 1.2, 1.8): # forced fluxes on a ring: scatter = sensitivity
        v = [C.solve([fr], [*a["x"], r_ * np.sin(t), r_ * np.cos(t)], 1, pair, False, True)[1][0] for t in np.arange(0, 6.28, .4)]; q = np.array([x["c"][1] / x["c"][0] for x in v]); L[r_] = (np.median(q).round(4), q.max().round(4))
    print("  forced point on rings (radius: median, max share):", L)
