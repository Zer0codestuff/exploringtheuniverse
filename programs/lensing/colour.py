"""Brightness of the lens images in other bands at the fixed CFHT r positions: CFHT u exposures and Legacy Surveys g, r, z coadds.
Null: the same two-point forced fit with the two points turned around the quasar and around the galaxy. usage: colour.py"""
import sys; sys.path[:0] = [".", "programs/lensing"]; import os, glob, numpy as np, requests, warnings; warnings.simplefilter("ignore"); from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares; import cfhtfit as C, pandas as pd
ra, de = 232.194744, 36.630981; pair = (-.0398, -.0704, .48); D = "data/lensing/qso/cadc/j1528w/"; X0 = np.load("data/lensing/qso/cadc/cfhtfit.npy", allow_pickle=True).item()[2]["x"][4:]
L = pd.read_csv("data/lensing/qso/cadc/j1528/list.csv")
for u in L[L.b.str.startswith("u")].uri:
    f = D + u.split("/")[-1].replace(".fz", "")
    if not os.path.exists(f): r = requests.get("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync", params={"ID": u, "CIRCLE": f"{ra} {de} 0.09"}, timeout=300); r.raise_for_status(); open(f, "wb").write(r.content)
W = fits.open("data/lensing/qso/cut/j1528_ls-dr9_wide.fits")[0]; hw = WCS(W.header).celestial.to_header()
for k, b in enumerate("grz"):
    h = fits.PrimaryHDU((W.data[k] * 1000).astype("f4"), hw); h.header["GAIN"] = 1e9; h.header["EXPTIME"] = 1.; h.header["PHOT_C0"] = 30.; h.writeto(D + f"legacy_{b}.fits", overwrite=True)
def forced(fr, X):
    """Free: frame offset (E, N) and fluxes. Weighted mean over frames of fluxes on the scale of zero point 27."""
    F, V, off, c2 = [], [], [], []
    for f in fr:
        r = least_squares(lambda o: C.solve([f], [*o, *X], 2, pair), f.off, x_scale=.03); o, out = C.solve([f], [*r.x, *X], 2, pair, True, True); s = 10 ** (-.4 * (f.zp - 27)); F.append(out[0]["c"][:4] * s); V.append(np.sqrt((o ** 2).mean()) * out[0]["ec"][:4] * s); off.append(r.x); c2.append((o ** 2).mean())
    F, V = np.array(F), np.array(V); w = 1 / V ** 2; return (F * w).sum(0) / w.sum(0), w.sum(0) ** -.5, off, c2, F, V
def turn(X, a, c):
    Y = np.array(X, float); t = np.radians(a)
    for i in (6, 8): d = Y[i:i + 2] - c; Y[i:i + 2] = c + [d[0] * np.cos(t) - d[1] * np.sin(t), d[0] * np.sin(t) + d[1] * np.cos(t)]
    return Y
if __name__ == "__main__":
    out = {}
    for b, files in (("r", ["2159332p", "2159191p"]), ("u", sorted(os.path.basename(f)[:-5] for f in glob.glob(D + "2[25]*p.fits") if os.path.basename(f)[:2] in ("22", "25"))), ("Lg", ["legacy_g"]), ("Lr", ["legacy_r"]), ("Lz", ["legacy_z"])):
        fr = []
        for f in files:
            try: fr += C.setup(ra, de, [D + f + ".fits"])
            except Exception as e: print(f, "skipped", str(e)[:60])
        for f in fr: f.off = f.dast if b in "ru" else np.zeros(2)
        F, E, off, c2, f1, v1 = forced(fr, X0); N = []
        for c in ((0, 0), X0[:2]):
            for a in range(60, 301, 20):
                Y = turn(X0, a, np.array(c))
                if min(np.hypot(*(Y[6:8] - q)) for q in ((0, 0), X0[:2], X0[6:8], X0[8:10])) < .45 or min(np.hypot(*(Y[8:10] - q)) for q in ((0, 0), X0[:2], X0[6:8], X0[8:10])) < .45: continue
                n = forced(fr, Y); N += list(n[0][2:])
        N = np.array(N); m = lambda f: round(27 - 2.5 * np.log10(max(f, 1e-9)), 2); print(f"\n{b}: frames {len(fr)} fwhm {[round(f.fwhm, 2) for f in fr]} chi2/n {np.round(np.mean(c2), 2)} offset {np.round(np.mean(off, 0), 3)}"); print("  mags quasar, galaxy, 3, 4:", [m(f) for f in F], "flux/pair 3, 4: %.4f +- %.4f, %.4f +- %.4f" % (F[2] / F[0], E[2] / F[0], F[3] / F[0], E[3] / F[0]), "galaxy/pair %.3f" % (F[1] / F[0]))
        print(f"  empty turned positions ({len(N)}): flux/pair median {np.median(N) / F[0]:.4f}, 84% {np.percentile(N, 84) / F[0]:.4f}, max {N.max() / F[0]:.4f}"); out[b] = (F, E, N)
    np.save("data/lensing/qso/cadc/colour.npy", out, allow_pickle=True)
