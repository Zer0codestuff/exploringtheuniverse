"""CFHT MegaCam frames of a lens candidate: quasar pair (Gaia offsets) + Sersic galaxy + further point images; PSF from Gaia stars of the same chip.
usage: cfhtfit.py <ra> <dec> <pair E mas> <pair N mas> <share B> <frame.fits> [...]"""
import sys; sys.path[:0] = [".", "programs/lensing"]; import warnings; warnings.simplefilter("ignore"); import numpy as np; from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares, nnls; from scipy.signal import fftconvolve; from gdr4 import tap
R = 18; yy, xx = np.mgrid[-R:R + 1, -R:R + 1]; ky, kx = np.fft.fftfreq(2 * R + 1)[:, None], np.fft.fftfreq(2 * R + 1)[None]
shift = lambda F, x, y: np.fft.ifft2(F * np.exp(-2j * np.pi * (kx * x + ky * y))).real
class Frame:
    def __init__(s, f, ra, de, stars, rmax=4.0):
        for h in fits.open(f):
            if h.data is None or h.data.ndim != 2: continue
            w = WCS(h.header); x, y = map(float, w.all_world2pix(ra, de, 0))
            if R + 8 < x < h.data.shape[1] - R - 8 and R + 8 < y < h.data.shape[0] - R - 8: break
        else: raise ValueError("position not on frame")
        s.name = f.split("/")[-1][:8]; s.h = h; d = h.data.astype(float); s.w = w; s.a, s.b = int(round(x)), int(round(y)); s.fx, s.fy = x - s.a, y - s.b
        e = 1 / 3600; c = np.cos(np.radians(de)); X = np.array(w.all_world2pix([ra, ra + e / c, ra], [de, de, de + e], 0)); s.J = np.array([X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]]).T   # pixels per arcsec (east, north)
        g = float(h.header.get("GAIN", 1.6)); sx, sy = w.all_world2pix(stars.ra, stars.dec, 0); S = []; s.sat = float(h.header.get("SATURATE", 60000))
        for i in range(len(stars)):
            a, b = int(round(sx[i])), int(round(sy[i]))
            if not (17.3 < stars.gmag[i] < 20.7) or np.hypot(sx - sx[i], sy - sy[i])[np.arange(len(sx)) != i].min() < 30 or np.hypot(a - s.a, b - s.b) < 40 or min(a, b) < R + 2 or a > d.shape[1] - R - 3 or b > d.shape[0] - R - 3 or np.hypot(a - s.a, b - s.b) > 1300: continue
            t = d[b - R:b + R + 1, a - R:a + R + 1]; r = np.hypot(xx, yy)
            if not np.isfinite(t).all() or t.max() > 45000: continue
            t = t - np.median(t[r > 14]); cx = cy = 0.
            for _ in range(12): W = np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / 2 / 1.7 ** 2) * t; cx += 1.5 * ((W * xx).sum() / W.sum() - cx); cy += 1.5 * ((W * yy).sum() / W.sum() - cy)
            u = shift(np.fft.fft2(t), -cx, -cy); F = u[r < 10].sum(); S.append((u / F, F, cx - (sx[i] - a), cy - (sy[i] - b)))
        U = np.array([v[0] for v in S]); m = np.median(U, 0); q = np.abs(U - m)[:, np.hypot(xx, yy) < 6].sum(1); k = q < 1.8 * np.median(q); W = np.array([min(v[1], 6e5) for v in S]); r = np.hypot(xx, yy)
        P = np.average(np.clip(U[k], m - .004, m + .004), 0, W[k]); P[r > 15] = 0; s.P = P / P.sum(); s.FP = np.fft.fft2(np.fft.ifftshift(s.P)); s.ns = int(k.sum()); s.mism = np.sqrt(np.mean([((u - s.P)[r < 4] ** 2).sum() / (s.P[r < 4] ** 2).sum() for u, kk, ww in zip(U, k, W) if kk and ww > 1e5] or [4e-4]))
        s.fwhm = 2 * np.sqrt((s.P > s.P.max() / 2).sum() / np.pi) / np.sqrt(abs(np.linalg.det(s.J))); s.ast = np.linalg.solve(s.J, np.array([[v[2], v[3]] for v in S])[k].T).T; s.dast = np.median(s.ast, 0); s.east = 1.4826 * np.median(np.abs(s.ast - s.dast), 0) / np.sqrt(k.sum())
        D = d[s.b - R:s.b + R + 1, s.a - R:s.a + R + 1]; ring = d[s.b - 90:s.b + 91, s.a - 90:s.a + 91]; s.sky = np.median(ring); s.sd = 1.4826 * np.median(np.abs(ring[ring < s.sky] - s.sky)); s.D = D - s.sky
        s.e = np.sqrt(s.sd ** 2 + np.maximum(s.D, 0) / g + (.015 * np.maximum(s.D, 0)) ** 2); s.zp = float(h.header.get("PHOT_C0", 26.3)) + 2.5 * np.log10(float(h.header.get("EXPTIME", 1)))
        Ji = np.linalg.inv(s.J); s.O = 3; q = (np.arange((2 * R + 1) * s.O) - (s.O - 1) / 2) / s.O - R; XX, YY = np.meshgrid(q, q); s.XX, s.YY, s.Ji = XX, YY, Ji; E, N = np.einsum("ij,jkl", Ji, np.array([xx - s.fx, yy - s.fy])); s.m = np.hypot(E, N) < rmax
    def pt(s, E, N): x, y = s.J @ [E, N]; return shift(s.FP, x + s.fx, y + s.fy) * 1.0 if 0 else np.fft.ifft2(np.fft.fft2(s.P) * np.exp(-2j * np.pi * (kx * (x + s.fx) + ky * (y + s.fy)))).real
    def gal(s, E, N, re, q, pa, n):
        e, m = np.einsum("ij,jkl", s.Ji, np.array([s.XX - s.fx, s.YY - s.fy])); e = e - E; m = m - N; t = np.radians(pa); u, v = e * np.sin(t) + m * np.cos(t), e * np.cos(t) - m * np.sin(t); r = np.sqrt(q * u * u + v * v / q); b = 2 * n - 1 / 3 + .009876 / n
        I = np.exp(-b * (np.maximum(r, .015) / re) ** (1 / n)); k = 2 * R + 1; I = I.reshape(k, s.O, k, s.O).mean((1, 3)); return fftconvolve(I / I.sum(), s.P, "same")
def solve(fr, p, npt, pair, gal=True, full=False):
    """p = per frame offset (E, N), then galaxy (E, N, ln re, q, pa, n) and extra points, all relative to the light centre of the quasar pair."""
    j = 2 * len(fr); G = p[j:j + 6] if gal else None; X = p[j + 6 * gal:]; O, out = [], []
    for i, f in enumerate(fr):
        e0, n0 = p[2 * i], p[2 * i + 1]; E, N, s = pair; A = [(1 - s) * f.pt(e0 - s * E, n0 - s * N) + s * f.pt(e0 + (1 - s) * E, n0 + (1 - s) * N)] + ([f.gal(e0 + G[0], n0 + G[1], np.exp(G[2]), G[3], G[4], G[5])] if gal else []) + [f.pt(e0 + X[2 * k], n0 + X[2 * k + 1]) for k in range(npt)] + [np.ones_like(f.D), -np.ones_like(f.D)]
        M = np.array([a.ravel() for a in A]).T; m = f.m.ravel(); W = 1 / f.e.ravel(); c, _ = nnls((M * W[:, None])[m], (f.D.ravel() * W)[m]); r = (f.D.ravel() - M @ c) * W; O.append(r[m])
        if full: V = np.linalg.pinv((M[:, :-1] * W[:, None])[m].T @ (M[:, :-1] * W[:, None])[m]); out.append(dict(c=c, ec=np.sqrt(np.diag(V)), res=r.reshape(f.D.shape), M=M, mag=f.zp - 2.5 * np.log10(np.maximum(c[:-2], 1e-3))))
    return (np.concatenate(O), out) if full else np.concatenate(O)
LO, HI = [-2.2, -.6, np.log(.03), .2, -400, .4], [-.2, 1.4, np.log(3.), 1, 400, 6.5]
def fit(fr, npt, pair, x0, gal=True):
    n = 2 * len(fr); lo, hi = [-.8] * n + (LO if gal else []) + [-4] * 2 * npt, [.8] * n + (HI if gal else []) + [4] * 2 * npt; r = least_squares(lambda p: solve(fr, p, npt, pair, gal), np.clip(x0, np.array(lo) + 1e-6, np.array(hi) - 1e-6), bounds=(lo, hi), x_scale=[.03] * n + ([.05, .05, .3, .1, 20, 1] if gal else []) + [.05] * 2 * npt, max_nfev=80)
    o, out = solve(fr, r.x, npt, pair, gal, True); C = np.linalg.pinv(r.jac.T @ r.jac); return dict(chi2=(o ** 2).sum(), n=len(o), x=r.x, e=np.sqrt(np.diag(C)), out=out)
def setup(ra, de, files):
    st = tap.tap(f"select source_id, ra, dec, phot_g_mean_mag as gmag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.13)) and phot_g_mean_mag < 20.9"); return [Frame(f, ra, de, st) for f in files]
if __name__ == "__main__":
    ra, de = map(float, sys.argv[1:3]); pair = (float(sys.argv[3]) / 1000, float(sys.argv[4]) / 1000, float(sys.argv[5])); fr = setup(ra, de, sys.argv[6:]); nf = 2 * len(fr)
    for f in fr: print(f.name, "fwhm %.2f" % f.fwhm, "stars", f.ns, "psf mismatch %.3f" % f.mism, "astrometry offset", f.dast.round(3), f.east.round(3), "sky", round(f.sky), round(f.sd, 1), "zp", round(f.zp, 2))
    off = list(np.concatenate([f.dast for f in fr])); a = fit(fr, 0, pair, off, False); print("quasar only chi2", round(a["chi2"]), a["n"], a["x"].round(3))
    B = {}; g0 = [-.95, .4, np.log(.3), .8, 100, 3]
    B[0] = fit(fr, 0, pair, [*a["x"], *g0]); B[1] = min((fit(fr, 1, pair, [*a["x"], *g0, *q]) for q in ((-1.45, -.45), (-1.05, 1.25))), key=lambda v: v["chi2"]); B[2] = min((fit(fr, 2, pair, [*a["x"], *g0[:2], np.log(r), .8, 100, n, -1.45, -.45, -1.05, 1.25]) for r, n in ((.3, 3), (.8, 4), (.2, 1.5))), key=lambda v: v["chi2"])
    for k, v in B.items():
        x, e = v["x"], v["e"]; print(f"\nquasar + galaxy + {k} points: chi2 {v['chi2']:.0f} / {v['n']}"); print("  frame offsets", x[:nf].round(3)); print("  galaxy E %.3f N %.3f re %.2f q %.2f pa %.0f n %.1f" % (*x[nf:nf + 2], np.exp(x[nf + 2]), x[nf + 3], x[nf + 4] % 180, x[nf + 5]), "+-", e[nf:nf + 2].round(3))
        for i in range(k): print("  point", i + 3, x[nf + 6 + 2 * i:nf + 8 + 2 * i].round(3), "+-", e[nf + 6 + 2 * i:nf + 8 + 2 * i].round(3))
        for f, o in zip(fr, v["out"]): print("  ", f.name, "mags (quasar, galaxy, points)", o["mag"].round(2), "S/N", (o["c"][:-2] / o["ec"][:-1]).round(1))
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; F, ax = plt.subplots(len(fr), 5, figsize=(21, 4.3 * len(fr)), squeeze=False)
    for i, f in enumerate(fr):
        o = B[2]["out"][i]; c = o["c"]; M = o["M"]; q = (M[:, 0] * c[0]).reshape(f.D.shape); g = (M[:, 1] * c[1]).reshape(f.D.shape); L = [("data", f.D, 3), ("- quasar", f.D - q, 1), ("- quasar - galaxy", f.D - q - g, 1), ("residual, no images", None, 0), ("residual, 4 images", None, 0)]
        for j, (t, im, v) in enumerate(L):
            a_ = ax[i][j]; im = B[0]["out"][i]["res"] if j == 3 else B[2]["out"][i]["res"] if j == 4 else im; vm = 6 if j > 2 else (np.percentile(f.D, 99.7) if j == 0 else 14 * f.sd); a_.imshow(im, origin="lower", vmin=-vm if j > 2 else -2 * f.sd, vmax=vm, cmap="RdBu_r" if j > 2 else "gray_r"); a_.set_title(f.name + " " + t)
            for E, N, s in [(0, 0, "g+"), (*B[2]["x"][nf:nf + 2], "rx"), (*B[2]["x"][nf + 6:nf + 8], "c."), (*B[2]["x"][nf + 8:nf + 10], "m.")]: X = f.J @ [E + B[2]["x"][2 * i], N + B[2]["x"][2 * i + 1]]; a_.plot(R + f.fx + X[0], R + f.fy + X[1], s, ms=6)
    F.tight_layout(); F.savefig("data/lensing/qso/cadc/cfhtfit.png", dpi=50); np.save("data/lensing/qso/cadc/cfhtfit.npy", B, allow_pickle=True)
