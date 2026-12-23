"""Quasar pair + galaxy + two free points fitted to public ground-based images (CFHT from the CADC archive, Legacy Surveys DR9); point-spread function from Gaia stars in the same image."""
import os, io, requests, warnings; warnings.simplefilter("ignore"); import numpy as np, pandas as pd; from astropy.io import fits; from astropy.wcs import WCS; from scipy.optimize import least_squares, nnls; from scipy.signal import fftconvolve
HERE = os.path.dirname(os.path.abspath(__file__)); CACHE = HERE + "/cache/"; os.makedirs(CACHE, exist_ok=True)
def tap(q):
    for k in range(4):
        r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=180)
        if r.ok and not r.content.lstrip().startswith(b"<"): return pd.read_csv(io.BytesIO(r.content))
    raise RuntimeError("Gaia archive does not answer")
def cadc(name, ra, de, rad=.09):
    f = f"{CACHE}{name}.fits"
    if not os.path.exists(f): r = requests.get("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync", params={"ID": f"cadc:CFHT/{name}.fits.fz", "CIRCLE": f"{ra} {de} {rad}"}, timeout=300); r.raise_for_status(); open(f, "wb").write(r.content)
    return f
def legacy(ra, de, band="r"):
    f = f"{CACHE}legacy.fits"; g = f"{CACHE}legacy_{band}.fits"
    if not os.path.exists(f): r = requests.get(f"https://www.legacysurvey.org/viewer/cutout.fits?ra={ra}&dec={de}&layer=ls-dr9&pixscale=0.262&size=1000&bands=grz", timeout=200); r.raise_for_status(); open(f, "wb").write(r.content)
    W = fits.open(f)[0]; h = fits.PrimaryHDU((W.data["grz".index(band)] * 1000).astype("f4"), WCS(W.header).celestial.to_header()); h.header["GAIN"] = 1e9; h.header["EXPTIME"] = 1.; h.header["PHOT_C0"] = 30.; h.writeto(g, overwrite=True); return g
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
    st = tap(f"select source_id, ra, dec, phot_g_mean_mag as gmag from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',{ra},{de},0.13)) and phot_g_mean_mag < 20.9"); return [Frame(f, ra, de, st) for f in files]
