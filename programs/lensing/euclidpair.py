"""One point or two in Euclid DR1 VIS mosaics, with a point-spread function made from the stars of the same field.
get <source_id>...   field of +-<750> pixels (0.1 arcsec) around the object -> data/lensing/qso/euclid/field_<id>_<tile>.npz
fit                  own PSF (4x oversampled) from stars, then object and every star are fitted with one and two points -> euclid/pairs.csv"""
import sys, os, glob, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); sys.path.insert(0, "programs/lensing"); from scipy.ndimage import map_coordinates, spline_filter, maximum_filter, gaussian_filter; from scipy.optimize import least_squares
O = "data/lensing/qso/euclid/"; M = 750; R = 10; K = 4; HS = (R + 3) * K
def get(ids):
    from euclidcut import keys, U; from desispec import Http; from astropy.io import fits; from astropy.wcs import WCS
    H = pd.read_csv("data/lensing/qso/euclid_hits.csv"); H = H[H.source_id.isin(ids)]
    for r in H.itertuples():
        f = f"{O}field_{r.source_id}_{r.tile}.npz"
        if os.path.exists(f): continue
        o = {}
        for k in keys(r.tile):
            t = "img" if "BGSUB-MOSAIC-VIS" in k else "rms" if "VIS-RMS" in k else None
            if not t or not k.endswith("fits"): continue
            h = fits.open(Http(U + k, 1 << 22), memmap=False, lazy_load_hdus=True); i = 0 if h[0].header.get("NAXIS", 0) == 2 else 1; w = WCS(h[i].header); x, y = w.all_world2pix([[r.ra, r.dec]], 0)[0]
            if not (0 < x < w.array_shape[1] and 0 < y < w.array_shape[0]): print(r.source_id, r.tile, "NOT in this tile", x, y, flush=True); o = {}; break
            X, Y = int(round(x)), int(round(y)); a, b = max(0, Y - M), max(0, X - M); o[t] = np.asarray(h[i].section[a:Y + M + 1, b:X + M + 1]).astype("f4"); o["x"], o["y"] = x - b, y - a
        if "img" not in o: continue
        np.savez_compressed(f, **o); print(r.source_id, r.tile, o["img"].shape, flush=True)
class Star:
    def __init__(s, d, e, x, y): s.x0, s.y0 = int(round(x)), int(round(y)); k = (slice(s.y0 - R, s.y0 + R + 1), slice(s.x0 - R, s.x0 + R + 1)); s.d, s.e = d[k].astype(float), e[k].astype(float); g = np.arange(-R, R + 1); s.X, s.Y = np.meshgrid(g, g); s.mod = 0 * s.d; s.p = np.array([x - s.x0, y - s.y0])
    def psf(s, B, x, y): return map_coordinates(B, [HS + K * (s.Y - y), HS + K * (s.X - x)], order=3, prefilter=False, mode="constant")
    def res(s, B, p, full=False):
        q = [s.psf(B, p[0], p[1])] + ([s.psf(B, p[2], p[3])] if len(p) > 2 else []) + [np.ones_like(s.d)]; A = np.array(q); w = 1 / (s.e ** 2 + (.02 * np.maximum(s.mod, 0)) ** 2 + np.maximum(s.mod, 0) * s.ph); N = np.einsum("aij,bij,ij->ab", A, A, w); F = np.linalg.solve(N, np.einsum("aij,ij,ij->a", A, s.d, w)); m = np.einsum("a,aij->ij", F, A); r = (s.d - m) * np.sqrt(w); return (r, m, F, w) if full else r.ravel()
    ph = 1 / 2000.      # photon noise: mosaic in ADU/s, about 2000 s x 1 e/ADU (only matters in the core)
    def one(s, B):
        for _ in range(2): z = least_squares(lambda p: s.res(B, p), s.p, x_scale=.05); s.p = z.x; r, s.mod, F, w = s.res(B, s.p, True)
        s.r, s.F, s.w = r, F, w; return (r ** 2).sum()
    def two(s, B, cd=(-1, 1)):
        c1 = s.one(B); best = None
        for rr in (1.0, 1.6, 2.4, 3.3):
            for a in np.arange(0, 6.28, .785):
                v = rr * np.array([np.cos(a), np.sin(a)]); q0 = .25; p = np.r_[s.p - q0 * v * (rr < 2), s.p - q0 * v * (rr < 2) + v]
                try: z = least_squares(lambda p: s.res(B, p), p, x_scale=.05, max_nfev=30)
                except Exception: continue
                F = s.res(B, z.x, True)[2]
                if min(F[:2]) > 0 and np.hypot(z.x[2] - z.x[0], z.x[3] - z.x[1]) < 6 and (best is None or 2 * z.cost < best[0]): best = (2 * z.cost, z.x, F)
        if best is None: return dict(c1=c1, c2=c1, sep=0, pa=0, f=0)
        c2, p, F = best
        if F[1] > F[0]: p = np.r_[p[2:], p[:2]]; F = F[[1, 0, 2]]
        dE, dN = -(p[2] - p[0]) * 100, (p[3] - p[1]) * 100; return dict(c1=c1, c2=c2, sep=np.hypot(dE, dN), pa=np.degrees(np.arctan2(dE, dN)) % 360, f=F[1] / (F[0] + F[1]), flux=F[0] + F[1])
def field(f):
    z = np.load(f); d, e, x, y = z["img"], z["rms"], float(z["x"]), float(z["y"]); e = np.where((e > 0) & (e < 1), e, .01); g = gaussian_filter(d, 1.); pk = (g == maximum_filter(g, 15)) & (g > .8); yy, xx = np.nonzero(pk); L = []
    for a, b in zip(xx, yy):
        if not (R + 2 < a < d.shape[1] - R - 3 and R + 2 < b < d.shape[0] - R - 3) or np.hypot(a - x, b - y) < 15: continue
        s = Star(d, e, a, b); t = s.d - np.median(np.r_[s.d[0], s.d[-1]]); m = t.sum(); r2 = np.hypot(s.X, s.Y); c = t[r2 < 1.6].sum() / m; o = t[(r2 > 7)].sum() / m
        if 2 < m < 150 and np.isfinite(s.d).all(): L.append((c, abs(o), s, m))
    c = np.array([q[0] for q in L]); top = np.percentile(c, 97) if len(c) else 0; S = [q[2] for q in L if q[0] > top - .09 and q[1] < .06]; u = np.arange(-HS, HS + 1) / K; X, Y = np.meshgrid(u, u); P = np.exp(-(X ** 2 + Y ** 2) / 2 / .75 ** 2) + .02 * np.exp(-np.hypot(X, Y) / 2)
    for it in range(12):
        B = spline_filter(P); ch = np.array([s.one(B) for s in S]); q = np.array([s.F[0] for s in S]); k = (ch < np.percentile(ch, 75)) | (it < 1); D, W = np.zeros_like(P), np.zeros_like(P)
        for s in [s for s, g in zip(S, k) if g and s.F[0] > 0]:
            a, b = HS + K * (s.X - s.p[0]), HS + K * (s.Y - s.p[1]); v = (s.d - s.mod) / s.F[0]; w = s.F[0] ** 2 * s.w
            for da in (-2, -1, 0, 1, 2):
                for db in (-2, -1, 0, 1, 2): i, j = np.rint(a).astype(int) + da, np.rint(b).astype(int) + db; g = np.exp(-((a - i) ** 2 + (b - j) ** 2) / 2 / .9 ** 2) * w; m = (i >= 0) & (j >= 0) & (i <= 2 * HS) & (j <= 2 * HS); np.add.at(W, (j[m], i[m]), g[m]); np.add.at(D, (j[m], i[m]), (g * np.clip(v, -.1, .1))[m])
        P = P + .8 * np.where(W > 0, D / np.maximum(W, 1e-12), 0)
    return Star(d, e, x, y), S, spline_filter(P), ch
if __name__ == "__main__":
    if sys.argv[1] == "get": get([int(a) for a in sys.argv[2:]])
    else:
        O2 = []
        for f in sorted(glob.glob(O + "field_*.npz")):
            q, S, B, ch = field(f); n = R * 2 + 1; dof = n * n - 3; r = q.two(B); st = sorted(S, key=lambda s: abs(np.log(max(s.F[0], .01) / r.get("flux", 1))))[:14]; T = [s.two(B) for s in st]; gs = np.array([(t["c1"] - t["c2"]) / max(1, t["c2"] / dof) for t in T]); g = (r["c1"] - r["c2"]) / max(1, r["c2"] / dof); O2.append(dict(file=f.split("field_")[1][:-4], stars=len(S), star_chi=np.median(ch) / dof, chi1=r["c1"] / dof, chi2=r["c2"] / dof, gain=g, sep=r["sep"], pa=r["pa"], f=r["f"], star_gain_med=np.median(gs), star_gain_max=gs.max())); print({k: (round(v, 2) if not isinstance(v, str) else v) for k, v in O2[-1].items()}, flush=True)
        pd.DataFrame(O2).to_csv(O + "pairs.csv", index=False)
