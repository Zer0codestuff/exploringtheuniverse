"""One point or two in the Hubble snapshots (WFC3/UVIS F475W and F625W, three frames each) of programme 17455.
data/psf_hubble.npz: point-spread functions (4x oversampled) built from the 144 quasars of the programme, starting from the STScI library."""
import os, io, time, requests, numpy as np, warnings; warnings.filterwarnings("ignore"); from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates, spline_filter, gaussian_filter; from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); HB = 12; FL = ("F475W", "F625W"); CACHE = HERE + "/cache/"; os.makedirs(CACHE, exist_ok=True); Z = np.load(HERE + "/data/psf_hubble.npz"); PS = {f: spline_filter(Z[f]) for f in FL}
def cutouts(ids):
    R = []
    for o in ids:
        f = f"{CACHE}{o}_flt.fits"
        if not os.path.exists(f):
            for k in range(5):
                try: b = requests.get("https://mast.stsci.edu/api/v0.1/Download/file", params=dict(uri=f"mast:HST/product/{o}_flt.fits"), timeout=300); b.raise_for_status(); fits.open(io.BytesIO(b.content))["SCI"].data; break
                except Exception: time.sleep(5 * 2 ** k)
            else: raise RuntimeError("MAST does not answer")
            open(f, "wb").write(b.content)
        h = fits.open(f)
        for i in range(1, len(h)):
            if h[i].name != "SCI" or h[i].data is None: continue
            d = h[i].data; w = WCS(h[i].header, h); q = h[0].header; ra, de = q["RA_TARG"], q["DEC_TARG"]; x, y = w.all_world2pix([[ra, de]], 0)[0]; x, y = int(round(x)), int(round(y))
            if not (30 < x < d.shape[1] - 30 and 30 < y < d.shape[0] - 30): continue
            a0, b0 = max(0, y - 80), max(0, x - 80); s = (slice(a0, y + 81), slice(b0, x + 81)); v = h[i].ver; R.append(dict(filt=q["FILTER"], date=q["DATE-OBS"], ra=ra, dec=de, x0=b0, y0=a0, sci=d[s].astype("f4"), err=h["ERR", v].data[s].astype("f4"), dq=h["DQ", v].data[s], cd=w.pixel_scale_matrix, wcs=h[i].header.tostring()))
    return R
import sys, glob, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates, spline_filter, gaussian_filter; from scipy.optimize import least_squares; import multiprocessing as mp
H = "data/lensing/qso/hst/"; HB = 12; FL = ("F475W", "F625W")
class T:
    def __init__(s, R, B, same=False):
        s.same = same      # same: both filters centred on the brightest pixel of F625W (points of nearly equal light swap rank between filters)
        s.name = ""; s.F = []; s.date = R[0]["date"] if R else ""; s.ra, s.de = (R[0]["ra"], R[0]["dec"]) if R else (0, 0)
        for r in R:
            hh = fits.Header([k for k in fits.Header.fromstring(r["wcs"]).cards if not k.keyword.startswith(("CPDIS", "D2IM", "DP1", "DP2"))]); w = WCS(hh); x, y = w.all_world2pix([[r["ra"], r["dec"]]], 0)[0]; s.F.append(dict(f=r["filt"], d=r["sci"].astype(float), e=r["err"].astype(float), dq=r["dq"], x=x - r["x0"], y=y - r["y0"], J=np.linalg.inv(r["cd"]) / 3.6e6))      # J: (E, N) mas -> pixels (RA axis: E positive to the east in tangent plane)
        s.B = B; s.ok = s.find()
    def find(s):
        if len(s.F) < 4: return False
        a = []; r0 = s.F[0]
        for r in s.F: g = gaussian_filter(np.where((r["dq"] & ~4096) > 0, 0, r["d"]), 1.); yy, xx = np.mgrid[-32:33, -32:33]; a.append(map_coordinates(g, [yy + r["y"], xx + r["x"]], order=1) / 1)
        fs = [r["f"] for r in s.F]; pk = {}
        for f in FL:      # brightest smoothed pixel of the three frames of each filter
            m = np.median([x for x, g in zip(a, fs) if g == f], 0); j, i = np.unravel_index(m.argmax(), m.shape); pk[f] = (i - 32, j - 32)
        s.swap = np.hypot(pk["F475W"][0] - pk["F625W"][0], pk["F475W"][1] - pk["F625W"][1])
        if s.same: pk["F475W"] = pk["F625W"]
        s.dx, s.dy = pk["F625W"]; s.C = []
        for r in s.F:
            px, py = pk[r["f"]]; x0, y0 = int(round(r["x"] + px)), int(round(r["y"] + py)); k = (slice(y0 - HB, y0 + HB + 1), slice(x0 - HB, x0 + HB + 1)); d, e = r["d"][k], r["e"][k]
            if d.shape != (2 * HB + 1,) * 2: return False
            yy, xx = np.mgrid[y0 - HB:y0 + HB + 1, x0 - HB:x0 + HB + 1]; b = np.median(r["d"][max(0, y0 - 30):y0 + 31, max(0, x0 - 30):x0 + 31]); s.C.append(dict(f=r["f"], d=d - b, e=e, x=xx - r["x"] - px, y=yy - r["y"] - py, m=((r["dq"][k] & 0b0000000000111100) == 0) & np.isfinite(d) & (e > 0), J=r["J"]))
        return True
    def psf(s, f, x, y): return map_coordinates(s.B[f], [50 + 4 * y, 50 + 4 * x], order=3, prefilter=False, mode="constant")
    def res(s, c, x0, y0, v, q, full=False):
        p = s.psf(c["f"], c["x"] - x0, c["y"] - y0)
        if v is not None: a = c["J"] @ v; p = (1 - q) * p + q * s.psf(c["f"], c["x"] - x0 - a[0], c["y"] - y0 - a[1])
        w = c["m"] / (c["e"] ** 2 + (.04 * np.maximum(c.get("mod", 0), 0)) ** 2); A = np.array([p, np.ones_like(p)]); M = np.einsum("aij,bij,ij->ab", A, A, w); g = np.einsum("aij,ij,ij->a", A, c["d"], w); F, b = np.linalg.solve(M, g); mod = F * p + b; r = (c["d"] - mod) * np.sqrt(w)
        return (r, mod, F, b) if full else r.ravel()
    def fit(s, v0=None, q0=(.3, .3), it=4):
        n = len(s.C); X = np.zeros(2 * n) if not hasattr(s, "X") else s.X.copy(); pair = v0 is not None; fi = [FL.index(c["f"]) for c in s.C]
        if pair: X = np.r_[X, np.array(v0) / 100., q0]; X[:2 * n] -= sh(v0) * np.concatenate([(c["J"] @ np.array(v0)) * q0[fi[i]] for i, c in enumerate(s.C)])
        def fun(X):
            v = 100 * X[2 * n:2 * n + 2] if pair else None; q = X[2 * n + 2:] if pair else (0, 0); return np.concatenate([s.res(c, X[2 * i], X[2 * i + 1], v, q[fi[i]]) for i, c in enumerate(s.C)] + ([1e3 * np.minimum(0, np.r_[q, .5 * 0 + 1 - q]), [1e2 * max(0, np.hypot(*v) - 460) / 100]] if pair else []))
        for k in range(it):
            R = least_squares(fun, X, method="trf", loss="soft_l1" if k == 0 else "linear", f_scale=3, max_nfev=40); X = R.x; v = 100 * X[2 * n:2 * n + 2] if pair else None; q = X[2 * n + 2:] if pair else (0, 0); G = [s.res(c, X[2 * i], X[2 * i + 1], v, q[fi[i]], True) for i, c in enumerate(s.C)]
            for i, c in enumerate(s.C):
                if not pair and k < it - 1:      # cosmic rays: far above the model in one frame and not in the others of the filter
                    o = [G[j][0] for j in range(n) if j != i and fi[j] == fi[i]]; c["m"] &= ~((G[i][0] > 5) & (np.max(o, 0) < .5 * G[i][0]))
                if not pair: c["mod"] = G[i][1]
        if not pair: s.X = X
        ch = sum((g[0] ** 2).sum() for g in G); s.G = G; s.R = R; return ch, X
    def dof(s): return sum(c["m"].sum() for c in s.C) - 4 * len(s.C)
def sh(v): return float(np.hypot(*v) < 150)      # a close pair: the one-point centre is the light centre; a wide one: it is the brighter point
def pairfit(s):
    m0 = [c["m"].copy() for c in s.C]; c1, X1 = s.fit(); n = len(s.C); st = []
    for c, m in zip(s.C, m0): c["m"] = m.copy()
    for r in (60, 110, 180, 250, 320, 390):
        for a in np.arange(0, 6.28, 6.28 / (8 if r < 150 else 16 if r < 300 else 24)):
            for q in ((.05, .05), (.15, .15), (.45, .45)): v = np.array([r * np.sin(a), r * np.cos(a)]); st.append((sum((s.res(c, *(X1[2 * i:2 * i + 2] - (c["J"] @ v) * q[0] * sh(v)), v, q[0]) ** 2 / 25).sum() * 25 if False else 25 * np.log1p(s.res(c, *(X1[2 * i:2 * i + 2] - (c["J"] @ v) * q[0] * sh(v)), v, q[0]) ** 2 / 25).sum() for i, c in enumerate(s.C)), tuple(v), q))
    st.sort(key=lambda z: z[0]); B = []
    for c, v, q in st:
        if all(np.hypot(v[0] - b[1][0], v[1] - b[1][1]) > 70 for b in B): B.append((c, v, q))
        if len(B) == 5: break
    best = None; rob = lambda G: sum((25 * np.log1p(g[0] ** 2 / 25)).sum() for g in G)
    for _, v, q in B:
        s.X = X1.copy(); _, X = s.fit(v, q, 1); G = s.G; k = rob(G)
        if best is None or k < best[0]: best = (k, X, G)
    _, X, G = best; fi = [c["f"] for c in s.C]
    for rnd in range(3):      # cosmic rays: far above the pair model in one frame, not in the other two of the filter; then an ordinary fit
        for i, c in enumerate(s.C):
            o = [G[j][0] for j in range(n) if j != i and fi[j] == fi[i]]; c["m"] = m0[i] & ~((G[i][0] > 4.5) & (np.max(o, 0) < .5 * G[i][0])) & ~(G[i][0] < -8)
        s.X = X[:2 * n] + sh(100 * X[2 * n:2 * n + 2]) * np.concatenate([(c["J"] @ (100 * X[2 * n:2 * n + 2])) * X[2 * n + 2 + FL.index(c["f"])] for c in s.C]); c2, X = s.fit(100 * X[2 * n:2 * n + 2], tuple(X[2 * n + 2:]), 2); G = s.G
    R = s.R; d = s.dof(); s.X = X1.copy(); c1 = min(s.fit(None, it=1)[0], s.fit(None, it=2)[0]); best = (c2, X, G, R)
    c2, X, G, R = best; v = 100 * X[2 * n:2 * n + 2]; q = X[2 * n + 2:]; sc = max(1, c2 / d); C = np.linalg.pinv(R.jac.T @ R.jac) * sc
    if q.mean() > .5: v, q = -v, 1 - q
    fl = {f: np.mean([g[2] for g, c in zip(G, s.C) if c["f"] == f]) for f in FL}; m = [-2.5 * np.log10(max(1e-9, x)) for x in fl.values()]; e = np.sqrt(np.diag(C))
    return dict(name=s.name, ra=s.ra, dec=s.de, date=s.date, chi1=c1 / d, chi2=c2 / d, d2=(c1 - c2) / sc, sep=np.hypot(*v), pa=np.degrees(np.arctan2(*v)) % 360, esep=100 * np.hypot(e[2 * n], e[2 * n + 1]) / 1.41, q475=q[0], q625=q[1], e475=e[-2], e625=e[-1], dcol=-2.5 * np.log10((q[0] / (1 - q[0])) / (q[1] / (1 - q[1]))) if min(q) > 0 and max(q) < 1 else np.nan, edcol=1.086 * np.hypot(e[-2] / q[0] / (1 - q[0]), e[-1] / q[1] / (1 - q[1])), col=m[0] - m[1], mi=m[1], off=np.hypot(s.dx, s.dy) * .04)
def measure(ids):
    R = cutouts(ids); s = T(R, PS); r = pairfit(s)
    if s.swap > 2.5: z = pairfit(T(R, PS, True)); r = z if z["chi2"] < r["chi2"] else r
    return r
