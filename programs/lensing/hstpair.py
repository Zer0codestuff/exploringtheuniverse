"""Point or pair in the Hubble snapshots (cutouts of hstsnap.py; WFC3/UVIS F475W and F625W, three frames each).
psf   own point-spread functions (4x oversampled): start from the STScI standard library, refined on the residuals of quasars that look like one point -> data/lensing/qso/hst/psf.npz
fit   every target: one point; two points (common separation on the sky, free share per filter) -> data/lensing/qso/hst/snapfit.csv"""
import sys, glob, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); from astropy.io import fits; from astropy.wcs import WCS; from scipy.ndimage import map_coordinates, spline_filter, gaussian_filter; from scipy.optimize import least_squares; import multiprocessing as mp
H = "data/lensing/qso/hst/"; HB = 12; FL = ("F475W", "F625W")
def lib(f):
    n = ["F475Wx"] if f == "F475W" else ["F606W", "F621M"]; P = 0
    for a in n: h = fits.open(H + f"STDPSF_{a}.fits", ignore_missing_end=True)[0]; P = P + h.data[:28].mean(0) if False else P + h.data[0].astype(float)      # lower left corner of UVIS2
    return P / len(n)
class T:
    def __init__(s, f, B, same=False):
        s.same = same      # same: both filters centred on the brightest pixel of F625W (points of nearly equal light swap rank between filters)
        s.name = f.split("/")[-1][:-4]; s.F = []; R = pickle.load(open(f, "rb")); s.date = R[0]["date"] if R else ""; s.ra, s.de = (R[0]["ra"], R[0]["dec"]) if R else (0, 0)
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
def job(f):
    try:
        s = T(f, PS)
        if not s.ok: return dict(name=s.name)
        r = pairfit(s)
        if s.swap > 2.5: z = pairfit(T(f, PS, True)); r = z if z["chi2"] < r["chi2"] else r
        return r
    except Exception as e: return dict(name=f.split("/")[-1][:-4], err=str(e)[:60])
if __name__ == "__main__":
    L = sorted(glob.glob(H + "snap/*.pkl"))
    if sys.argv[1] == "psf":
        P = {f: lib(f) for f in FL}
        for it in range(6):
            B = {f: spline_filter(P[f]) for f in FL}; U = {f: [] for f in FL}; ch = []; use = []
            for f in L:
                s = T(f, B)
                if not s.ok: continue
                c = s.fit()[0] / s.dof(); ch.append(c); use.append((c, s))
            lim = np.percentile(ch, 60); print(it, "sources", len(ch), "chi2 of one point, percentiles 10 50 90:", np.percentile(ch, [10, 50, 90]).round(2), flush=True)
            for c, s in use:
                if c > lim: continue
                for i, k in enumerate(s.C):
                    r, mod, F, b = s.G[i]
                    if F * P[k["f"]].max() < 300: continue
                    m = k["m"]; U[k["f"]].append(np.array([(k["x"] - s.X[2 * i])[m], (k["y"] - s.X[2 * i + 1])[m], ((k["d"] - mod) / F)[m], (F ** 2 / (k["e"] ** 2 + (.02 * mod) ** 2))[m]]))
            for f in FL:
                x, y, r, w = np.concatenate(U[f], 1); D = np.zeros((101, 101)); W = np.zeros((101, 101)); a, b = 50 + 4 * x, 50 + 4 * y
                for da in (-1, 0, 1):
                    for db in (-1, 0, 1): i, j = np.rint(a).astype(int) + da, np.rint(b).astype(int) + db; g = np.exp(-((a - i) ** 2 + (b - j) ** 2) / 2 / .8 ** 2) * w; k = (i >= 0) & (i < 101) & (j >= 0) & (j < 101); np.add.at(W, (j[k], i[k]), g[k]); np.add.at(D, (j[k], i[k]), (g * np.clip(r, -.05, .05))[k])
                P[f] = P[f] + .8 * np.where(W > 0, D / np.maximum(W, 1e-9), 0)
        np.savez(H + "psf.npz", **P)
    else:
        Z = np.load(H + "psf.npz"); PS = {f: spline_filter(Z[f]) for f in FL}
        with mp.Pool(2) as p: o = pd.DataFrame(p.map(job, L, chunksize=2))
        o.to_csv(H + (sys.argv[2] if len(sys.argv) > 2 else "snapfit.csv"), index=False); print(len(o), o.chi1.describe().round(2).to_dict()); print(o[(o.d2 > 40)].sort_values("sep")[["name", "chi1", "chi2", "d2", "sep", "esep", "pa", "q475", "e475", "q625", "e625", "dcol", "edcol", "off"]].round(2).to_string())
