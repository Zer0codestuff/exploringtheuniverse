"""Companion position, motion and flux from the along-scan profiles of the raw Gaia windows (EPOCH_IMAGE), with a line-spread function learned from matched stars.
Per CCD window: counts = A [L + c1 L' + c2 L'' + c3 L''' + f L(x - D)] + bg, D = X sin th + Y cos th with X, Y linear in time (offset from the primary's own light centre).
A, c1..c3, bg are free in every window; f, X, Y, VX, VY are global. L is one spline per field of view, CCD row and strip, from the reference stars only."""
import os, sys, glob, time, numpy as np, pandas as pd
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../allsky"))]
import ephem
from scipy.optimize import least_squares, minimize
O = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../data/dynamics/epimg")); T = 510911618569239040; LSF = O + "/../epimg_lsf.npz"
H = 5.0; G = np.arange(-900, 900 + H, H); KN = np.arange(-540, 541, 30.0); NB = len(KN)


def cub(u):                                                       # cardinal cubic B-spline
    a = np.abs(u); return np.where(a < 1, 2 / 3 - a * a + a ** 3 / 2, np.where(a < 2, (2 - a) ** 3 / 6, 0))
def basis(x): return cub((x[..., None] - KN) / 30.0)


def load(s, rmax=9e9):
    z = np.load(f"{O}/{s}.npz"); m = z["m"]; y = m[:, 11:]; bt = m[:, 9:10]; y = y - bt; x = m[:, 5:6] + m[:, 6:7] * np.arange(18)[None]; pk = y.argmax(1); ok = (pk > 3) & (pk < 14) & (y.max(1) > 0)
    d = dict(t=(ephem.tcb(z["tid"]) - ephem.TREF) / ephem.YR, tid=z["tid"], fov=m[:, 0].astype(int), row=m[:, 1].astype(int), k=m[:, 2].astype(int), gate=m[:, 3], th=m[:, 4], x=x, y=y, v=np.maximum(y, 0) + 2 * np.maximum(bt, 0) + m[:, 10:11] * 20.)
    c = (x * np.clip(y, 0, None) * (np.abs(np.arange(18)[None] - pk[:, None]) < 3)).sum(1) / (np.clip(y, 0, None) * (np.abs(np.arange(18)[None] - pk[:, None]) < 3)).sum(1); d["x0"] = c; d["A"] = y.sum(1)
    return {a: b[ok] for a, b in d.items()}


def key(d): return (d["fov"] - 1) * 63 + (d["row"] - 1) * 9 + d["k"] - 1


def learn(refs, nit=5, pos=True):
    """Iterate: centre and amplitude per window with the current template, then a least-squares spline per instrument configuration. Returns coefficients (126, NB) and the residual scatter profile."""
    D = [load(r) for r in refs]; D = {a: np.concatenate([d[a] for d in D]) for a in D[0]}; K = key(D); C = np.zeros((126, NB))
    for it in range(nit):
        u = D["x"] - D["x0"][:, None]; B = basis(u); Y = D["y"] / D["A"][:, None]; W = D["A"][:, None] ** 2 / (D["v"] + (0.01 * D["A"][:, None] * .2) ** 2); good = np.ones(len(K), bool) if it == 0 else D["ok"]
        for q in range(126):
            i = np.where((K == q) & good)[0]
            if len(i) < 25: continue
            b, w, y = B[i].reshape(-1, NB), W[i].ravel(), Y[i].ravel(); C[q] = np.linalg.solve((b * w[:, None]).T @ b + 1e-3 * w.mean() * np.eye(NB), (b * w[:, None]).T @ y)
        L, dL = val(C[K], u), der(C[K], u); s = Y - L; g = (W * dL * s).sum(1) / (W * dL ** 2).sum(1); D["x0"] = D["x0"] - np.clip(g, -30, 30); a = (W * L * Y).sum(1) / (W * L * L).sum(1); D["A"] = D["A"] * a
        r = D["y"] / D["A"][:, None] - L; z = np.sqrt((r ** 2 * W).mean(1)); D["ok"] = z < 4 * np.median(z)
    return C, D, r


def val(c, u): return (basis(u) * c[:, None, :]).sum(-1)
def der(c, u, h=2.0): return (val(c, u + h) - val(c, u - h)) / (2 * h)
def der2(c, u, h=6.0): return (val(c, u + h) + val(c, u - h) - 2 * val(c, u)) / h ** 2


class Star:
    """Windows of one star with the primary's shape nuisance (shift, width, skew, background) projected out."""
    def __init__(s, sid, C, S, prior=(.03, .03), inj=None, seed=0):
        d = load(sid); K = key(d); ok = np.abs(C[K]).sum(1) > 0; d = {a: b[ok] for a, b in d.items()}; K = K[ok]; s.C = C[K]; x0 = d["x0"].copy(); A = d["A"].copy(); y = d["y"].copy()
        if inj is not None: X, Y, VX, VY, f = inj; D = (X + VX * d["t"]) * np.sin(d["th"]) + (Y + VY * d["t"]) * np.cos(d["th"]); y = y + f * A[:, None] * val(s.C, d["x"] - x0[:, None] - D[:, None])
        for _ in range(6):
            u = d["x"] - x0[:, None]; L, dL = val(s.C, u), der(s.C, u); sg2 = d["v"] + (S(u) * A[:, None]) ** 2; W = 1 / sg2; M = np.stack([L, dL], -1); N = np.einsum("nij,nik,ni->njk", M, M, W); p = np.linalg.solve(N, np.einsum("nij,ni,ni->nj", M, W, y)[..., None])[..., 0]; A = p[:, 0]; x0 = x0 - np.clip(p[:, 1] / A, -30, 30)
        u = d["x"] - x0[:, None]; sg = np.sqrt(d["v"] + (S(u) * A[:, None]) ** 2); L = val(s.C, u); d1, d2 = der(s.C, u), der2(s.C, u); d3 = (der2(s.C, u + 8) - der2(s.C, u - 8)) / 16
        F = np.stack([L * A[:, None], d1 * 30 * A[:, None], d2 * 900 * A[:, None], d3 * 27000 * A[:, None], np.ones_like(L) * 1e-3 * A[:, None]], -1) / sg[..., None]
        N = np.einsum("nij,nik->njk", F, F) + np.diag([1e-8, 1e-8, 1 / prior[0] ** 2, 1 / prior[1] ** 2, 1.0])[None]; s.F, s.Ni = F, np.linalg.inv(N); s.u, s.sg, s.A, s.t, s.th, s.d = u, sg, A, d["t"], d["th"], d
        s.r = s.proj(y / sg); s.z = np.sqrt((s.r ** 2).mean(1)); s.good = s.z < 3 * np.median(s.z); s.scale = np.sqrt((s.r[s.good] ** 2).sum() / (s.good.sum() * 13))
    def proj(s, q): return q - np.einsum("nij,njk,nk->ni", s.F, s.Ni, np.einsum("nij,ni->nj", s.F, q))
    def comp(s, D): return s.proj(val(s.C, s.u - D[:, None]) * s.A[:, None] / s.sg)
    def off(s, p): X, Y, VX, VY = p; return (X + VX * s.t) * np.sin(s.th) + (Y + VY * s.t) * np.cos(s.th)
    def lin(s, p, sel=None):
        """gain in chi2 and best flux ratio for a companion on the straight track p."""
        g = s.good if sel is None else s.good & sel; c = s.comp(s.off(p))[g]; r = s.r[g]; cc = (c * c).sum(); cr = (c * r).sum(); return cr * cr / cc / s.scale ** 2 if cr > 0 else 0.0, cr / cc, s.scale / np.sqrt(cc)
    def fit(s, p0, motion=True, sel=None):
        fn = (lambda q: -s.lin(q, sel)[0]) if motion else (lambda q: -s.lin([q[0], q[1], 0, 0], sel)[0]); st = np.array(p0 if motion else p0[:2], float); o = minimize(fn, st, method="Nelder-Mead", options=dict(initial_simplex=st + np.vstack([0 * st, np.diag([15, 15, 6, 6][:len(st)])]), xatol=.05, fatol=.05, maxiter=600))
        p = np.r_[o.x, [0, 0]][:4]; n = len(o.x); h = np.array([4, 4, 2, 2.])[:n]; H = np.zeros((n, n)); f = lambda q: -.5 * fn(q); E = np.eye(n) * h
        for i in range(n):
            for j in range(i, n): H[i, j] = H[j, i] = -(f(o.x + E[i] + E[j]) - f(o.x + E[i] - E[j]) - f(o.x - E[i] + E[j]) + f(o.x - E[i] - E[j])) / (4 * h[i] * h[j])
        cov = np.linalg.pinv(H); return p, cov, s.lin(p, sel)
    def grid(s, rmax=600, st=25):
        g = np.arange(-rmax, rmax + 1, st); return g, np.array([[s.lin([a, b, 0, 0])[0] for a in g] for b in g])


def noise(D, r):
    """Fractional template error against distance from the centre, from reference windows (photon noise removed)."""
    u = np.abs(D["x"] - D["x0"][:, None]); ok = D["ok"]; e = np.arange(0, 601, 50); s = []
    for a, b in zip(e[:-1], e[1:]): k = (u[ok] >= a) & (u[ok] < b); q = r[ok][k]; ph = (D["v"] / D["A"][:, None] ** 2)[ok][k]; s.append(np.sqrt(max((1.4826 * np.median(np.abs(q))) ** 2 - np.median(ph), 1e-10)))
    s = np.array(s); return (lambda x: np.interp(np.abs(x), (e[:-1] + e[1:]) / 2, s)), s


if __name__ == "__main__":
    refs = [int(os.path.basename(f)[:-4]) for f in glob.glob(O + "/[0-9]*.npz")]; refs = [r for r in refs if r != T]; t0 = time.time(); C, D, r = learn(refs); S, sp = noise(D, r); np.savez(LSF, C=C, sp=sp)
    print(len(refs), "reference stars", len(D["ok"]), "windows, used %.3f; template error by |x| (50 mas bins):" % D["ok"].mean(), np.round(sp, 5), "%.0fs" % (time.time() - t0), flush=True)
    s = Star(T, C, S); g, M = s.grid(); j, i = np.unravel_index(M.argmax(), M.shape); print("HD 7977: %d windows, %d transits, scale %.2f; grid maximum at X %d Y %d mas, delta chi2 %.0f" % (s.good.sum(), len(np.unique(s.d["tid"][s.good])), s.scale, g[i], g[j], M.max()), flush=True)
    for mo in (False, True):
        p, cov, l = s.fit([g[i], g[j], 0, 0], mo); e = np.sqrt(np.diag(cov)); print("  motion" if mo else "  static", "X %.1f Y %.1f VX %.2f VY %.2f" % tuple(p), "+-", np.round(e, 2), "| sep %.1f PA %.1f | dchi2 %.0f flux ratio %.5f +- %.5f, dG %.2f" % (np.hypot(*p[:2]), np.degrees(np.arctan2(p[0], p[1])) % 360, *l, -2.5 * np.log10(l[1])), flush=True)
    for nm, k in (("FoV 1", s.d["fov"] == 1), ("FoV 2", s.d["fov"] == 2), ("first half", s.t < 0), ("second half", s.t >= 0), ("strips odd", s.d["k"] % 2 == 1), ("strips even", s.d["k"] % 2 == 0)):
        q, cq, l = s.fit(p, False, k); print("  %-11s X %.1f Y %.1f (+- %.1f %.1f) flux %.5f mean t %.2f" % (nm, q[0], q[1], *np.sqrt(np.diag(cq)), l[1], s.t[k & s.good].mean()), flush=True)
    np.save(O + "/../epimg_hd7977_grid.npy", M); print("%.0fs" % (time.time() - t0))
