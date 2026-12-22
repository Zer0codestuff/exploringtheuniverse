"""Orbits longer than, or comparable to, the Gaia baseline: profile likelihood over period (1 to 300 yr) with linear Thiele-Innes solves, eccentricity-phase grid and local refinement.
For every period: best chi2, photocentre semi-major axis, inclination, dark-companion mass, separation at J2017.5. The noise level is set so that the best orbit has reduced chi2 = 1 (never below the magnitude floor)."""
import os, sys, glob, time, numpy as np, pandas as pd
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("NUMBA_NUM_THREADS", "1"); sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
from numba import njit
import cdnraw as C, epveto as V, mlr; from gdr4 import fit; from hd7977 import ecc_anom
from scipy.optimize import minimize
PG = np.geomspace(1, 300, 46); EG = np.array([0, .15, .3, .45, .6, .72, .82, .9]); FG = np.arange(24) / 24 * 2 * np.pi


@njit(cache=True)
def shape(P, e, ph, t, s, c, W, Q, r):
    n = len(t); k = np.sqrt(1 - e * e); D = np.empty((n, 4))
    for j in range(n): E = ecc_anom(2 * np.pi * t[j] / P + ph, e); x = np.cos(E) - e; y = k * np.sin(E); D[j, 0] = c[j] * x * W[j]; D[j, 1] = s[j] * x * W[j]; D[j, 2] = c[j] * y * W[j]; D[j, 3] = s[j] * y * W[j]
    D -= Q @ (Q.T @ D); N = D.T @ D
    for q in range(4): N[q, q] *= 1 + 1e-10
    p = np.linalg.solve(N, D.T @ r); z = r - D @ p; return z @ z, p


@njit(cache=True)
def grid(PG, EG, FG, t, s, c, W, Q, r):
    o = np.empty((len(PG), len(EG), len(FG)))
    for i in range(len(PG)):
        for j in range(len(EG)):
            for k in range(len(FG)): o[i, j, k] = shape(PG[i], EG[j], FG[k], t, s, c, W, Q, r)[0]
    return o


def m2dark(A, M1):
    """A = a_phot/plx / P^(2/3) = M2/(M1+M2)^(2/3) for a dark companion"""
    m = A * M1 ** (2 / 3) + A ** 3
    for _ in range(200): m = .5 * m + .5 * A * (M1 + m) ** (2 / 3)
    return m


def one(a):
    sid, G, plx = a
    try:
        b = C.load(sid); t, s, c, w = b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values; n = len(b)
        if n < 25: return dict(source_id=sid, n=n)
        fl = float(V.floor(G)); X = fit.design(b, 1); jit = fl; MG = G + 5 * np.log10(plx / 100); M1 = float(mlr.mass(np.clip(MG, 1, 16)))
        for it in range(3):
            W = 1 / np.hypot(b.s.values, jit); Q, _ = np.linalg.qr(X * W[:, None]); Q = np.ascontiguousarray(Q); r = w * W; r = r - Q @ (Q.T @ r); o = grid(PG, EG, FG, t, s, c, W, Q, r); bst = o.min(); L = []
            idx = range(len(PG)) if it == 2 else [np.unravel_index(o.argmin(), o.shape)[0]]
            for i in idx:
                j, k = np.unravel_index(o[i].argmin(), o[i].shape); fn = lambda q: shape(PG[i], min(abs(q[0]), .97), q[1], t, s, c, W, Q, r)[0]; z = minimize(fn, [EG[j], FG[k]], method="Nelder-Mead", options=dict(initial_simplex=[[EG[j], FG[k]], [EG[j] + .06, FG[k]], [EG[j], FG[k] + .15]], maxiter=120, xatol=1e-4, fatol=1e-3)); L.append((PG[i], z.fun, min(abs(z.x[0]), .97), z.x[1]))
            best = min(q[1] for q in L)
            if it < 2:
                if best / max(n - 12, 5) <= 1.1: 
                    if it == 1: continue
                else: jit = np.sqrt(jit ** 2 + np.median(b.s.values) ** 2) * np.sqrt(best / max(n - 12, 5))
        R = []
        for P, x2, e, ph in L:
            _, p = shape(P, e, ph, t, s, c, W, Q, r); a, inc, om, Om = fit.campbell(*p); A = a / plx / P ** (2 / 3); m = m2dark(A, M1); E = ecc_anom(ph, e); u, v = p[0] * (np.cos(E) - e) + p[2] * np.sqrt(1 - e * e) * np.sin(E), p[1] * (np.cos(E) - e) + p[3] * np.sqrt(1 - e * e) * np.sin(E); R.append((P, x2, e, a, inc, A, m, np.hypot(u, v) * (M1 + m) / m, np.degrees(np.arctan2(-v, -u)) % 360))
        R = np.array(R); i = R[:, 1].argmin(); k = R[:, 1] < R[i, 1] + 9; x5 = r @ r
        return dict(source_id=sid, n=n, G=G, plx=plx, M1=M1, jit=jit, floor=fl, chi5=x5, chi=R[i, 1], P=R[i, 0], e=R[i, 2], a=R[i, 3], inc=R[i, 4], A=R[i, 5], m2=R[i, 6], rho=R[i, 7], pa=R[i, 8], Plo=R[k, 0].min(), Phi=R[k, 0].max(), Alo=R[k, 5].min(), Ahi=R[k, 5].max(), m2lo=R[k, 6].min(), m2hi=R[k, 6].max(), rlo=R[k, 7].min(), rhi=R[k, 7].max(), elo=R[k, 2].min(), ehi=R[k, 2].max())
    except Exception as e: return dict(source_id=sid, n=-1, err=repr(e)[:80])


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor
    D = C.ROOT + "/data/dynamics/vol/"; f = pd.read_parquet(D + "fits.parquet"); v = pd.concat(pd.read_parquet(x) for x in glob.glob(D + "vol_*_*.parquet")).drop_duplicates("source_id"); d = f[f.n >= 25].merge(v, on="source_id"); d = d[(d.l7 - d.l5 > 15)]
    O = D + "tiorb.parquet"; done = pd.read_parquet(O) if os.path.exists(O) else pd.DataFrame(dict(source_id=pd.Series(dtype="int64"))); d = d[~d.source_id.isin(done.source_id)]; t0 = time.time(); L = [(int(r.source_id), r.raw_g_mean_mag, r.parallax - np.nan_to_num(r.tentative_parallax_bias)) for r in d.itertuples()]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: q = pd.DataFrame(list(ex.map(one, L, chunksize=10)))
    q = pd.concat([done, q], ignore_index=True) if len(done) else q; q.to_parquet(O); print(len(L), "new", len(q), "total %.0fs" % (time.time() - t0))
