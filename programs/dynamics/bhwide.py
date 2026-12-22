"""Black holes on orbits longer than the Gaia baseline. Uses raw transits; statistic A = a_phot/plx/P^(2/3) = M2/(M1+M2)^(2/3) for a dark companion (Msun, yr, AU).
prof(...) = best Kepler orbit per period and the smallest A of any orbit within delta chi2 = 9 of the best (7 free orbit parameters + 5 astrometric).
CLI: bhwide.py select | fetch N | fit N | mock N kind   (outputs in data/dynamics/bhw/)"""
import os, sys, time, numpy as np, pandas as pd
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("NUMBA_NUM_THREADS", "1"); sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
from numba import njit
import cdnraw as C, epveto as V; from gdr4 import fit; from hd7977 import ecc_anom
from tiorb import shape
from scipy.optimize import minimize
D = C.ROOT + "/data/dynamics/bhw/"; os.makedirs(D, exist_ok=True)
PG = np.geomspace(2.5, 120, 26); EG = np.array([0, .2, .4, .6, .75, .87]); FG = np.arange(20) / 20 * 2 * np.pi; S2 = 9.


@njit(cache=True)
def semi(p):
    u = (p[0] ** 2 + p[1] ** 2 + p[2] ** 2 + p[3] ** 2) / 2; v = p[0] * p[3] - p[1] * p[2]; return np.sqrt(u + np.sqrt(max((u + v) * (u - v), 0)))


@njit(cache=True)
def grid(PG, EG, FG, t, s, c, W, Q, r):
    o = np.empty((len(PG), len(EG), len(FG))); A = np.empty_like(o)
    for i in range(len(PG)):
        for j in range(len(EG)):
            for k in range(len(FG)): x, p = shape(PG[i], EG[j], FG[k], t, s, c, W, Q, r); o[i, j, k] = x; A[i, j, k] = semi(p) / PG[i] ** (2 / 3)
    return o, A


@njit(cache=True)
def obj(q, lim, t, s, c, W, Q, r):
    """ln A of the orbit (lnP, e, phase, TI/scale) with a wall at chi2 = lim"""
    P = np.exp(q[0]); e = q[1]; pen = 0.
    if e < 0: pen += 1e3 * e * e; e = 0.
    if e > .95: pen += 1e3 * (e - .95) ** 2; e = .95
    if P < 2.: pen += 100 * (np.log(2.) - q[0]) ** 2; P = 2.
    k = np.sqrt(1 - e * e); y = np.empty(len(t))
    for j in range(len(t)): E = ecc_anom(2 * np.pi * t[j] / P + q[2], e); x = np.cos(E) - e; z = k * np.sin(E); y[j] = (c[j] * (q[3] * x + q[5] * z) + s[j] * (q[4] * x + q[6] * z)) * W[j]
    y -= Q @ (Q.T @ y); d = r - y; x2 = d @ d
    return np.log(semi(q[3:]) / P ** (2 / 3)) + pen + .5 * max(x2 - lim, 0.) , x2


def prof(t, s, c, w, sg, X, G, plx, nst=3):
    n = len(t); jit = fl = float(V.floor(G)); L = None
    for it in range(3):
        W = 1 / np.hypot(sg, jit); Q = np.ascontiguousarray(np.linalg.qr(X * W[:, None])[0]); r = w * W; r = r - Q @ (Q.T @ r); o, A = grid(PG, EG, FG, t, s, c, W, Q, r)
        i, j, k = np.unravel_index(o.argmin(), o.shape); fn = lambda q: shape(np.exp(np.clip(q[0], .7, 5.7)), np.clip(abs(q[1]), 0, .95), q[2], t, s, c, W, Q, r)[0]
        z = minimize(fn, [np.log(PG[i]), EG[j], FG[k]], method="Nelder-Mead", options=dict(maxiter=400, xatol=1e-4, fatol=1e-3, initial_simplex=[[np.log(PG[i]), EG[j], FG[k]], [np.log(PG[i]) + .1, EG[j], FG[k]], [np.log(PG[i]), EG[j] + .08, FG[k]], [np.log(PG[i]), EG[j], FG[k] + .2]]))
        red = z.fun / max(n - 12, 5)
        if red <= 1.1 or it == 2: break
        jit = np.hypot(jit, np.median(sg) * .5) * np.sqrt(red) if it == 0 else jit * np.sqrt(red)
    P, e, ph = np.exp(np.clip(z.x[0], .7, 5.7)), np.clip(abs(z.x[1]), 0, .95), z.x[2]; p = shape(P, e, ph, t, s, c, W, Q, r)[1]; best = z.fun; plx0 = plx; E_ = np.array([ecc_anom(2 * np.pi * x / P + ph, e) for x in t]); x_, y_ = np.cos(E_) - e, np.sqrt(1 - e * e) * np.sin(E_); plx = max(np.linalg.lstsq(X * W[:, None], (w - c * (p[0] * x_ + p[2] * y_) - s * (p[1] * x_ + p[3] * y_)) * W, rcond=None)[0][2], .05); Ab = semi(p) / P ** (2 / 3) / plx
    # starts for the smallest A: the smallest-A grid orbits in several chi2 shells, and the best orbit
    F = lambda q: obj(q, best + S2, t, s, c, W, Q, r); st = [np.r_[np.log(P), e, ph, p]]
    for w_ in (30, 200):
        B = np.where(o < best + w_, A, np.inf)
        if np.isfinite(B.min()): i, j, k = np.unravel_index(B.argmin(), B.shape); st.append(np.r_[np.log(PG[i]), EG[j], FG[k], shape(PG[i], EG[j], FG[k], t, s, c, W, Q, r)[1]])
    R = []
    for q in st[:nst]:
        sc = np.r_[.1, .05, .15, np.full(4, .05 * semi(q[3:]) + 1e-9)]; x = q.copy()
        for rep in range(3): sx = np.vstack([x] + [x + sc * np.eye(7)[m] * (1 if rep % 2 == 0 else -1) for m in range(7)]); g = minimize(lambda y: F(y)[0], x, method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-5, fatol=1e-4, initial_simplex=sx, adaptive=True)); x = g.x
        f, x2 = F(x)
        if x2 < best + S2 + 1.5: R.append((np.log(semi(x[3:])) - 2 / 3 * x[0], np.exp(x[0]), x[1]))
    R = min(R) if R else (np.nan, np.nan, np.nan)
    return dict(n=n, plxo=plx, jit=jit, floor=fl, red=red, chi5=float(r @ r), chi=best, P=P, e=e, A=Ab, Amin=np.exp(R[0]) / plx, Pmin=R[1], emin=R[2])


def one(a):
    sid, G, plx, eplx = a
    try: b = C.load(sid); return dict(source_id=sid, G=G, plx=plx, **prof(b.t.values, np.sin(b.th.values), np.cos(b.th.values), b.w.values, b.s.values, fit.design(b, 1), G, plx)) if len(b) >= 25 else dict(source_id=sid, n=len(b))
    except Exception as e: return dict(source_id=sid, n=-1, err=repr(e)[:80])


def table():
    q = pd.read_parquet(C.ROOT + "/data/dynamics/nssbulk/NssAccelerationAstro.parquet", columns=["source_id", "ra", "dec", "parallax", "parallax_error", "acceleration_ra", "acceleration_ra_error", "acceleration_dec", "acceleration_dec_error", "derivative_acceleration_ra", "derivative_acceleration_ra_error", "derivative_acceleration_dec", "derivative_acceleration_dec_error", "ref_flux_g", "ruwe", "gof", "significance", "astrometric_jitter"])
    h = lambda x: np.hypot(q[x + "_ra"], q[x + "_dec"]); g = lambda x: np.hypot(q[x + "_ra_error"], q[x + "_dec_error"]); a, ea, j, ej = h("acceleration"), g("acceleration"), h("derivative_acceleration"), g("derivative_acceleration")
    q["a"], q["ea"], q["j"], q["ej"] = a, ea, j, ej; q["aau"] = a / q.parallax; q["Pj"] = 2 * np.pi * a / np.maximum(j, 2 * ej); q["F"] = q.aau * q.Pj ** (4 / 3) / (4 * np.pi ** 2); q["G"] = 12.; return q  # G only sets the starting noise floor (0.012 mas); prof raises it when the fit asks for more


def sel(q): return q[(q.a > 5 * q.ea) & (q.parallax > 10 * q.parallax_error) & (q.aau > .3) & (q.F > 1)]


if __name__ == "__main__":
    k = sys.argv[1]
    if k == "select": q = table(); s = sel(q); s.to_parquet(D + "sel.parquet"); print(len(q), len(s), (s.aau > .5).sum())
    if k == "fetch": s = pd.read_parquet(D + "sel.parquet").sort_values("aau", ascending=False); [C.fetch(s.source_id.values[i:i + 4000], int(sys.argv[2])) for i in range(0, len(s), 4000)]
    if k == "fit":
        from concurrent.futures import ProcessPoolExecutor
        s = pd.read_parquet(D + "sel.parquet").sort_values("aau", ascending=False); O = D + "fit.parquet"; done = pd.read_parquet(O) if os.path.exists(O) else pd.DataFrame(dict(source_id=pd.Series(dtype="int64"))); s = s[~s.source_id.isin(done.source_id)]
        s = s[[os.path.exists(f"{C.RAW}/{i}.parquet") for i in s.source_id]]; L = [(int(r.source_id), r.G, r.parallax, r.parallax_error) for r in s.itertuples()]; t0 = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i in range(0, len(L), 2000): q = pd.DataFrame(list(ex.map(one, L[i:i + 2000], chunksize=10))); done = pd.concat([done, q], ignore_index=True) if len(done) else q; done.to_parquet(O); print(i + len(q), "of", len(L), "%.0fs" % (time.time() - t0), (done.Amin > 1).sum(), flush=True)
