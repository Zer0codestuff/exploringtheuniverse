"""Goal D: Kepler fit with cluster parallax for open cluster pairs, from the local all-sky store. ocwdfit.py inj N nproc | real nproc | ctl nproc"""
import sys, os, numpy as np, pandas as pd; os.environ.setdefault("NUMBA_NUM_THREADS", "1"); sys.path[:0] = ["programs/clusters/src", "programs/allsky", "programs/dynamics", "."]
import store, ocwd as O, inject as I; from numba import njit; from tiorb import shape; from gdr4 import fit; from concurrent.futures import ProcessPoolExecutor
from hd7977 import ecc_anom
EG, FG = np.array([0, .2, .4, .6, .75]), np.arange(12) / 12 * 2 * np.pi; ZP = -.035
@njit(cache=True)
def scan(PG, EG, FG, t, s, c, W, Q, r):
    o = np.empty((len(PG), len(EG), len(FG)))
    for i in range(len(PG)):
        for j in range(len(EG)):
            for k in range(len(FG)): o[i, j, k] = shape(PG[i], EG[j], FG[k], t, s, c, W, Q, r)[0]
    return o
def kep(t, th, fw, w, se, plx, eplx, seed=0, nmc=500, pt=None):
    """orbit with parallax prior plx (zero point removed by caller); returns P, e, A with errors, chi2 improvement"""
    s, c = np.sin(th), np.cos(th); X = np.c_[s, c, s * t, c * t, fw]; y = w.copy(); jit = .03; keep = np.ones(len(t), bool)
    def prep(k, jit):
        W = np.r_[1 / np.hypot(se[k], jit), 0.]; Xw = np.vstack([X[k] * W[:-1, None], [0, 0, 0, 0, 1 / eplx]]); r = np.r_[y[k] * W[:-1], plx / eplx]; Q, R_ = np.linalg.qr(Xw); Q = np.ascontiguousarray(Q); return np.r_[t[k], 0.], np.r_[s[k], 0.], np.r_[c[k], 0.], W, Q, r - Q @ (Q.T @ r)
    PG = 1 / np.linspace(1 / 12, 1 / .3, 150); P0 = None
    for it in range(4):
        T = prep(keep, jit); n = keep.sum()
        if it == 0 or it == 2: o = scan(PG, EG, FG, *T); cand = np.argsort(o.min((1, 2)))[:3]; best = None
        S = [(PG[i], EG[np.unravel_index(o[i].argmin(), o[i].shape)[0]], FG[np.unravel_index(o[i].argmin(), o[i].shape)[1]]) for i in cand] if it in (0, 2) else [P0]
        from scipy.optimize import minimize
        fn = lambda q: shape(np.exp(q[0]), min(abs(q[1]), .97), q[2], *T)[0] if .2 < np.exp(q[0]) < 20 else 1e12
        z = min((minimize(fn, [np.log(a), b, d], method="Nelder-Mead", options=dict(initial_simplex=[[np.log(a), b, d], [np.log(a) + .03, b, d], [np.log(a), b + .07, d], [np.log(a), b, d + .3]], maxiter=300, xatol=1e-4, fatol=1e-2)) for a, b, d in S), key=lambda z: z.fun); P0 = (np.exp(z.x[0]), min(abs(z.x[1]), .97), z.x[2]); dof = max(n - 12, 5)
        if it < 3:
            p = shape(*P0, *T)[1]; Ea = ecc_anom_v(2 * np.pi * t / P0[0] + P0[2], P0[1]); x, yy = np.cos(Ea) - P0[1], np.sqrt(1 - P0[1] ** 2) * np.sin(Ea); orb = c * x * p[0] + s * x * p[1] + c * yy * p[2] + s * yy * p[3]; W = 1 / np.hypot(se, jit); res = y - orb; k = keep; b = np.linalg.lstsq(np.vstack([X[k] * W[k, None], [0, 0, 0, 0, 1 / eplx]]), np.r_[res[k] * W[k], plx / eplx], rcond=None)[0]; d = res - X @ b; sc = max(1.4826 * np.median(np.abs(d[k] * W[k])), 1.); keep = np.abs(d * W) < 4.5 * sc
            if z.fun / dof > 1.05: jit = np.sqrt(jit ** 2 + np.median(se) ** 2) * np.sqrt(z.fun / dof); jit = np.sqrt(max(jit ** 2 - np.median(se) ** 2, .03 ** 2))
    # errors: random walk over ln P, e, phase; linear amplitudes drawn from their gaussian
    r = np.random.default_rng(seed); q = np.array([np.log(P0[0]), P0[1], P0[2]]); f0 = z.fun; st = np.array([.01, .03, .1]); cur = f0; C = []; H = []
    for i in range(nmc * 4):
        if i % 100 == 50 and len(H) > 40: v = np.std(H[-200:], axis=0); st = np.maximum(v, [1e-4, .003, .01])
        q2 = q + r.normal(size=3) * st * .9
        if 0 <= q2[1] < .97 and np.log(.2) < q2[0] < np.log(25):
            g = fn(q2)
            if g < cur or r.uniform() < np.exp(-.5 * (g - cur)): q, cur = q2, g
        H.append(q)
        if i >= nmc and i % 6 == 0: C.append(q)
    out = []
    for q in C:
        P, e, ph = np.exp(q[0]), q[1], q[2]; x2, p = shape(P, e, ph, *T); D = np.empty((len(T[0]), 4)); Ea = ecc_anom_v(2 * np.pi * T[0] / P + ph, e); x, yy = np.cos(Ea) - e, np.sqrt(1 - e * e) * np.sin(Ea); D = np.c_[T[2] * x, T[1] * x, T[2] * yy, T[1] * yy] * T[3][:, None]; D -= T[4] @ (T[4].T @ D); N = D.T @ D + 1e-9 * np.eye(4); p = p + np.linalg.solve(np.linalg.cholesky(N).T, r.normal(size=4)); a = fit.campbell(*p)[0]; out.append((P, e, a / (pt or plx) / P ** (2 / 3)))
    o = np.array(out); T5 = T[5] @ T[5]; return dict(n=int(keep.sum()), nout=int((~keep).sum()), jit=jit, d8=T5 - f0, P=P0[0], e=P0[1], A=np.median(o[:, 2]), eA=o[:, 2].std(), eP=o[:, 0].std() / P0[0], A16=np.percentile(o[:, 2], 2.5), inc=np.degrees(np.nan_to_num(fit.campbell(*shape(*P0, *T)[1])[1])) if True else 0)
@njit(cache=True)
def ecc_anom_v(M, e):
    o = np.empty(len(M))
    for i in range(len(M)): o[i] = ecc_anom(M[i], e)
    return o
def lum(I0, la):                                                            # light of a main sequence star of mass m at the cluster age: ln-flux in G and K
    lg = np.array(sorted(I0.la.unique())); s = I0[(I0.la == lg[np.abs(lg - la).argmin()]) & I0.eep.between(202, 454)].sort_values("m"); return lambda m, b="G": 10 ** (-.4 * np.interp(m, s.m.values, s[b].values))
def alum(M1, m2, F, twin=False):                                           # A of a luminous companion (twin: two stars of m2/2)
    f = (2 * F(m2 / 2) if twin else F(m2)) / F(M1); return np.abs(m2 / (M1 + m2) - f / (1 + f)) * (M1 + m2) ** (1 / 3)
def amax(M1, F): m = np.linspace(.1, M1, 60); m2 = np.linspace(.2, 2 * M1, 80); return alum(M1, m, F).max(), alum(M1, m2, F, True).max()
def rows(a):
    n, S, mode = a; d, s = store.load(n); R = []
    for q in S.itertuples():
        i = slice(d["o"][q.row], d["o"][q.row + 1]); f = d["q"][i]; k = ((f & 64) == 0) & ((f & 32) == 0) & np.isfinite(d["w"][i]) & np.isfinite(d["s"][i]); t, th, fw, w, se = (np.asarray(d[x][i], float)[k] for x in ("t", "th", "fw", "w", "s")); j = np.argsort(t); t, th, fw, w, se = t[j], th[j], fw[j], w[j], np.hypot(se[j], .02)
        if len(t) < 35: continue
        pl = 1 / q.Dcl; ep = np.hypot(.04 * pl, .012); o = dict(source_id=q.source_id, ID=q.ID, M1=q.M1); r = np.random.default_rng(q.source_id % (1 << 60))
        if mode == "inj":
            F = lum(O.I0, q.la); kind = r.choice(["dark", "single", "twin"], p=[.5, .2, .3]); P = np.exp(r.uniform(np.log(.5), np.log(10))); e = r.uniform(0, .7); m2 = r.uniform(.5, 1.4) if kind == "dark" else r.uniform(.3, 1) * q.M1 * (2 if kind == "twin" else 1)
            A = m2 / (q.M1 + m2) ** (2 / 3) if kind == "dark" else float(alum(q.M1, m2, F, kind == "twin")); x = I.orbit(t, th, 1., 1., 1., P, e, r.uniform(), r.uniform(-1, 1), r.uniform(0, 6.2832), r.uniform(0, 6.2832)); u = I.orbit(np.linspace(0, P, 400), np.zeros(400), 1., 1., 1., P, 0., 0., 1., 0., 0.); a0 = (u.max() - u.min()) / 2; w = w + x / a0 * A * pl * P ** (2 / 3); o.update(kind=kind, iP=P, ie=e, iA=A, im2=m2)
        try: o.update(kep(t, th, fw, w, se, pl + ZP, ep, int(q.source_id % 1000), pt=pl))
        except Exception as x: o["err"] = repr(x)[:80]
        R.append(o)
    return pd.DataFrame(R)
def sample(mode, N=0):
    s, st = O.table()
    if mode == "ctl": raise SystemExit("see ctl()")
    s = s.join(st[["det", "T7", "To"]], on="source_id"); s = s[s.M1.notna() & (s.MGi > np.interp(s.la, *TO))]; return s[s.det == 1] if mode == "real" else s[(s.det == 1) & ~s.source_id.isin(pd.read_parquet("data/clusters/oc/wdfit_real.parquet").source_id)] if mode == "add" else s[(s.det == 0) & (s.T7 < 12) & (s.To < 20)].sample(N, random_state=3)
TO = (O.I0[O.I0.eep <= 454].groupby("la").G.min().index.values, O.I0[(O.I0.eep >= 202) & (O.I0.eep <= 454)].groupby("la").G.min().values)
if __name__ == "__main__":
    mode = sys.argv[1]; s = sample(mode, int(sys.argv[2]) if mode == "inj" else 0); npr = int(sys.argv[-1]); print(mode, len(s), flush=True)
    with ProcessPoolExecutor(npr) as ex: d = pd.concat(ex.map(rows, [(n, g, mode) for n, g in s.groupby("file")], chunksize=4))
    d.to_parquet(f"data/clusters/oc/wdfit_{mode}.parquet"); print("DONE", len(d), d.columns.tolist())
