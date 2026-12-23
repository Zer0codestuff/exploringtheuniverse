"""Is a quasar one point, two points or a smear? Fits to the 12-sample along-scan windows of DR4 EPOCH_IMAGE (G > 16).
Own line-spread functions from ordinary quasars, one per field of view, detector strip and third of the mission.
lsf            build data/lensing/qso/lsf.npz from the control quasars with even source_id/64
fit in out     fit every source of the list (kind, source_id): point, pair (separation, direction, share), elliptical blur; same with the scan angles shuffled among visits."""
import sys, os; sys.path.insert(0, "."); import numpy as np, pandas as pd; from scipy.optimize import minimize; from scipy.interpolate import LSQUnivariateSpline
D = "data/lensing/qso/"; H = np.arange(-700, 701, 2.); TB = [-1.2, 1.0]
P = lambda s: np.array([np.nan if v.strip().lower() in ("nan", "null", "") else float(v) for v in str(s).strip("()[] ").split(",")])
def read(s):
    d = pd.read_parquet(f"data/cache/epoch/EPOCH_IMAGE/{s}.parquet"); Y, X, M = [], [], []
    for j, r in enumerate(d.itertuples()):
        na, nc = P(r.n_samp_al), P(r.n_samp_ac)
        if na[2] != 12: continue
        q, xa, sa, ha = P(r.af19_samples), P(r.sample_pos_al), P(r.sample_size_al), P(r.scan_pos_angle); n = np.nan_to_num(na * nc)[1:].astype(int); o = np.r_[0, np.cumsum(n)]; ty = (int(r.transit_id) >> 17) * 204800 / 1e9 / 86400 / 365.25 - 3.6757
        if len(q) != o[-1]: continue
        for k in range(2, 10):
            if na[k] != 12 or nc[k] != 1 or not np.isfinite(xa[k]) or not np.isfinite(ha[k]): continue
            y = q[o[k - 1]:o[k]]
            if np.isfinite(y).all() and y.min() > 0 and 2 <= y.argmax() <= 9: Y.append(y); X.append(xa[k] + sa[k] * np.arange(12)); M.append([j, (int(r.transit_id) >> 15) & 1, k, np.radians(ha[k]), ty])
    if len(Y) < 60: return None
    Y, X, M = np.array(Y), np.array(X), np.array(M); u, M[:, 0] = np.unique(M[:, 0], return_inverse=True); v = M[:, 0].astype(int); n = np.bincount(v); q = pd.Series(X[np.arange(len(Y)), Y.argmax(1)]).groupby(v).agg(np.ptp).values; k = (n[v] >= 4) & (q[v] < 600);   # about 1.5% of the transits have windows with positions wrong by 1.7 arcsec
    Y, X, M = Y[k], X[k], M[k]; _, M[:, 0] = np.unique(M[:, 0], return_inverse=True); return Y, X, M
class Src:
    def __init__(s, dat, T):
        s.Y, s.X, M = dat; s.tr = M[:, 0].astype(int); s.nt = s.tr.max() + 1; s.th = np.array([M[s.tr == i, 3].mean() for i in range(s.nt)]); s.c = (M[:, 1] * 8 + M[:, 2] - 2).astype(int) + 16 * np.digitize(M[:, 4], TB); s.T = T; s.G = np.gradient(T, H, axis=1)
        pk = np.clip(s.Y - s.Y.min(1)[:, None], 0, None); s.W = 1 / (s.Y + 20 + (.03 * pk) ** 2); s.x0 = np.array([np.median(s.X[s.tr == i][np.arange((s.tr == i).sum()), s.Y[s.tr == i].argmax(1)]) for i in range(s.nt)]); s.om = np.ones(len(s.Y)); s.x0, s.c1 = s.solve(None, s.x0, 12); s.dof = s.Y.size - len(s.Y) - 2 * s.nt
        s.sc = max(1, s.c1.sum() / s.dof)
    def at(s, A, u): q = np.clip((u - H[0]) / 2, 0, len(H) - 1.001); i = q.astype(int); f = q - i; c = s.c[:, None]; return A[c, i] * (1 - f) + A[c, i + 1] * f
    def shape(s, par, x0):
        u = s.X - x0[s.tr][:, None]
        if par is None: return s.at(s.T, u), -s.at(s.G, u)
        if par[0] == "p": _, E, N, f, th = par; w = (E * np.sin(th) + N * np.cos(th))[s.tr][:, None]; return (1 - f) * s.at(s.T, u + f * w) + f * s.at(s.T, u - (1 - f) * w), -(1 - f) * s.at(s.G, u + f * w) - f * s.at(s.G, u - (1 - f) * w)
        _, a, b, pa, th = par; g = np.sqrt((a * np.cos(th - pa)) ** 2 + (b * np.sin(th - pa)) ** 2)[s.tr][:, None]; z = np.array([-1.73205, 0, 1.73205]); v = np.array([1, 4, 1]) / 6; return sum(v[i] * s.at(s.T, u - z[i] * g) for i in range(3)), -sum(v[i] * s.at(s.G, u - z[i] * g) for i in range(3))
    def solve(s, par, x0, it=3):
        B = np.full(s.nt, np.inf); bx = x0.copy(); W = s.W; sw = W.sum(1); C = lambda a: a - ((W * a).sum(1) / sw)[:, None]; y = C(s.Y); S = lambda v: np.bincount(s.tr, v, s.nt); yy = (W * y * y).sum(1); step = np.zeros(s.nt); om = np.ones(len(y))
        for _ in range(it + 1):
            p, g = s.shape(par, x0); p, g = C(p), C(g); pp, py, gg, pg, gy = ((W * a * b).sum(1) for a, b in ((p, p), (p, y), (g, g), (p, g), (g, y))); F = np.maximum(S(om * py) / np.maximum(S(om * pp), 1e-12), 1)
            for _ in range(2): cw = np.maximum(yy - 2 * F[s.tr] * py + F[s.tr] ** 2 * pp, 0); om = 1 / (1 + cw / 60); F = np.maximum(S(om * py) / np.maximum(S(om * pp), 1e-12), 1)
            cw = np.maximum(yy - 2 * F[s.tr] * py + F[s.tr] ** 2 * pp, 0); c = S(60 * np.log1p(cw / 60)); up = c < B; B[up] = c[up]; bx[up] = x0[up]; a, b, d, e, f = (S(om * v) for v in (pp, gg, pg, py, gy)); det = np.maximum(a * b - d * d, 1e-12); st = np.clip((a * f - d * e) / det / F, -60, 60); step = np.where(up, st, step * .3); x0 = bx + step
        s.F = F; return bx, B
    def fit(s, th):
        ob = lambda E, N, f: s.solve(("p", E, N, f, th), s.x0, 2)[1].sum() if .003 < f <= .5 and np.hypot(E, N) < 500 else 1e12; c1 = s.c1.sum(); L = sorted((ob(r * np.sin(a), r * np.cos(a), f), r, a, f) for r in (60, 110, 170, 240, 330) for a in np.arange(0, 6.28, .524 if r < 100 else .35) for f in (.08, .25, .45)); st = []
        for g in L:
            if all(np.hypot(g[1] * np.sin(g[2]) - q[1] * np.sin(q[2]), g[1] * np.cos(g[2]) - q[1] * np.cos(q[2])) > 60 for q in st): st.append(g)
            if len(st) == 2: break
        R = min((minimize(lambda q: ob(100 * q[0], 100 * q[1], q[2]), [g[1] * np.sin(g[2]) / 100, g[1] * np.cos(g[2]) / 100, g[3]], method="Nelder-Mead", options=dict(xatol=3e-3, fatol=.05, maxiter=220)) for g in st), key=lambda r: r.fun); E, N, f = 100 * R.x[0], 100 * R.x[1], R.x[2]
        eb = lambda q: s.solve(("e", 100 * q[0], 100 * q[1], q[2], th), s.x0, 2)[1].sum() if min(q[:2]) >= 0 and max(q[:2]) < 3 else 1e12; Q = min((minimize(eb, [.7, .2, a], method="Nelder-Mead", options=dict(xatol=3e-3, fatol=.05, maxiter=160)) for a in (0, .8, 1.6, 2.4)), key=lambda r: r.fun); sc = max(1, min(R.fun, Q.fun) / s.dof)
        return dict(pair=(c1 - R.fun) / sc, blur=(c1 - Q.fun) / sc, sep=np.hypot(E, N), pa=np.degrees(np.arctan2(E, N)) % 360, f=f, major=100 * max(Q.x[:2]), minor=100 * min(Q.x[:2]), rchi=R.fun / s.dof)
def lsf(ids, it=7):
    g = np.exp(-.5 * (H / 75.) ** 2); T = np.tile(g, (48, 1)); dat = [d for d in (read(s) for s in ids) if d]
    for n in range(it):
        U, V, C = [], [], []
        for d in dat:
            s = Src(d, T); u = s.X - s.x0[s.tr][:, None]; p = s.shape(None, s.x0)[0]; W = s.W; pc, yc = p - (W * p).sum(1)[:, None] / W.sum(1)[:, None], s.Y - (W * s.Y).sum(1)[:, None] / W.sum(1)[:, None]; F = np.maximum((W * pc * yc).sum(1) / (W * pc * pc).sum(1), 1); bg = (W * (s.Y - F[:, None] * p)).sum(1) / W.sum(1); k = (s.sc < (1e9 if n < 2 else 3)) & (F > 50); U.append(u[k].ravel()); V.append(((s.Y - bg[:, None]) / F[:, None])[k].ravel()); C.append(np.repeat(s.c[k], 12))
        U, V, C = map(np.concatenate, (U, V, C)); N = []
        for c in range(48):
            k = C == c; o = np.argsort(U[k]); x, v = U[k][o], V[k][o]; kn = np.r_[-320:-200:50, -200:201:22, 230:331:50].astype(float); q = (x > -400) & (x < 400); x, v = x[q], v[q]; w = np.ones(len(x))
            for _ in range(4): z = LSQUnivariateSpline(x + 1e-9 * np.arange(len(x)), v, kn, w=np.sqrt(w), k=3); r = v - z(x); sd = 1.4826 * np.median(np.abs(r[np.abs(x) < 150])) + 1e-6; w = 1 / (1 + (r / (3 * sd)) ** 2)
            y = z(np.clip(H, x[0], x[-1])); y = y - np.median(y[[0, 1, 2, -3, -2, -1]]); y[(np.abs(H) > 450)] *= .3; y /= y.max(); y = y; N.append(y)
        T = np.array(N); print("round", n, "sources", len(dat), "median reduced chi2", np.median([Src(d, T).sc for d in dat]).round(3), flush=True)
    np.savez(D + "lsf.npz", T=T)
def job(a):
    s, k = a; T = np.load(D + "lsf.npz")["T"]
    try:
        d = read(s)
        if d is None: return None
        q = Src(d, T); r = q.fit(q.th); rg = np.random.default_rng(s % 2 ** 31); z = q.fit(rg.permutation(q.th)); return dict(source_id=s, kind=k, nv=q.nt, rchi1=q.c1.sum() / q.dof, **r, **{"n_" + a: z[a] for a in ("pair", "blur", "sep", "f")})
    except Exception as e: return print(s, repr(e)[:150])
if __name__ == "__main__":
    ex = lambda s: os.path.exists(f"data/cache/epoch/EPOCH_IMAGE/{s}.parquet") and os.path.getsize(f"data/cache/epoch/EPOCH_IMAGE/{s}.parquet") > 5000
    if sys.argv[1] == "lsf": L = pd.read_csv(D + "list2.csv"); lsf([s for s, k in zip(L.source_id, L.kind) if k == "c" and s // 128 % 2 == 0 and ex(s)])
    else:
        import multiprocessing as mp; L = pd.read_csv(sys.argv[2]); O = pd.read_csv(sys.argv[3]) if os.path.exists(sys.argv[3]) else pd.DataFrame(dict(source_id=[])); J = [(int(s), k) for s, k in zip(L.source_id, L.kind) if ex(s) and s not in set(O.source_id)]
        with mp.Pool(int(os.environ.get("NP", 1))) as p: R = [r for r in p.imap(job, J) if r]
        pd.concat([x for x in (O, pd.DataFrame(R)) if len(x)]).astype({"source_id": "int64"}).to_csv(sys.argv[3], index=False); print(len(O) + len(R))
