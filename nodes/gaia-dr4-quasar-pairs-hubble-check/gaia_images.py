"""Two points or one? Fits to the raw 12-sample windows of Gaia DR4 EPOCH_IMAGE (G > 16).
data/lsf.npz: line-spread functions (field of view x detector strip x third of the mission) measured on 85 other ordinary quasars; data/zero.npy: position zero points; data/thru.npy: throughput against time."""
import os, io, zipfile, time, numpy as np, pandas as pd, requests; from scipy.optimize import minimize, least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = HERE + "/data/"; CACHE = HERE + "/cache/"; os.makedirs(CACHE, exist_ok=True); T = np.load(DATA + "lsf.npz")["T"]
def images(s):
    f = f"{CACHE}img_{s}.csv"
    if not os.path.exists(f):
        for k in range(12):
            try: r = requests.post("https://gea.esac.esa.int/data-server/data", data=dict(ID=str(s), RETRIEVAL_TYPE="EPOCH_IMAGE", DATA_STRUCTURE="DATAMODEL_GAIA", FORMAT="csv", RELEASE="Gaia DR4", USE_ZIP_ALWAYS="true"), timeout=600); z = zipfile.ZipFile(io.BytesIO(r.content)); break
            except (requests.RequestException, zipfile.BadZipFile): time.sleep(min(180, 5 * 2 ** k))
        else: raise RuntimeError("DataLink does not answer")
        open(f, "wb").write(z.read([n for n in z.namelist() if n.endswith(".csv")][0]))
    return pd.read_csv(f, low_memory=False)
H = np.arange(-700, 701, 2.); TB = [-1.2, 1.0]
P = lambda s: np.array([np.nan if v.strip().lower() in ("nan", "null", "") else float(v) for v in str(s).strip("()[] ").split(",")])
def read(s):
    d = images(s); Y, X, M = [], [], []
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
class Scene:
    def __init__(s, sid, sj=.45):
        d = read(sid); s.q = q = Src(d, T); Z = np.load(DATA + "zero.npy"); M = d[2]; s.t = np.array([M[q.tr == i, 4].mean() for i in range(q.nt)]); p = np.digitize(s.t, TB); fv = np.array([M[q.tr == i, 1][0] for i in range(q.nt)]).astype(int); s.z = Z[fv, p]; s.sj = sj; s.S, s.C = np.sin(q.th), np.cos(q.th); s.W = q.W.copy(); s.ok = np.ones(q.nt, bool)
        X = np.column_stack([s.S, s.C]); y = q.x0 - s.z; k = np.ones(q.nt, bool)
        for _ in range(4): b = np.linalg.lstsq(X[k], y[k], rcond=None)[0]; r = y - X @ b; k = np.abs(r) < 5 * 1.4826 * np.median(np.abs(r[k])) + 1
        s.c0 = b
    def pos(s, p): return s.S * (p[0] + p[2] * s.t) + s.C * (p[1] + p[3] * s.t) + s.z
    def lin(s, p, full=False):
        q = s.q; W = s.W * s.ok[q.tr][:, None]; sw = np.maximum(W.sum(1)[:, None], 1e-12); cen = lambda a: a - (W * a).sum(1)[:, None] / sw; P, G = [], []
        for v in (p[:4], p[4:8]): u = q.X - s.pos(v)[q.tr][:, None]; P.append(cen(q.at(q.T, u))); G.append(-cen(q.at(q.G, u)))
        y = cen(q.Y); g = G[0] * s.F[0][q.tr][:, None] + G[1] * s.F[1][q.tr][:, None] if hasattr(s, "F") else 0 * y; A = [P[0], P[1], g]; N = np.zeros((q.nt, 3, 3)); b = np.zeros((q.nt, 3))
        for i in range(3):
            b[:, i] = np.bincount(q.tr, (W * A[i] * y).sum(1), q.nt)
            for j in range(3): N[:, i, j] = np.bincount(q.tr, (W * A[i] * A[j]).sum(1), q.nt)
        N[:, 2, 2] += s.sj ** -2; N[:, 0, 0] += 1e-9; N[:, 1, 1] += 1e-9; N[~s.ok] = np.eye(3); x = np.linalg.solve(N, b[:, :, None])[:, :, 0]; r = (y - sum(x[:, i][q.tr][:, None] * A[i] for i in range(3))) * np.sqrt(W)
        if full: return x, np.linalg.inv(N), r
        return np.concatenate([r.ravel(), x[:, 2] / s.sj])
    def fit(s, E, N, f, pm=True, swap=False):
        c = s.c0; a = np.array([c[0] - f * E, c[1] - f * N, 0, 0, c[0] + (1 - f) * E, c[1] + (1 - f) * N, 0, 0.]); s.F = (np.full(s.q.nt, (1 - f) * np.median(s.q.F)), np.full(s.q.nt, f * np.median(s.q.F)))
        for it in range(4):
            free = np.arange(8) if pm and it > 0 else np.array([0, 1, 4, 5])
            def fun(v): p = a.copy(); p[free] = v; return s.lin(p)
            r = least_squares(fun, a[free], x_scale=np.where(free % 4 < 2, 1., .3), loss="soft_l1", f_scale=3., max_nfev=30); a[free] = r.x; x, V, e = s.lin(a, True); s.F = (np.maximum(x[:, 0], 0), np.maximum(x[:, 1], 0)); c2 = np.bincount(s.q.tr, (e ** 2).sum(1), s.q.nt) / np.maximum(np.bincount(s.q.tr, np.full(len(e), 11.), s.q.nt) - 3, 1); m = np.median(c2[s.ok]); s.ok = c2 < 4 * m + 1e-9
        x, V, _ = s.lin(a, True); s.rchi = m; s.cov = np.linalg.pinv(r.jac.T @ r.jac) * m; s.p = a; s.x = x; s.V = V * m; return a, np.sqrt(np.diag(s.cov))
def report(sid, E, N, f, name=""):
    s = Scene(sid); a, e = s.fit(E, N, f); D = a[4:] - a[:4]; J = np.hstack([-np.eye(4), np.eye(4)]); de = np.sqrt(np.diag(J @ s.cov @ J.T)); k = s.ok & (s.V[:, 0, 0] > 0); w = np.abs((s.S * D[0] + s.C * D[1])); k &= w > .35 * np.hypot(*D[:2])
    U = np.load(DATA + "thru.npy"); fv = np.array([s.q.c[s.q.tr == i][0] % 16 // 8 for i in range(s.q.nt)]); g = np.where(fv == 0, *[np.interp(s.t, U[0][np.isfinite(U[j])], U[j][np.isfinite(U[j])]) for j in (1, 2)]); h = np.exp(-g); s.x[:, :2] *= h[:, None]; s.V[:, :2, :2] *= (h ** 2)[:, None, None]      # raw counts to a constant throughput
    F1, F2 = s.x[k, 0], s.x[k, 1]; e1, e2 = np.sqrt(s.V[k, 0, 0]), np.sqrt(s.V[k, 1, 1]); o = dict(source_id=sid, name=name, n=int(s.ok.sum()), rchi=s.rchi, sep=np.hypot(*D[:2]), pa=np.degrees(np.arctan2(D[0], D[1])) % 360, share=np.median(F2 / (F1 + F2)), dpmE=D[2], dpmN=D[3], epm=np.hypot(*de[2:]) / 1.414, pmA=(a[2], a[3]), epmA=(e[2], e[3]), pmB=(a[6], a[7]), epmB=(e[6], e[7]))
    s.k = k; med = lambda F: np.median(F)
    for nm, F, er in (("A", F1, e1), ("B", F2, e2)): v = np.median(F); q = np.clip((F - v) / er, -5, 5); o["chi" + nm] = (q ** 2).sum() / (len(F) - 1); o["rms" + nm] = np.sqrt(max(np.mean((F - v) ** 2 - er ** 2), 0)) / v; o["err" + nm] = np.median(er) / v
    c = s.V[k, 0, 1]; l1, l2 = np.log(np.maximum(F1, .02 * np.median(F1)) / np.median(F1)), np.log(np.maximum(F2, .02 * np.median(F2)) / np.median(F2)); R = l2 - l1; eR = np.sqrt(np.maximum((e1 / np.median(F1)) ** 2 + (e2 / np.median(F2)) ** 2 - 2 * c / np.median(F1) / np.median(F2), 1e-9)); q = np.clip((R - np.average(R, weights=eR ** -2)) / eR, -5, 5); tot = np.log((F1 + F2) / np.median(F1 + F2)); o.update(nlc=int(k.sum()), chiR=(q ** 2).sum() / (len(q) - 1), rmsR=np.sqrt(max(np.average((R - np.average(R, weights=eR ** -2)) ** 2 - eR ** 2, weights=eR ** -2), 0)), errR=np.median(eR), rmstot=1.4826 * np.median(np.abs(tot - np.median(tot)))); s.lc = pd.DataFrame(dict(t=s.t[k], F1=F1, F2=F2, e1=e1, e2=e2, c=c, w=(s.S * D[0] + s.C * D[1])[k])).sort_values('t'); return o, s
