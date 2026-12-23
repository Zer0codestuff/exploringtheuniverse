"""Scene fit of a quasar pair: both points have positions on the sky (E, N at J2017.5, proper motion, parallax of B optional), every visit has free fluxes for A and B and every window its own background.
Uses the absolute sample positions of EPOCH_IMAGE, so the centre of every visit is tied to the sky. cal: check with ordinary quasars (one point)."""
import sys, os; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, pandas as pd, qsoimg as Q; from scipy.optimize import least_squares
from gdr4 import epochs
T = np.load("data/lensing/qso/lsf.npz")["T"]
def meta(s):
    """transit -> parallax factor along scan, in the order in which qsoimg.read keeps transits."""
    d = pd.read_parquet(f"data/cache/epoch/EPOCH_IMAGE/{s}.parquet"); return d
if __name__ == "__main__" and sys.argv[1] == "cal":
    S = pd.read_parquet("data/lensing/qso/S.parquet").set_index("source_id"); L = pd.read_csv("data/lensing/qso/list2.csv"); R = []
    for s in L[L.kind == "c"].source_id:
        d = Q.read(s)
        if not d: continue
        q = Q.Src(d, T); M = d[2]; t = np.array([M[q.tr == i, 4].mean() for i in range(q.nt)]); fov = np.array([M[q.tr == i, 1].mean() for i in range(q.nt)]); X = np.column_stack([np.sin(q.th), np.cos(q.th)]); k = np.ones(q.nt, bool)
        for _ in range(4): b = np.linalg.lstsq(X[k], q.x0[k], rcond=None)[0]; r = q.x0 - X @ b; k = np.abs(r) < 4 * 1.4826 * np.median(np.abs(r[k]))
        R += [(s, S.G[s], a, f, tt, th) for a, f, tt, th in zip(r[k], fov[k], t[k], q.th[k])]
    R = pd.DataFrame(R, columns="s G r fov t th".split()); R["g"] = np.round(R.G); R["p"] = np.digitize(R.t, Q.TB)
    O = np.zeros((2, 3))
    for _ in range(3): c = R.groupby(["fov", "p"]).r.median(); O += np.array([[c[(f, p)] for p in range(3)] for f in (0., 1.)]); R["r"] = R.r - [c[(f, p)] for f, p in zip(R.fov, R.p)]; R["r"] = R.groupby("s").apply(lambda x: x.r - np.column_stack([np.sin(x.th), np.cos(x.th)]) @ np.linalg.lstsq(np.column_stack([np.sin(x.th), np.cos(x.th)]), x.r, rcond=None)[0]).reset_index(level=0, drop=True)
    np.save("data/lensing/qso/zero.npy", O); print("zero points", O.round(2).tolist())
    print("rms of the one-point centre about a fixed sky position (mas):", R.groupby("g").r.agg(lambda v: 1.4826 * np.median(np.abs(v))).round(3).to_dict()); print("offset by field of view and period:", R.groupby(["fov", "p"]).r.median().round(3).to_dict())
class Scene:
    def __init__(s, sid, sj=.45):
        d = Q.read(sid); s.q = q = Q.Src(d, T); Z = np.load("data/lensing/qso/zero.npy"); M = d[2]; s.t = np.array([M[q.tr == i, 4].mean() for i in range(q.nt)]); p = np.digitize(s.t, Q.TB); fv = np.array([M[q.tr == i, 1][0] for i in range(q.nt)]).astype(int); s.z = Z[fv, p]; s.sj = sj; s.S, s.C = np.sin(q.th), np.cos(q.th); s.W = q.W.copy(); s.ok = np.ones(q.nt, bool)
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
    U = np.load('data/lensing/qso/thru.npy'); fv = np.array([s.q.c[s.q.tr == i][0] % 16 // 8 for i in range(s.q.nt)]); g = np.where(fv == 0, *[np.interp(s.t, U[0][np.isfinite(U[j])], U[j][np.isfinite(U[j])]) for j in (1, 2)]); h = np.exp(-g); s.x[:, :2] *= h[:, None]; s.V[:, :2, :2] *= (h ** 2)[:, None, None]      # raw counts to a constant throughput
    F1, F2 = s.x[k, 0], s.x[k, 1]; e1, e2 = np.sqrt(s.V[k, 0, 0]), np.sqrt(s.V[k, 1, 1]); o = dict(source_id=sid, name=name, n=int(s.ok.sum()), rchi=s.rchi, sep=np.hypot(*D[:2]), pa=np.degrees(np.arctan2(D[0], D[1])) % 360, share=np.median(F2 / (F1 + F2)), dpmE=D[2], dpmN=D[3], epm=np.hypot(*de[2:]) / 1.414, pmA=(a[2], a[3]), epmA=(e[2], e[3]), pmB=(a[6], a[7]), epmB=(e[6], e[7]))
    s.k = k; med = lambda F: np.median(F)
    for nm, F, er in (("A", F1, e1), ("B", F2, e2)): v = np.median(F); q = np.clip((F - v) / er, -5, 5); o["chi" + nm] = (q ** 2).sum() / (len(F) - 1); o["rms" + nm] = np.sqrt(max(np.mean((F - v) ** 2 - er ** 2), 0)) / v; o["err" + nm] = np.median(er) / v
    c = s.V[k, 0, 1]; l1, l2 = np.log(np.maximum(F1, .02 * np.median(F1)) / np.median(F1)), np.log(np.maximum(F2, .02 * np.median(F2)) / np.median(F2)); R = l2 - l1; eR = np.sqrt(np.maximum((e1 / np.median(F1)) ** 2 + (e2 / np.median(F2)) ** 2 - 2 * c / np.median(F1) / np.median(F2), 1e-9)); q = np.clip((R - np.average(R, weights=eR ** -2)) / eR, -5, 5); tot = np.log((F1 + F2) / np.median(F1 + F2)); o.update(nlc=int(k.sum()), chiR=(q ** 2).sum() / (len(q) - 1), rmsR=np.sqrt(max(np.average((R - np.average(R, weights=eR ** -2)) ** 2 - eR ** 2, weights=eR ** -2), 0)), errR=np.median(eR), rmstot=1.4826 * np.median(np.abs(tot - np.median(tot)))); s.lc = pd.DataFrame(dict(t=s.t[k], F1=F1, F2=F2, e1=e1, e2=e2, c=c, w=(s.S * D[0] + s.C * D[1])[k])).sort_values('t'); return o, s
if __name__ == "__main__" and sys.argv[1] == "run":
    S = pd.read_parquet("data/lensing/qso/S.parquet").set_index("source_id"); d = pd.read_csv("data/lensing/qso/img.csv").drop_duplicates("source_id"); d = d[(d.pair > 100) & (d.sep < 480) & (d.f > .055) & (d.sep > 50) & (d.n_pair < .5 * d.pair)]; O = []
    for r in d.itertuples():
        try: o, _ = report(r.source_id, r.sep * np.sin(np.radians(r.pa)), r.sep * np.cos(np.radians(r.pa)), r.f, S.name[r.source_id])
        except Exception as x: print(r.source_id, repr(x)[:100]); continue
        O.append(dict(o, G=S.G[r.source_id], z=S.z[r.source_id]))
    o = pd.DataFrame(O).sort_values("sep"); o.to_pickle("data/lensing/qso/scene.pkl"); o["sig"] = np.hypot(o.dpmE, o.dpmN) / o.epm
    for c in ("pmA", "epmA", "pmB", "epmB"): o[c] = o[c].apply(lambda v: "%.1f,%.1f" % v)
    print(o[["name", "G", "z", "n", "rchi", "sep", "pa", "share", "dpmE", "dpmN", "epm", "sig", "pmA", "epmA", "pmB", "epmB", "chiA", "rmsA", "errA", "chiB", "rmsB", "errB", "nlc", "chiR", "rmsR", "errR", "rmstot"]].drop(columns=["epmA", "epmB"]).round(2).to_string())
