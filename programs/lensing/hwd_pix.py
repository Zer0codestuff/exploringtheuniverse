"""Audit (a): is there a second point with 7% of the light next to 312030271703261440? Raw 18-sample windows, own line-spread functions (field of view x CCD row x strip) from red stars of the same brightness; position free in every window (CCD), so only the SHAPE counts.
Statistic: chi2(two points, share 0.07 at rho, PA) - chi2(one point), smallest over PA. Compared with the same number for reference stars, plain and with an injected second point."""
import sys; sys.argv = ["x", "none"]; sys.path[:0] = [".", "programs/lensing"]; import numpy as np, pandas as pd, multiprocessing as mp; import qsoimg as Q; from scipy.interpolate import LSQUnivariateSpline; H = Q.H; HOST = 312030271703261440; ERR = .006; F0 = .07
def read(s):
    z = np.load(f"data/planets/win/{s}.npz"); m = z["m"]; t = z["tid"]; y = m[:, 11:29] - 0; ok = np.isfinite(y).all(1) & (m[:, 2] >= 2) & (m[:, 2] <= 9) & (m[:, 3] == 0); y, m, t = y[ok], m[ok], t[ok]; pk = y.argmax(1); k = (pk > 3) & (pk < 14); y, m, t = y[k], m[k], t[k]; X = m[:, 5:6] + m[:, 6:7] * np.arange(18); tr = np.arange(len(t)); return dict(Y=y, X=X, tr=tr, c=(((m[:, 0] - m[:, 0].min()) > 0).astype(int) if 0 else (m[:, 0].astype(int) % 2)) * 56 + (m[:, 1].astype(int) - 1) * 8 + m[:, 2].astype(int) - 2, th=m[:, 4], tid=t, m=m)
class S(Q.Src):
    def __init__(s, d, T, it=12):
        s.Y, s.X, s.c = d["Y"], d["X"], d["c"]; _, s.tr = np.unique(d["tr"], return_inverse=True); s.nt = s.tr.max() + 1; s.th = np.array([d["th"][s.tr == i].mean() for i in range(s.nt)]); s.T = T; s.G = np.gradient(T, H, axis=1); pk = np.clip(s.Y - s.Y.min(1)[:, None], 0, None); s.W = 1e4 / (np.maximum(s.Y, 1) + 20 + (ERR * pk) ** 2); s.Y = s.Y / 100      # units of 100 electrons: solve() has absolute floors made for faint quasars
        s.x0 = np.array([np.median(s.X[s.tr == i][np.arange((s.tr == i).sum()), s.Y[s.tr == i].argmax(1)]) for i in range(s.nt)]); s.x0, s.c1 = s.solve(None, s.x0, it); s.dof = s.Y.size - 2 * len(s.Y) - s.nt; s.sc = s.c1.sum() / s.dof
def learn(D, it=7):
    T = np.tile(np.exp(-.5 * (H / 75.) ** 2), (112, 1))
    for n in range(it):
        U, V, C, R = [], [], [], []
        for d in D:
            s = S(d, T, 12 if n < 2 else 5); u = s.X - s.x0[s.tr][:, None]; p = s.shape(None, s.x0)[0]; W = s.W; pc, yc = p - (W * p).sum(1)[:, None] / W.sum(1)[:, None], s.Y - (W * s.Y).sum(1)[:, None] / W.sum(1)[:, None]; F = np.maximum((W * pc * yc).sum(1) / (W * pc * pc).sum(1), 1); bg = (W * (s.Y - F[:, None] * p)).sum(1) / W.sum(1); pk = s.Y.max(1) - s.Y.min(1); k = (F > .5 * pk) & (F < 2.5 * pk); U.append(u[k].ravel()); V.append(((s.Y - bg[:, None]) / F[:, None])[k].ravel()); C.append(np.repeat(s.c[k], 18)); R.append(s.sc)
        R = np.array(R); g = R < 2.5 * np.median(R); U, V, C = (np.concatenate([a for a, q in zip(L, g) if q or n < 2]) for L in (U, V, C)); N = []
        for c in range(112):
            k = (C == c) & (np.abs(U) < 540); o = np.argsort(U[k]); x, v = U[k][o], V[k][o]
            if len(x) < 1500: N.append(T[c]); continue
            kn = np.r_[-450:-250:50, -250:-150:20, -150:151:12, 170:251:20, 300:451:50].astype(float); kn = kn[(kn > x[60]) & (kn < x[-60])]; w = np.ones(len(x))
            for _ in range(4): z = LSQUnivariateSpline(x + 1e-7 * np.arange(len(x)), v, kn, w=np.sqrt(w), k=3); r = v - z(x); sd = 1.4826 * np.median(np.abs(r[np.abs(x) < 150])) + 1e-6; w = 1 / (1 + (r / (3 * sd)) ** 2)
            lo, hi = x[60], x[-60]; y = z(np.clip(H, lo, hi)); y = y - .5 * (y[0] + y[-1]); N.append(y / y.max())
        T = np.where(np.isfinite(N).all(1)[:, None], N, T); print("round", n, "stars", len(D), "reduced chi2 16,50,84%", np.percentile(R, [16, 50, 84]).round(2), flush=True)
    return T
RHO = (40, 50, 60, 75, 90, 105, 120, 150, 200, 250, 300, 400, 500, 600); PA = np.arange(0, 2 * np.pi, np.pi / 8)
def dchi(s, rho, f=F0): return np.array([s.solve(("p", rho * np.sin(a), rho * np.cos(a), f, s.th), s.x0, 2)[1].sum() - s.c1.sum() for a in PA]) / max(s.sc, 1)
def inject(d, s, rho, a, f=F0):
    w = rho * np.cos(s.th - a); two = s.shape(("p", rho * np.sin(a), rho * np.cos(a), f, s.th), s.x0)[0]; one = s.shape(None, s.x0)[0]; return {**d, "Y": np.maximum(d["Y"] + s.F[s.tr][:, None] * (two - one) * 100, 1.)}
def job(i):
    d = read(i); s = S(d, T); o = {}; rg = np.random.default_rng(i % 2 ** 31)
    for r in RHO: o[r] = dchi(s, r); a = rg.uniform(0, 6.28); z = S(inject(d, s, r, a), T); o[r, "inj"] = dchi(z, r)
    return i, s.sc, len(d["Y"]), o
if __name__ == "__main__":
    r = pd.read_csv("data/lensing/hwd/refwin.csv"); r = r[(r.source_id != HOST) & (r.ns == 18) & (r.mp <= 1)]; good = r[(r.amp < .08) & r.ruwe.between(.85, 1.15) & r.c.between(1.6, 3.2)]; extra = r[r.ruwe.isna() & r.c.between(1.9, 2.8)].sample(60, random_state=1); ids = good.source_id.tolist() + extra.source_id.tolist(); print(len(good), "+", len(extra)); D = {i: read(i) for i in ids}; D = {i: d for i, d in D.items() if len(d["Y"]) > 200}; T = learn(list(D.values())); np.savez("data/lensing/hwd/lsf18.npz", T=T, ids=np.array(list(D)))
    with mp.Pool(3) as p: R = p.map(job, [HOST] + list(D), chunksize=2)
    pd.to_pickle(R, "data/lensing/hwd/pix.pkl"); h = R[0]; print("host reduced chi2", h[1], "windows", h[2]); K = [x for x in R[1:] if x[1] < 2.5 * np.median([y[1] for y in R[1:]])]; print(len(K), "reference stars")
    for r in RHO: m = h[3][r].min(); a = np.array([x[3][r].min() for x in K]); j = np.array([x[3][r, "inj"].min() for x in K]); print(f"rho {r:3d}: host: smallest chi2 rise with a 7% point {m:8.1f} (over directions max {h[3][r].max():.0f}) | reference plain median {np.median(a):.1f}, 2.5% {np.percentile(a, 2.5):.1f} | with a real 7% point: median {np.median(j):.1f}, 97.5% {np.percentile(j, 97.5):.1f}; share of those above the host's value {np.mean(j >= m):.3f}", flush=True)
