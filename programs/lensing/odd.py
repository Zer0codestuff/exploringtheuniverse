"""Bright stars whose motion no single binary orbit explains: odd.py nproc [maxfiles]   -> data/lensing/odd/<file>.parquet
G < 13, 45+ transits, best simple model of the scan (single lens, circular orbit, quintic) removes 70% of the chi2 but leaves more than 3 per transit. Visit-merged astrometry (1D, along scan), 2 ln L with a visit noise sv fitted separately for every model:
L1 one eccentric Kepler; Lh plus scan-angle harmonics 2 to 4 (blend systematics, 6 terms); Lp plus cubic motion (distant third body, 4 terms); L2 two Keplers (7 more terms); L2s the same second orbit search on shuffled 1-Kepler residuals (null)."""
import os, sys, time, traceback, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, chan_a, ofit, refine
from scipy.optimize import least_squares
OUT = R + "/data/lensing/odd"; SV = np.array([0., .03, .06, .1, .17, .3, .5, .9, 1.6, 3., 6.]); FQ = np.arange(.12, 24., .05)
def like(X, y, s, full=False):
    b = (1e30,)
    for sv in SV:
        w = 1 / np.sqrt(s ** 2 + sv ** 2); p = np.linalg.lstsq((X * w).T, y * w, rcond=None)[0]; r = y - p @ X; L = np.minimum((r * w) ** 2, 36).sum() - 2 * np.log(w).sum()
        if L < b[0]: b = (L, sv, p, r)
    return b if full else b[0]
def kc(t, S, C, P, e, tau): Z = np.empty((9, len(t))); refine.kep_cols(t, S, C, len(t), P, e, tau, Z); return Z[5:]
def peaks(Q, yp, t, S, C, w, F, n):
    g = np.empty(len(F))
    for i, f in enumerate(F): c, z = np.cos(2 * np.pi * f * t), np.sin(2 * np.pi * f * t); A = (np.array([c * S, c * C, z * S, z * C]) * w).T; A = A - Q @ (Q.T @ A); g[i] = np.linalg.norm(np.linalg.qr(A)[0].T @ yp) ** 2
    return [F[i] for i in np.argsort(-g) if (i == 0 or g[i] >= g[i - 1]) and (i == len(g) - 1 or g[i] >= g[i + 1])][:n]
FS = np.arange(.12, 36., .05)
def first(X5, t, S, C, fw, y, s, fl=(.3, .05), n=5, mm=(1., 2.)):
    """Best single orbit, periods from 10 days: the grid of refine.kepler starts at 0.5 yr, so the strongest circular peaks (and twice their period) are added as starting points."""
    k = None
    for f in fl:
        w = 1 / np.hypot(s, f); Q = np.linalg.qr((X5 * w).T)[0]; yp = y * w - Q @ (Q.T @ (y * w))
        for fr in peaks(Q, yp, t, S, C, w, FS, n):
            for m in mm:
                c, q, p, r = refine.kepler(t, S, C, fw, y, w, np.ones((1, len(t)), np.bool_), m / fr, 0.); z = like(np.vstack([X5, kc(t, S, C, *q)]), y, s, True)
                if k is None or z[0] < k[0]: k = z + (q,)
    return k
def second(X5, t, S, C, y, s, k1, sv):
    """Best second orbit; both orbits refined together. Returns 2lnL, parameters, coefficients, residuals."""
    w = 1 / np.sqrt(s ** 2 + sv ** 2); X9 = np.vstack([X5, kc(t, S, C, *k1)]); Q = np.linalg.qr((X9 * w).T)[0]; yp = y * w - Q @ (Q.T @ (y * w)); pk = peaks(Q, yp, t, S, C, w, FQ, 4); best = None
    lo = np.array([np.log(.05), 0, -60, np.log(.05), 0, -60]); hi = np.array([np.log(40), .95, 60, np.log(40), .95, 60])
    def fun(q):
        X = np.vstack([X5, kc(t, S, C, np.exp(q[0]), q[1], q[2]), kc(t, S, C, np.exp(q[3]), q[4], q[5])]); A = (X * w).T; p = np.linalg.lstsq(A, y * w, rcond=1e-9)[0]; return y * w - A @ p
    for i in pk:
        P = 1 / i
        for e, h in ((.1, .25), (.1, .75), (.5, 0.), (.5, .33), (.5, .67)):
            q0 = np.clip([np.log(k1[0]), min(k1[1], .94), k1[2], np.log(P), e, h * P], lo + 1e-6, hi - 1e-6)
            try: o = least_squares(fun, q0, bounds=(lo, hi), x_scale=[.05, .1, .1 * k1[0], .05, .1, .1 * P], loss="soft_l1", f_scale=3., max_nfev=40)
            except Exception: continue
            if best is None or o.cost < best.cost: best = o
    if best is None: return None
    q = best.x; X = np.vstack([X5, kc(t, S, C, np.exp(q[0]), q[1], q[2]), kc(t, S, C, np.exp(q[3]), q[4], q[5])]); return like(X, y, s, True) + (q,)
def star(v, seed=0, null=False):
    V = ofit.visits(v, 0.); t, th, y, s, _, fw, pE, pN = V; n = len(t); s = np.hypot(s, .02); S, C = np.sin(th), np.cos(th); X5 = np.array([S, C, fw, t * S, t * C]); L0 = like(X5, y, s)
    if n < 24: return None
    k = first(X5, t, S, C, fw, y, s, (.05,), 2, (1.,)); good = np.median(np.abs(k[3] / s)) * 1.4826 < 2.5 and k[1] < .1
    if not good: k = first(X5, t, S, C, fw, y, s)
    L1, sv1, p1, r1, q1 = k; o = dict(nv=n, L0=L0, L1=L1, sv1=sv1, P1=q1[0], e1=q1[1], T1=q1[2], a1=np.sqrt((p1[5:] ** 2).sum() / 2), chi1=np.median(np.abs(r1 / s)) * 1.4826, rms1=np.sqrt((r1 ** 2).mean()), plx=p1[2])
    if o["chi1"] < 2.5 and sv1 < .1: return o
    K = kc(t, S, C, *q1); H = np.array([g(m * th) for m in (2, 3, 4) for g in (np.sin, np.cos)]); o["Lh"] = like(np.vstack([X5, K, H]), y, s); o["Lh0"] = like(np.vstack([X5, H]), y, s); o["Lp"] = like(np.vstack([X5, K, t ** 2 * S, t ** 2 * C, t ** 3 * S, t ** 3 * C]), y, s)
    z = second(X5, t, S, C, y, s, q1, sv1)
    if z is None: return o
    q = z[4]; p = z[2]; o.update(L2=z[0], sv2=z[1], rms2=np.sqrt((z[3] ** 2).mean()), chi2=np.median(np.abs(z[3] / s)) * 1.4826, plx2=p[2], Pa=np.exp(q[0]), ea=q[1], Ta=q[2], Pb=np.exp(q[3]), eb=q[4], Tb=q[5], **{f"k{i}": x for i, x in enumerate(p[5:])})
    if null: g = np.random.default_rng(seed); z = second(X5, t, S, C, y - r1 + g.permutation(r1), s, q1, sv1); o["L2s"] = z[0] if z else np.nan
    return o
def one(nm):
    try:
        a = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet"); s = pd.read_parquet(f"{store.OUT}/src/{nm}.parquet", columns=["g"]); m = a[["c9", "cl", "co"]].min(axis=1).values; ix = np.where((s.g.values < 13) & (a.nt.values >= 45) & (m > 3 * a.nt.values) & (m < .3 * a.c5.values))[0]; out = []
        if len(ix):
            d, s = store.load(nm)
            for i in ix:
                v, _ = chan_a.star(d, i); o = star(v, int(i), True)
                if o: out.append(dict(source_id=int(s.source_id[i]), i=int(i), g=s.g[i], nue=s.nueff[i], file=nm, **o))
        pd.DataFrame(out).to_parquet(f"{OUT}/{nm}.parquet"); return nm, len(ix), len(out), ""
    except Exception: return nm, 0, 0, traceback.format_exc()[-400:]
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); T0 = time.time(); F = N = 0; done = {x[:-8] for x in os.listdir(OUT)}; todo = [f[:-8] for f in sorted(os.listdir(store.OUT + "/stat")) if f.endswith(".parquet") and f[:-8] not in done]; todo = todo[:int(sys.argv[2])] if len(sys.argv) > 2 else todo
    with mp.get_context("spawn").Pool(int(sys.argv[1])) as p:
        for r in p.imap_unordered(one, todo):
            F += 1; N += r[1]
            if r[3]: print(r[0], r[3].replace("\n", "|"), flush=True)
            if F % 50 == 0 or F == len(todo): print(time.strftime("%T"), F, "of", len(todo), "stars", N, f"{F/(time.time()-T0)*3600:.0f} files/h", flush=True)
