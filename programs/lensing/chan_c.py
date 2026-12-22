"""Channel C: second pass over all G < 16 stars, led by the light curve and tolerant of underestimated errors, long events and events cut by the ends of the Gaia data.
chan_c.py run nproc [maxfiles] -> data/lensing/jc/<name>.parquet (columns of chan_a.COL). chan_c.py test -> the DR4 table events only.
Stage 1 (scan table): motion not linear, (c5 - best of c9, lens) / reduced chi2 > 20. Stage 2 (light curve): point-lens shape, brightening or fading, removes more than half of the scatter (ratio > 2 after a fine search) and more than 50 noise units (one point per day);
tE from 0.05 to 3.5 yr, peak up to 2.5 yr outside the data. Stage 3: this shape, moved in some direction, must explain part of the position residuals (gain / reduced chi2 > 20); joint fit with the real and the mirror lens from the best directions and from the scan solution; Kepler orbit for the survivors.
Stars that already have a row in ja20 are fitted again: the better solution is kept by final2.py (each selection is applied to both tables)."""
import os, sys, time, glob, traceback, numpy as np, pandas as pd, multiprocessing as mp
from numba import njit
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, lc, scan, joint, refine, ephem, chan_a
from scan import qr, solve; from refine import lens_vec
OUT = R + "/data/lensing/" + os.environ.get("JC", "jc"); COL = chan_a.COL
def grid():
    g = []
    for tE in (.05, .1, .2, .4, .8, 1.6, 3.2):
        for u0 in (.15, .5, 1., 2., 3.5):
            st = .75 * tE * max(u0, .6)
            for t0 in np.arange(-3. - min(2.5, 1.2 * tE), 2.6 + min(2.5, 1.2 * tE) + st, st): g.append((t0, tE, u0))
    return np.array(g)
GRID = grid()
@njit(cache=True, fastmath=True)
def shape(t, t0, tE, u0, d):
    for i in range(len(t)): x = (t[i] - t0) / tE; u2 = x * x + u0 * u0; d[i] = -1.0857362 * np.log((u2 + 2) / np.sqrt(u2 * (u2 + 4)))
@njit(cache=True, fastmath=True)
def fit1(m, d, cap):
    """Scatter of m - d (unit amplitude) around its mean, residuals capped."""
    n = len(m); a = 0.
    for i in range(n): a += m[i] - d[i]
    a /= n
    for z in range(2):
        b = 0.; w = 0.
        for i in range(n): r = (m[i] - d[i] - a) / cap; v = 1 / (1 + 4 * r * r); b += v * (m[i] - d[i]); w += v
        a = b / w
    c = 0.
    for i in range(n): r = m[i] - d[i] - a; c += min(r * r, cap * cap)
    return c
@njit(cache=True)
def bump(t, m0, GRID):
    """[ratio, gain, t0, tE, u0] for brightening (row 0) and fading (row 1)."""
    out = np.zeros((2, 5)); n = len(t); s2 = (1.4826 * np.median(np.abs(np.diff(m0))) / 1.41421) ** 2 + .001 ** 2; md = np.median(m0); v = ((m0 - md) ** 2).sum()
    if v < 2.2 * n * s2: return out
    d = np.empty(n); x = np.sort(np.abs(m0 - md)); cap = max(5 * np.sqrt(s2), .5 * x[int(.95 * n)]); z = np.zeros(n); c0 = v
    amp0 = md - np.min(m0); amp1 = np.max(m0) - md; FF = np.empty((2, len(GRID))); mr = 2 * md - m0
    for j in range(len(GRID)):
        u = GRID[j, 2]; shape(t, GRID[j, 0], GRID[j, 1], u, d); hid = GRID[j, 0] > t[0] and GRID[j, 0] < t[-1] and u > 2.5; FF[0, j] = 1e30 if hid and amp0 > .2 else fit1(m0, d, cap); FF[1, j] = 1e30 if hid and amp1 > .2 else fit1(mr, d, cap)
    for q in range(2):
        m = m0 if q == 0 else mr; F = FF[q]
        o = np.argsort(F)[:4]; best = 1e30; bx = GRID[o[0]].copy()
        if c0 / max(F[o[0]], n * s2) < 1.25: continue
        for j in o:
            y = GRID[j].copy(); y[1] = np.log(y[1]); f = F[j]; st = np.array([.25 * GRID[j, 1], .35, .3 * GRID[j, 2]])
            for it in range(60):
                imp = False
                for a in range(3):
                    for sg in (-1., 1.):
                        w = y.copy(); w[a] += sg * st[a]
                        if w[2] < .005 or w[2] > 6 or w[1] < -3.5 or w[1] > 1.5 or w[0] < t[0] - 3 or w[0] > t[-1] + 3: continue
                        shape(t, w[0], np.exp(w[1]), w[2], d); c = fit1(m, d, cap)
                        if c < f: f = c; y = w; imp = True
                if not imp:
                    st = st * .5
                    if st[1] < .02: break
            if f < best: best = f; bx = np.array([y[0], np.exp(y[1]), y[2]])
        r2 = max(best / n, s2); out[q, 0] = c0 / n / r2; out[q, 1] = (c0 - best) / r2; out[q, 2:] = bx
    return out
@njit(cache=True)
def days(t, m):
    """Mean over transits less than one day apart."""
    n = len(t); a = np.empty(n); b = np.empty(n); k = -1; c = 0
    for i in range(n):
        if k < 0 or t[i] - a[k] / c > 1 / 365.25:
            if k >= 0: a[k] /= c; b[k] /= c
            k += 1; a[k] = t[i]; b[k] = m[i]; c = 1
        else: a[k] += t[i]; b[k] += m[i]; c += 1
    a[k] /= c; b[k] /= c; return a[:k + 1], b[:k + 1]
def good(b): return (b[:, 0] > 2.) & (b[:, 1] > 50)
@njit(cache=True, error_model="numpy")
def directions(t, th, y, s, x, fw, pE, pN, shp):
    """Astrometric chi2 gain of the light-curve shape (t0, tE, u0) for 16 directions, both signs of u0 and four parallaxes, with a positive Einstein radius. Rows: gain / reduced chi2, t0, ln tE, u0, phi, ln piE."""
    n = len(t); S = np.sin(th); C = np.cos(th); W = 1 / np.sqrt(s ** 2 * np.maximum(x, 1.) + scan.FLOOR ** 2); X = np.empty((6, n)); X[0] = S; X[1] = C; X[2] = fw; X[3] = t * S; X[4] = t * C; k = np.ones(n, np.bool_); D = np.empty(n); dm = np.empty(n); out = np.zeros((128, 6)); c = 0
    p, r = solve(X, y, W, k, n, 5); a = np.median(np.abs(r)) * 1.4826
    for i in range(n): k[i] = np.abs(r[i]) < 6 * max(a, 1.)
    Q = qr(X, W, k, n, 5); w = W * k; yp = y * w
    for a_ in range(5): yp = yp - (Q[a_] * yp).sum() * Q[a_]
    c5 = (yp * yp).sum(); nn = k.sum()
    for sg in (1., -1.):
        for pi in (.02, .08, .25, .7):
            for f in range(16):
                q = np.array([shp[0], np.log(shp[1]), sg * shp[2], f * np.pi / 8, np.log(pi)]); lens_vec(q, t, S, C, pE, pN, n, D, dm)
                for i in range(n): D[i] *= w[i]
                for a_ in range(5): D -= (Q[a_] * D).sum() * Q[a_]
                z = (D * yp).sum(); g = z * z / ((D * D).sum() + 1e-12) if z > 0 else 0.; out[c, 0] = g / max((c5 - g) / max(nn - 9, 5), 1.); out[c, 1:] = q; c += 1
    return out
def chain(v, r, tp, m, ra, de, b):
    out = np.full(len(COL) - 2 - len(scan.COLS), np.nan); S = []
    for q in range(2):
        if good(b)[q]:
            z = directions(*v, b[q, 2:]); o = np.argsort(-z[:, 0]); z = z[o]
            if z[0, 0] < 20: continue
            S += [z[0, 1:]] + [y[1:] for i, y in enumerate(z[1:40]) if min(abs(np.angle(np.exp(1j * (y[4] - x[4])))) + 3 * (y[3] != x[3]) + abs(y[5] - x[5]) / 3 for x in z[:i + 1]) > .8][:4]
    if not S: return out
    if np.isfinite(r[4]) and np.isfinite(r[6]): S += joint.starts([(r[6], r[7], r[8], r[10], .1)]).tolist()[:4]
    S = np.array(S); pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de); A = (*v, tp, m, np.full(len(m), .001), pE, pN); p = joint.joint(*A, 1., S); q = joint.joint(*A, -1., S); out[2:18] = p; out[18:34] = q; alt = np.nanmin([r[1], r[2], r[3], r[5]])
    if not np.isfinite(p[0]) and not np.isfinite(q[0]): return out
    z = p if not q[0] < p[0] else q; out[37] = chan_a.nev(v[0], z[3], z[4], z[5]); out[38] = chan_a.nev(tp, z[3], z[4], z[5]); ea = max(z[1] / (len(v[0]) - 10), 1.); ep = max(z[2] / (len(m) - 4), 1.)
    if (z[11] - z[2]) / ep > 50 and (r[1] - z[1]) / ea > 30 and ea < 8 and ep < 8:
        t = v[0]; W = 1 / np.sqrt(v[3] ** 2 * np.maximum(v[4], 1.) + scan.FLOOR ** 2); P = float(r[11]) if r[11] > .05 else 1.
        c, k, _, _ = refine.kepler(t, np.sin(v[1]), np.cos(v[1]), v[5], v[2], W, np.ones((1, len(t)), np.bool_), P, z[1] - 20 * ea); out[34:37] = c, k[0], k[1]
    return out
_ix = None
def one(a):
    global _ix
    nm, only = a; t0 = time.time()
    try:
        if _ix is None: _ix = lc.index()
        s = pd.read_parquet(f"{store.OUT}/src/{nm}.parquet", columns=["source_id"]).source_id.values; a = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet").values.astype(float); g = np.fmin(a[:, 3], a[:, 4]); red = np.maximum(np.fmin(g, a[:, 5]) / a[:, 0], 1.)
        k = (a[:, 1] - g) / red > 20
        if only is not None: k &= np.isin(s, only)
        ix = np.where(k)[0]; L = lc.get(s[ix], _ix); T = []
        for i in ix:
            z = L.get(int(s[i]))
            if z is None: continue
            j = np.isfinite(z[1]); tp, m = z[0][j], z[1][j]; j = np.argsort(tp)
            if len(j) < 15: continue
            b = bump(*days(tp[j], m[j]), GRID)
            if good(b).any(): T.append(i)
        out = []
        if T:
            d, src = store.load(nm)
            for i in T:
                v, bad = chan_a.star(d, i); tp, m = chan_a.clean(*L[int(s[i])], bad)
                if len(tp) < 15 or len(v[0]) < 15: continue
                b = bump(*days(tp, m), GRID)
                if good(b).any(): out.append(np.r_[i, len(tp), a[i], chain(v, a[i], tp, m, src.ra0[i], src.dec0[i], b)])
        o = pd.DataFrame(np.array(out).reshape(-1, len(COL)), columns=COL); q = o.i.values.astype(int); o.insert(0, "source_id", s[q]); o["g"] = src.g.values[q] if len(o) else []; o["file"] = nm; o = o[o.p_c.notna()]
        if only is None: o.to_parquet(f"{OUT}/{nm}.parquet")
        return nm, len(s), len(ix), len(T), len(o), time.time() - t0, "", o if only is not None else None
    except Exception: return nm, 0, 0, 0, 0, time.time() - t0, traceback.format_exc()[-600:], None
if __name__ == "__main__":
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 3; T0 = time.time()
    if sys.argv[1] == "test":
        import cuts_v2; K = pd.read_parquet(R + "/data/lensing/known_eff.parquet"); ids = K.source_id.values; F = [f[:-8] for f in os.listdir(store.OUT + "/src") if f.endswith(".parquet")]; rg = {}
        todo = [f for f in F if np.isin(pd.read_parquet(f"{store.OUT}/src/{f}.parquet", columns=["source_id"]).source_id.values, ids).any()]
        with mp.get_context("spawn").Pool(n) as p: r = p.map(one, [(f, ids) for f in todo], chunksize=1)
        for z in r:
            if z[6]: print(z[0], z[6])
        o = pd.concat([z[7] for z in r if z[7] is not None and len(z[7])], ignore_index=True); o.to_parquet(R + "/data/lensing/jc_known.parquet"); f = cuts_v2.feats(o, "p"); o["t2"] = cuts_v2.tier2(f); k5 = K[K.sn > 5].source_id
        print("files", len(todo), f"{time.time()-T0:.0f} s; known with DPAC S/N > 5:", len(k5), "reach the joint fit", o.source_id.isin(k5).sum(), "tier 2", (o.t2 & o.source_id.isin(k5)).sum(), "| all known tier 2", o.t2.sum(), "mirror", cuts_v2.tier2(cuts_v2.feats(o, "m")).sum()); sys.exit()
    os.makedirs(OUT, exist_ok=True); done = {x[:-8] for x in os.listdir(OUT)}; todo = [x[:-8] for x in sorted(os.listdir(store.OUT + "/stat")) if x.endswith(".parquet") and x[:-8] not in done]; mx = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
    if mx < 10 ** 9: todo = [todo[i] for i in np.random.default_rng(5).permutation(len(todo))[:mx]]
    S = np.zeros(4)
    with mp.get_context("spawn").Pool(n) as pool:
        for F, r in enumerate(pool.imap_unordered(one, [(x, None) for x in todo]), 1):
            S += r[1:5]
            if r[6]: print(r[0], r[6].replace("\n", "|"), flush=True)
            if F % 100 == 0 or F == len(todo): print(time.strftime("%T"), F, f"stars {S[0]/1e6:.2f}M moving {S[1]/1e6:.2f}M shape {S[2]:.0f} joint {S[3]:.0f}  {F/(time.time()-T0)*3600:.0f} files/h", flush=True)
