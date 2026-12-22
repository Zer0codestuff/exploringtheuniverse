"""Channel A: G < 16 stars, joint astrometry (golden epochs) + light curve (photpass). Real lens (p_*) and mirror lens (m_*) on the same stars.
chan_a.py run nproc [maxfiles]        -> data/lensing/ja20/<name>.parquet  (one row per star whose scan prefers a lens or whose light curve has a bump or dip shape at the same time)
chan_a.py inject nproc nstars out     -> injections (sg=+1) through the identical chain, one row per injected star with stage flags
Stages: scan cut (c5-cl > 40, c9-cl > 15, co-cl > -15) -> light-curve filter (shape improvement DP > 45 near the scan epoch, either sign) -> joint fits -> Kepler for joint survivors."""
import os, sys, time, traceback, numpy as np, pandas as pd, pyarrow.parquet as pq, multiprocessing as mp
from numba import njit
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, lc, scan, joint, refine, ephem, phot
from inject import inject
OUT = R + "/data/lensing/ja20"; JN = "c ca cp t0 tE u0 phi piE thE plx G0 c0 noise rms k ek".split()
COL = ["i", "nph"] + ["s_" + x for x in scan.COLS] + ["Lp", "Lm"] + ["p_" + x for x in JN] + ["m_" + x for x in JN] + ["ck", "kP", "ke", "nev", "nevp"]

@njit(cache=True, fastmath=True)
def lcfilt(tp, m, t0, tE):
    """Light-curve improvement (capped chi2) of the best point-lens shape near (t0, tE) over constant light, for brightening and fading."""
    n = len(tp); md = np.median(m); e = np.sqrt((1.4826 * np.median(np.abs(np.diff(m))) / 1.41421) ** 2 + .001 ** 2); d = np.empty(n); out = np.zeros(2); c0 = 0.; g = 0.
    x = np.sort(m); lo = x[int(.02 * n)] - 6 * e; hi = x[min(int(.98 * n), n - 1)] + 6 * e
    def cc(sg):
        a = 0.; k = 0
        for i in range(n):
            if lo < m[i] < hi: a += m[i] - sg * d[i]; k += 1
        a /= k
        for z in range(2):
            b = 0.; w = 0.
            for i in range(n): r = (m[i] - sg * d[i] - a) / e; v = 1 / (1 + (r / 3) ** 2); b += v * (m[i] - sg * d[i]); w += v
            a = b / w
        c = 0.
        for i in range(n): r = (m[i] - sg * d[i] - a) / e; c += min(r * r, 25.)
        return c
    d[:] = 0.; c0 = cc(1.)
    for ft in (.4, .7, 1., 1.5, 2.2):
        for sh in (-1., -.5, 0., .5, 1.):
            for u0 in (.3, .8, 1.5, 2.5, 4.):
                for i in range(n): z = (tp[i] - t0 - sh * tE) / (tE * ft); u2 = z * z + u0 * u0; d[i] = -1.0857362 * np.log((u2 + 2) / np.sqrt(u2 * (u2 + 4)))
                for q in range(2):
                    v = c0 - cc(1. - 2 * q)
                    if v > out[q]: out[q] = v
    return out

def nev(t, t0, tE, u0):
    """Distinct epochs (gaps > 5 d) with u < max(2, 1.5 |u0|)."""
    k = np.sort(t[np.hypot((t - t0) / tE, u0) < max(2., 1.5 * abs(u0))]); return 0 if not len(k) else 1 + int((np.diff(k) > 5 / 365.25).sum())

def chain(v, r, tp, m, ra, de, bump=None):
    """v: time-sorted clean astrometry (t th w s x fw pE pN); r: scan row; returns the COL values after nph."""
    out = np.full(len(COL) - 2 - len(scan.COLS), np.nan); st = []
    if r[1] - r[4] > 40 and r[3] - r[4] > 15 and r[5] - r[4] > -15:
        out[:2] = lcfilt(tp, m, r[6], r[7])
        if out[:2].max() > 45: st = [(r[6], r[7], r[8], r[10], .1)]
    if bump is not None: st += [(bump[0], bump[1], bump[2], f, .1) for f in np.arange(4) * np.pi / 2]
    if not st: return out
    S = joint.starts(st); pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de); A = (*v, tp, m, np.full(len(m), .001), pE, pN)
    p = joint.joint(*A, 1., S); q = joint.joint(*A, -1., S); out[2:18] = p; out[18:34] = q; alt = min(r[1], r[2], r[3], r[5])
    b = p if not q[0] < p[0] else q; out[37] = nev(v[0], b[3], b[4], b[5]); out[38] = nev(tp, b[3], b[4], b[5])
    if b[0] < alt + b[11] - 25 and b[1] < 2.5 * r[0] and b[2] < 2.5 * len(m):
        t = v[0]; W = 1 / np.sqrt(v[3] ** 2 * np.maximum(v[4], 1.) + scan.FLOOR ** 2)
        c, k, _, _ = refine.kepler(t, np.sin(v[1]), np.cos(v[1]), v[5], v[2], W, np.ones((1, len(t)), np.bool_), float(r[11]) if r[11] > .05 else 1., b[1] - 20); out[34:37] = c, k[0], k[1]
    return out

def star(d, i):
    j = np.arange(d["o"][i], d["o"][i + 1]); g = (d["q"][j] & 96) == 0; bad = d["t"][j[~g]]; j = j[g]; j = j[np.argsort(d["t"][j])]; return [d[c][j].astype(float) for c in ("t", "th", "w", "s", "x", "fw", "pE", "pN")], bad
def clean(tp, m, bad):
    k = np.isfinite(m)
    if len(bad): k &= np.abs(tp[:, None] - bad[None]).min(1) > 700 / ephem.YR
    j = np.argsort(tp[k]); return tp[k][j], m[k][j]
_ix = None
def one(nm):
    global _ix
    t0 = time.time()
    try:
        if _ix is None: _ix = lc.index()
        d, s = store.load(nm); a = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet").values.astype(float); sid = s.source_id.values
        k = (a[:, 1] - a[:, 4] > 40) & (a[:, 3] - a[:, 4] > 15) & (a[:, 4] < 4 * a[:, 0]) & (a[:, 5] - a[:, 4] > -15); B = bumps(sid); k |= np.isin(sid, list(B)); ix = np.where(k)[0]; L = lc.get(sid[ix], _ix); out = []
        for i in ix:
            z = L.get(int(sid[i]))
            if z is None: continue
            v, bad = star(d, i); tp, m = clean(*z, bad)
            if len(tp) < 15 or len(v[0]) < 15: continue
            out.append(np.r_[i, len(tp), a[i], chain(v, a[i], tp, m, s.ra0[i], s.dec0[i], B.get(int(sid[i])))])
        o = pd.DataFrame(np.array(out).reshape(-1, len(COL)), columns=COL); q = o.i.values.astype(int); o.insert(0, "source_id", sid[q]); o["g"] = s.g.values[q]; o["file"] = nm; o = o[o.p_c.notna()]
        o.to_parquet(f"{OUT}/{nm}.parquet"); return nm, len(sid), len(ix), len(o), int(o.ck.notna().sum()), time.time() - t0, ""
    except Exception: return nm, 0, 0, 0, 0, time.time() - t0, traceback.format_exc()[-500:]
def bumps(sid):
    """Bump and dip solutions of the light-curve pass for these stars."""
    a, b = sid.min(), sid.max(); B = {}
    for r in _ix[(_ix.hi >= a) & (_ix.lo <= b)].itertuples():
        x = pd.read_parquet(f"{store.OUT}/bump12/{r.nm}.parquet", columns=["source_id", "g", "cb", "t0", "tE", "u0", "dt0", "dtE", "du0", "cd", "n", "c0", "clin", "csin"]); v = np.fmin(x.cb, x.cd); x = x[(x.g < 16.1) & (v < 2.5 * x.n) & (x[["c0", "clin", "csin"]].min(axis=1) - v > 60)]
        for y in x.itertuples(): B[int(y.source_id)] = (y.t0, y.tE, y.u0) if y.cb == y.cb else (y.dt0, y.dtE, y.du0)
    return B
def ready():
    """Ingested and scanned files whose whole source_id range has light curves."""
    have = set(lc.index().nm); n = {f[:-8] for f in os.listdir(store.OUT + "/stat") if f.endswith(".parquet")}; f = pd.read_parquet(store.OUT + "/files_phot.parquet"); f["ok"] = [os.path.basename(k)[len("EpochPhotometry_"):-8] in have for k in f.key]
    q = f.groupby(f.key.map(phot.region)).ok.all(); S = [(*phot.span(r), v) for r, v in q.items()]; lo, hi, ok = (np.array(z) for z in zip(*S)); C = {}
    for r in {x.split("_")[0] for x in n}: a, b = phot.span(r); k = (lo < b) & (hi > a); C[r] = bool(k.any() and ok[k].all())
    return sorted(x for x in n if C[x.split("_")[0]])
def injection(a):
    seed, N, names = a; global _ix
    if _ix is None: _ix = lc.index()
    g = np.random.default_rng(seed); out = []
    while len(out) < N:
        nm = g.choice(names); d, s = store.load(nm); ix = g.permutation(len(s))[:60]; L = lc.get(s.source_id.values[ix], _ix)
        for i in ix:
            z = L.get(int(s.source_id[i]))
            if z is None: continue
            v, bad = star(d, i); tp, m = clean(*z, bad)
            if len(v[0]) < 25 or len(tp) < 20: continue
            b0 = scan.star(*v[:6], scan.GRID, scan.FREQ, 1e9, False)
            if not b0[1] < 2 * len(v[0]): continue
            M = np.exp(g.uniform(np.log(.5), np.log(60))); DS = min(1 / max(b0[13], .1), 10); DL = DS * g.beta(2, 1.5); pr = 1 / DL - 1 / DS; thE = np.sqrt(8.144 * M * pr); tE = thE / np.exp(g.normal(np.log(6), .6)); piE = pr / thE
            u0 = g.choice([-1, 1]) * g.uniform(0, 5); t0 = g.uniform(-2.93, 2.55); phi = g.uniform(-np.pi, np.pi); w = v[2].copy(); v[2] = inject(v[0], v[1], w, v[6], v[7], t0, tE, u0, phi, piE, thE)
            pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, s.ra0[i], s.dec0[i]); dm = np.empty(len(tp)); joint.dmag(np.array([t0, np.log(tE), u0, phi, np.log(piE)]), tp, pE, pN, dm)
            r = scan.star(*v[:6], scan.GRID, scan.FREQ, scan.PRE, False); y = np.r_[i, len(tp), r, chain(v, r, tp, m + dm, s.ra0[i], s.dec0[i])]; out.append(np.r_[y, s.g[i], M, DS, DL, thE, tE, piE, u0, t0, phi, b0[1], dm.std()])
    return pd.DataFrame(np.array(out[:N]), columns=COL + "g M DS DL ithE itE ipiE iu0 it0 iphi c5base irms".split())
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); T0 = time.time(); n = int(sys.argv[2])
    with mp.get_context("spawn").Pool(n) as pool:
        if sys.argv[1] == "inject":
            N = int(sys.argv[3]); nm = ready(); s0 = int(os.environ.get("SEED", 1)); O = pd.concat(pool.map(injection, [(s0 * 1000 + q, 50, nm) for q in range(N // 50)], chunksize=1)); O.to_parquet(sys.argv[4]); print(len(O), f"{time.time()-T0:.0f} s")
        else:
            mx = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9; F = 0; S = np.zeros(4); idle = 0; done = {x[:-8] for x in os.listdir(OUT)}
            while F < mx:
                todo = [x for x in ready() if x not in done and not os.path.exists(f"{OUT}/{x}.parquet")][::-1 if os.environ.get("REV") else 1][:min(60, mx - F)]    # REV=1: second instance working from the other end
                if not todo:
                    if not os.path.exists(store.OUT + "/ingest.lock"): idle += 1
                    if idle > 3: break
                    time.sleep(120); continue
                for r in pool.imap_unordered(one, todo):
                    done.add(r[0]); F += 1; S += r[1:5]
                    if r[6]: print(r[0], r[6].replace("\n", "|"), flush=True)
                    if F % 50 == 0 or F == mx: print(time.strftime("%T"), F, f"stars {S[0]/1e6:.2f}M in {S[1]:.0f} joint {S[2]:.0f} kepler {S[3]:.0f}  {F/(time.time()-T0)*3600:.0f} files/h", flush=True)
