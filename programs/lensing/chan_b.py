"""Channel B: G < 16 stars, astrometry first. The light curve is a veto, never a trigger, so lenses without a photometric event (u0 about 2 to 6) are kept.
chan_b.py run nproc [maxfiles]            -> data/lensing/jb/<name>.parquet, one row per star that passes the scan cut and is not matched by an orbit
chan_b.py inject nproc nstars out         -> lens injections through the identical chain; chan_b.py orbit nproc nstars out -> Keplerian binaries (the false-alarm population)
Chain: scan cut (c5-cl > 60, c9-cl > 25, co-cl > 10, cl < 1.8 n) -> joint fit with the light curve -> light curve no worse than constant by 9 -> full Kepler fit stops once it reaches the lens + 5
-> scan-angle harmonics (cos, sin of 2 and 3 theta) as another alternative -> visit-noise likelihoods (vL lens, vK orbit, v9 jerk, v5, vH harmonics) at sv = 0, .03, .06, .1, .2, .4 mas, each model at its own best sv."""
import os, sys, time, traceback, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, lc, scan, joint, refine, ephem, ofit, chan_a
from inject import inject
OUT = R + "/data/lensing/jb"; JN = chan_a.JN; SC = scan.COLS; COL = ["i", "nph"] + ["s_" + x for x in SC] + ["p_" + x for x in JN] + ["ck", "kP", "ke", "kt", "ch", "vL", "vK", "v9", "v5", "vH", "sL", "nv", "nev", "ein", "eout", "stage"]
SVG = (0., .03, .06, .1, .2, .4)
def wls(X, y, s2): w = 1 / np.sqrt(s2); r = y * w - (X * w).T @ np.linalg.lstsq((X * w).T, y * w, rcond=None)[0]; return r
def vlike(X, y, s, cap=36.):
    """min over sv of capped chi2 + ln det; X: columns at the visits."""
    b = (1e30, 0.)
    for sv in SVG:
        s2 = s ** 2 + sv ** 2; r = wls(X, y, s2); L = np.minimum(r * r, cap).sum() + np.log(s2).sum()
        if L < b[0]: b = (L, sv)
    return b
def chain(v, r, tp, m, ra, de):
    out = np.full(len(COL) - 2 - len(SC), np.nan); out[-1] = 0; n = len(v[0])
    if not (r[1] - r[4] > 60 and r[3] - r[4] > 25 and r[5] - r[4] > 10 and r[4] < 1.8 * n): return out
    out[-1] = 1; pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de); A = (*v, tp, m, np.full(len(m), .001), pE, pN); p = joint.joint(*A, 1., joint.starts([(r[6], r[7], r[8], r[10], .1)])); out[:16] = p
    if not (p[2] < p[11] + 9 and min(r[1], r[2], r[3], r[5]) - p[1] > 10): return out
    out[-1] = 2; t, th, w, s, x, fw = v[:6]; W = 1 / np.sqrt(s ** 2 * np.maximum(x, 1.) + scan.FLOOR ** 2); S, C = np.sin(th), np.cos(th); X5 = np.array([S, C, fw, t * S, t * C]); H = np.vstack([X5, np.cos(2 * th), np.sin(2 * th), np.cos(3 * th), np.sin(3 * th)]); out[20] = np.minimum(wls(H, w, 1 / W ** 2) ** 2, 25).sum()
    if out[20] < p[1] + 5: return out
    out[-1] = 3; ck, k, _, _ = refine.kepler(t, S, C, fw, w, W, np.ones((1, n), np.bool_), float(r[11]) if r[11] > .05 else 1., p[1] + 5.); out[16:20] = ck, *k
    if ck < p[1] + 5: return out
    out[-1] = 4; V = ofit.visits(v, 0.); t, th, w, s, _, fw, eE, eN = V; S, C = np.sin(th), np.cos(th); X5 = np.array([S, C, fw, t * S, t * C]); q = np.array([p[3], np.log(p[4]), p[5], p[6], np.log(p[7])]); D = np.empty(len(t)); dm = np.empty(len(t)); refine.lens_vec(q, t, S, C, eE, eN, len(t), D, dm); K = np.empty((9, len(t))); refine.kep_cols(t, S, C, len(t), k[0], k[1], k[2], K)
    a = vlike(np.vstack([X5, D]), w, s); out[21] = a[0]; out[26] = a[1]; out[22] = vlike(np.vstack([X5, K[5:]]), w, s)[0]; out[23] = vlike(np.vstack([X5, t ** 2 * S, t ** 2 * C, t ** 3 * S, t ** 3 * C]), w, s)[0]; out[24] = vlike(X5, w, s)[0]; out[25] = vlike(np.vstack([X5, np.cos(2 * th), np.sin(2 * th), np.cos(3 * th), np.sin(3 * th)]), w, s)[0]; out[27] = len(t)
    inn = np.hypot((t - p[3]) / p[4], p[5]) < max(2., 1.5 * abs(p[5])); out[28] = chan_a.nev(t, p[3], p[4], p[5]); out[29] = inn.sum(); out[30] = ((t - p[3]) / p[4] < -1).sum() * 1000 + ((t - p[3]) / p[4] > 1).sum(); return out
_ix = None
def one(nm):
    global _ix
    t0 = time.time()
    try:
        if _ix is None: _ix = lc.index()
        d, s = store.load(nm); a = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet").values.astype(float); sid = s.source_id.values; k = (a[:, 1] - a[:, 4] > 60) & (a[:, 3] - a[:, 4] > 25) & (a[:, 5] - a[:, 4] > 10) & (a[:, 4] < 1.8 * a[:, 0]); ix = np.where(k)[0]; L = lc.get(sid[ix], _ix); out = []; good = int((np.isfinite(a[:, 1]) & (a[:, 0] >= 25)).sum())
        for i in ix:
            z = L.get(int(sid[i])); v, bad = chan_a.star(d, i)
            if len(v[0]) < 25: continue
            tp, m = chan_a.clean(*z, bad) if z is not None else (np.empty(0),) * 2
            if len(tp) < 15: continue
            y = np.r_[i, len(tp), a[i], chain(v, a[i], tp, m, s.ra0[i], s.dec0[i])]
            if y[-1] >= 3: out.append(y)
        o = pd.DataFrame(np.array(out).reshape(-1, len(COL)), columns=COL); q = o.i.values.astype(int); o.insert(0, "source_id", sid[q]); o["g"] = s.g.values[q]; o["file"] = nm; o["ngood"] = good; o[o.stage == 4].to_parquet(f"{OUT}/{nm}.parquet"); return nm, good, len(ix), len(o), int((o.stage == 4).sum()), time.time() - t0, ""
    except Exception: return nm, 0, 0, 0, 0, time.time() - t0, traceback.format_exc()[-500:]
def sims(a):
    seed, N, names, kind = a; global _ix
    if _ix is None: _ix = lc.index()
    g = np.random.default_rng(seed); out = []
    while len(out) < N:
        nm = g.choice(names); d, s = store.load(nm); ix = g.permutation(len(s))[:60]; L = lc.get(s.source_id.values[ix], _ix)
        for i in ix:
            z = L.get(int(s.source_id[i]))
            if z is None: continue
            v, bad = chan_a.star(d, i); tp, m = chan_a.clean(*z, bad)
            if len(v[0]) < 25 or len(tp) < 20: continue
            b0 = scan.star(*v[:6], scan.GRID, scan.FREQ, 1e9, False)
            if not b0[1] < 1.5 * len(v[0]): continue
            t, th = v[0], v[1]; dm = 0.
            if kind == "lens":
                M = np.exp(g.uniform(np.log(1), np.log(300))); DS = min(1 / max(b0[13], .1), 10); DL = DS * g.beta(2, 1.5); pr = 1 / DL - 1 / DS; thE = np.sqrt(8.144 * M * pr); mu = np.exp(g.normal(np.log(8), .7)); tE = thE / mu; piE = pr / thE; u0 = g.choice([-1, 1]) * g.uniform(0, 8); t0 = g.uniform(-3.2, 2.8); phi = g.uniform(-np.pi, np.pi); w = v[2].copy(); v[2] = inject(t, th, w, v[6], v[7], t0, tE, u0, phi, piE, thE)
                pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, s.ra0[i], s.dec0[i]); dm = np.empty(len(tp)); joint.dmag(np.array([t0, np.log(tE), u0, phi, np.log(piE)]), tp, pE, pN, dm); T = [M, DS, DL, thE, tE, piE, u0, t0, phi]
            else:
                P = np.exp(g.uniform(np.log(1), np.log(40))); e = min(np.sqrt(g.uniform()), .985); tau = g.uniform(-2.9 - (P > 5.5) * (P - 5.5) * .5, 2.6 + (P > 5.5) * (P - 5.5) * .5); K = np.empty((9, len(t))); refine.kep_cols(t, np.sin(th), np.cos(th), len(t), P, e, tau, K); a0 = np.exp(g.uniform(np.log(.2), np.log(20))); W_, w_, ci = g.uniform(0, 2 * np.pi), g.uniform(0, 2 * np.pi), g.uniform(-1, 1); A_, B_ = a0 * (np.cos(w_) * np.cos(W_) - np.sin(w_) * np.sin(W_) * ci), a0 * (np.cos(w_) * np.sin(W_) + np.sin(w_) * np.cos(W_) * ci); F_, G_ = a0 * (-np.sin(w_) * np.cos(W_) - np.cos(w_) * np.sin(W_) * ci), a0 * (-np.sin(w_) * np.sin(W_) + np.cos(w_) * np.cos(W_) * ci); v[2] = v[2] + B_ * K[5] + A_ * K[6] + G_ * K[7] + F_ * K[8]; T = [P, e, tau, a0, ci, 0, 0, 0, 0]
            r = scan.star(*v[:6], scan.GRID, scan.FREQ, scan.PRE, False); out.append(np.r_[i, len(tp), r, chain(v, r, tp, m + dm, s.ra0[i], s.dec0[i]), s.g[i], T, b0[1]])
    return pd.DataFrame(np.array(out[:N]), columns=COL + (["g"] + ["i" + x for x in "M DS DL thE tE piE u0 t0 phi".split()] if kind == "lens" else ["g"] + ["i" + x for x in "P e tau a0 ci x1 x2 x3 x4".split()]) + ["c5base"])
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); T0 = time.time(); n = int(sys.argv[2]); kind = sys.argv[1]
    with mp.get_context("spawn").Pool(n) as pool:
        if kind != "run": N = int(sys.argv[3]); nm = chan_a.ready(); s0 = int(os.environ.get("SEED", 1)); O = pd.concat(pool.map(sims, [(s0 * 1000 + q, 50, nm, "lens" if kind == "inject" else "orbit") for q in range(N // 50)], chunksize=1)); O.to_parquet(sys.argv[4]); print(kind, len(O), O.stage.value_counts().to_dict(), f"{time.time()-T0:.0f} s")
        else:
            mx = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9; F = 0; S = np.zeros(4); idle = 0; done = {x[:-8] for x in os.listdir(OUT)}
            while F < mx:
                todo = [x for x in chan_a.ready() if x not in done and not os.path.exists(f"{OUT}/{x}.parquet")][::-1 if os.environ.get("REV") else 1][:min(60, mx - F)]    # REV=1: second instance working from the other end
                if not todo:
                    if not os.path.exists(store.OUT + "/ingest.lock"): idle += 1
                    if idle > 3: break
                    time.sleep(120); continue
                for r in pool.imap_unordered(one, todo):
                    done.add(r[0]); F += 1; S += r[1:5]
                    if r[6]: print(r[0], r[6].replace("\n", "|"), flush=True)
                    if F % 50 == 0 or F == mx: print(time.strftime("%T"), F, f"stars {S[0]/1e6:.2f}M scan {S[1]:.0f} orbitfit {S[2]:.0f} left {S[3]:.0f}  {F/(time.time()-T0)*3600:.0f} files/h", flush=True)
