"""Last filter of channel A: visit-noise likelihood, free offset companion, own whole-year null, leave-one-visit-out.
final_a.py real|mirror nproc   -> data/lensing/final_a_<kind>.parquet for the tier 1 stars (mirror stars get a reflected light curve, so any pass is a false alarm)
final_a.py inject nproc n      -> the same for n injected lenses that pass tier 1 (from data/lensing/dens_*.parquet settings): efficiency of this step
FROZEN rule (2026-12-22 06:20, set before running on real stars): s = min(dL_n, dL_v) > 20, s > 1.5 x own null, smallest s with one visit left out > 0.4 s, orbit not better than the lens by more than 10 in the visit likelihood."""
import os, sys, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, lc, chan_a, chan_b, ofit, refine, joint, ephem, scan
G = np.array([0., .03, .06, .12, .25, .5])
def ok(d): return (d.s > 20) & (d.s > 1.5 * d.own) & (d.loo > .4 * d.s) & (d.mK > -10)
def score(v, tp, m, ra, de, q, noise):
    import mlsv
    ofit.GF = .0005; E = np.empty(0); ph = (tp, m, np.full(len(m), noise)); V = ofit.visits(v, 0.); S0 = [[q[0], q[1], s * q[2], q[3] + f, q[4]] for s in (1, -1) for f in (0., .8, -.8, 3.1)]
    def s_of(V, dt, G=G):
        A = (V, (ph[0] + dt, m, ph[2]), (E, E, E), ra, de); S = [[z[0] + dt, *z[1:]] for z in S0]; k = mlsv.masks(A, S); o = []
        for mode in (1., 0.): a, b = mlsv.prof(A, S, mode, 1, G, k), mlsv.prof(A, S, mode, 0, G, k); o += [b[0] - a[0], a[2]["thE"], a[2]["ethE"], a[2]["thE"] / 8.144 / a[2]["piE"], a[1]]; r = a
        return o, r
    o, r = s_of(V, 0.); s = min(o[0], o[5]); own = 0.
    for dt in (-4, -3, -2, -1, 1, 2, 3, 4):
        if v[0][0] - .1 < q[0] + dt < v[0][-1] + .1: z = s_of(V, dt, G[::2])[0]; own = max(own, min(z[0], z[5]))
    j = np.arange(len(V[0])); u = np.hypot((V[0] - q[0]) / np.exp(q[1]), q[2]); w = np.argsort(u)[:12]; loo = min(min(z[0], z[5]) for z in (s_of(ofit.Merged([x[j != k] for x in V]), 0., G[::2])[0] for k in w))
    t, th, y, e, _, fw, pE, pN = V; Sx, C = np.sin(th), np.cos(th); X = np.array([Sx, C, fw, t * Sx, t * C]); D = np.empty(len(t)); dm = np.empty(len(t)); refine.lens_vec(q, t, Sx, C, pE, pN, len(t), D, dm); W = 1 / np.sqrt(v[3] ** 2 * np.maximum(v[4], 1.) + scan.FLOOR ** 2); ck, k, _, _ = refine.kepler(v[0], np.sin(v[1]), np.cos(v[1]), v[5], v[2], W, np.ones((1, len(v[0])), np.bool_), 4., 0.); K = np.empty((9, len(t))); refine.kep_cols(t, Sx, C, len(t), k[0], k[1], k[2], K)
    a = chan_b.vlike(np.vstack([X, D]), y, e)[0]; b = min(chan_b.vlike(np.vstack([X, K[5:]]), y, e)[0], chan_b.vlike(np.vstack([X, t ** 2 * Sx, t ** 2 * C, t ** 3 * Sx, t ** 3 * C]), y, e)[0]); return dict(s=s, own=own, loo=loo, mK=b - a, dL_n=o[0], th_n=o[1], e_n=o[2], M_n=o[3], sv=o[4], dL_v=o[5], th_v=o[6], e_v=o[7], M_v=o[8], kP=k[0], ke=k[1])
def real(a):
    sid, nm, i, q, noise, sg = a
    try:
        d, s = store.load(nm); v, bad = chan_a.star(d, i); tp, m = chan_a.clean(*lc.get([sid])[sid], bad); m = m if sg > 0 else 2 * np.median(m) - m; return dict(source_id=sid, **score(v, tp, m, s.ra0[i], s.dec0[i], np.array(q), noise))
    except Exception as e: print(sid, repr(e)[:200], flush=True); return None
def inj(a):
    import cuts_a; from inject import inject
    seed, names = a; g = np.random.default_rng(seed)
    while True:
        nm = g.choice(names); d, s = store.load(nm); ix = g.permutation(len(s))[:40]; L = lc.get(s.source_id.values[ix])
        for i in ix:
            z = L.get(int(s.source_id[i])); v, bad = chan_a.star(d, i)
            if z is None or len(v[0]) < 25: continue
            tp, m = chan_a.clean(*z, bad); b0 = scan.star(*v[:6], scan.GRID, scan.FREQ, 1e9, False)
            if len(tp) < 20: continue
            DS = min(1 / max(b0[13], .1), 10); M = np.exp(g.uniform(np.log(2), np.log(100))); DL = DS * g.beta(2, 1.5); pr = 1 / DL - 1 / DS; thE = np.sqrt(8.144 * M * pr); tE = thE / np.exp(g.normal(np.log(10), .7)); piE = pr / thE; u0 = g.uniform(-4, 4); t0 = g.uniform(-2.93, 2.55); phi = g.uniform(-3, 3); w = v[2].copy(); v[2] = inject(v[0], v[1], w, v[6], v[7], t0, tE, u0, phi, piE, thE); pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, s.ra0[i], s.dec0[i]); dm = np.empty(len(tp)); joint.dmag(np.array([t0, np.log(tE), u0, phi, np.log(piE)]), tp, pE, pN, dm)
            r = scan.star(*v[:6], scan.GRID, scan.FREQ, scan.PRE, False); f = pd.DataFrame([np.r_[i, len(tp), r, chan_a.chain(v, r, tp, m + dm, s.ra0[i], s.dec0[i])]], columns=chan_a.COL)
            if not (np.isfinite(f.p_c[0]) and cuts_a.tier1(cuts_a.feats(f, "p"))[0]): continue
            f = f.iloc[0]
            try: return dict(source_id=int(s.source_id[i]), iM=M, iu0=u0, ithE=thE, itE=tE, **score(v, tp, m + dm, s.ra0[i], s.dec0[i], np.array([f.p_t0, np.log(f.p_tE), f.p_u0, f.p_phi, np.log(f.p_piE)]), f.p_noise))
            except Exception as e: print(repr(e)[:200], flush=True)
if __name__ == "__main__":
    import cuts_a
    kind, n = sys.argv[1], int(sys.argv[2])
    with mp.get_context("spawn").Pool(n) as p:
        if kind == "inject": names = chan_a.ready(); r = p.map(inj, [(k, names) for k in range(int(sys.argv[3]))], chunksize=1)
        else:
            s = "p" if kind == "real" else "m"; d, _ = cuts_a.load(); d = d[cuts_a.tier1(cuts_a.feats(d, s)).values]; r = p.map(real, [(int(x["source_id"]), x["file"], int(x["i"]), [x[s + "_t0"], np.log(x[s + "_tE"]), x[s + "_u0"], x[s + "_phi"], np.log(x[s + "_piE"])], x[s + "_noise"], 1 if s == "p" else -1) for x in d.to_dict("records")], chunksize=1)
    d = pd.DataFrame([z for z in r if z]); d["ok"] = ok(d); d.to_parquet(f"{R}/data/lensing/final_a_{kind}.parquet"); pd.set_option("display.width", 260); print(kind, len(d), "pass", d.ok.sum()); print(d.sort_values("s", ascending=False).head(12).round(2).to_string(index=False)) if kind != "inject" else print(d.groupby(pd.cut(d.iu0.abs(), [0, 1, 2, 3, 4])).ok.agg(["mean", "size"]))
