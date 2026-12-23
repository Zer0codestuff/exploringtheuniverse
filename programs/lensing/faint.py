"""Faint channel (G 16 to 18.8): light-curve bumps with tE > 0.1 yr from photpass, and dips as control, then DataLink epoch astrometry and the joint fit.
faint.py select            -> data/lensing/faint_sel.parquet (kind +1 bump, -1 dip)
faint.py fetch nthreads    -> epoch astrometry through DataLink (cached, small chunks), brightest significance first
faint.py joint nproc       -> data/lensing/faint_joint.parquet"""
import os, sys, time, glob, numpy as np, pandas as pd, multiprocessing as mp, concurrent.futures as cf
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
SEL = R + "/data/lensing/faint_sel.parquet"
def select():
    F = glob.glob(R + "/data/allsky/bump12/*.parquet"); L = []
    for f in F:
        b = pd.read_parquet(f, columns="source_id n noise c0 clin cb t0 tE u0 cd dt0 dtE du0 csin f n3 box g".split()); s = np.where(b.cb.notna(), 1, -1); q = lambda a, c: np.where(s > 0, b[a], b[c]).astype(float)
        o = pd.DataFrame(dict(source_id=b.source_id, kind=s, g=b.g, n=b.n, noise=b.noise, c=q("cb", "cd"), t0=q("t0", "dt0"), tE=q("tE", "dtE"), u0=q("u0", "du0"), alt=b[["c0", "clin", "csin"]].min(axis=1), box=b.box, f=b.f, file=os.path.basename(f)[:-8]))
        L.append(o[(o.g > 15.95) & (o.c < 1.8 * o.n) & (o.alt - o.c > 50) & (o.tE > .1) & (o.t0 > -3.) & (o.t0 < 2.6)])
    d = pd.concat(L, ignore_index=True).drop_duplicates("source_id"); d["mar"] = d["alt"] - d.c; d.to_parquet(SEL); print(len(F), "files", len(d), "bumps", (d.kind > 0).sum(), "dips", (d.kind < 0).sum()); return d
def shape(t, t0, tE, u0): u2 = ((t - t0) / tE) ** 2 + u0 ** 2; return -1.0857362 * np.log((u2 + 2) / np.sqrt(u2 * (u2 + 4)))
def band(t, m, s):
    """Robust slope of m on the G lens shape s: ratio, error, reduced chi2."""
    k = np.isfinite(m); t, m, s = t[k], m[k], s[k]
    if k.sum() < 15: return np.nan, np.nan, np.nan
    e = max(1.4826 * np.median(np.abs(np.diff(m))) / 1.41421, .002); k = np.ones(len(m), bool)
    for i in range(6): X = np.c_[np.ones(k.sum()), s[k]]; p, *_ = np.linalg.lstsq(X, m[k], rcond=None); r = (m - p[0] - p[1] * s) / e; k = np.abs(r) < 4.5
    if k.sum() < 12: return np.nan, np.nan, np.nan
    x2 = max((r[k] ** 2).sum() / max(k.sum() - 2, 1), 1.); return p[1], e * np.sqrt(x2 / ((s[k] - s[k].mean()) ** 2).sum()), x2
def vet1(r):
    import phot
    try: x = phot.load(r.source_id)
    except Exception: return None
    x = x[np.isfinite(x.m) & (x.e < .3)]; s = shape(x.t.values, r.t0, r.tE, r.u0); inn = np.hypot((x.t - r.t0) / r.tE, r.u0) < max(1.5, 1.3 * r.u0); ti = np.sort(x.t.values[inn]); nev = 0 if not len(ti) else 1 + int((np.diff(ti) > 5 / 365.25).sum())
    return [r.source_id, *band(x.t.values, x.m.values * 1., s), *band(x.t.values, x.bp.values * 1., s), *band(x.t.values, x.rp.values * 1., s), np.nanmedian(x.bp), np.nanmedian(x.rp), nev, s.std()]
VC = "source_id kg eg xg kb eb xb kr er xr bp rp nev rms".split(); VET = R + "/data/lensing/faint_vet.parquet"
def vet(n=1):
    """BP and RP must follow the same shape (gravity is achromatic); kind -1 dips get the same test (all slopes negative there)."""
    import phot
    d = pd.read_parquet(SEL); d = d[(d.tE > .12)]; print("fetching", len(d), flush=True); phot.fetch(d.source_id.tolist(), n)
    v = pd.DataFrame([z for z in (vet1(r) for r in d.itertuples()) if z], columns=VC); v = d.merge(v, on="source_id"); q = np.abs(v.kg)
    for b, e in (("kb", "eb"), ("kr", "er")): v["d" + b] = (v[b] / v.kg - 1) / np.hypot(v[e] / v.kg.abs(), .1); 
    v["snb"] = v.kb.abs() / v.eb; v["snr"] = v.kr.abs() / v.er; v.to_parquet(VET); return v
def astro(sid):
    """Transit-binned DataLink epochs of one source in the argument order of joint.joint; None when missing."""
    import ephem; from gdr4 import epochs
    f = f"{epochs.CACHE}/EPOCH_ASTROMETRY/{int(sid)}.parquet"
    if not os.path.exists(f): return None
    x = pd.read_parquet(f)
    if not len(x): return None
    b = epochs.bin_transits(epochs.ccds(x)); ra, de = x.ra0.iloc[0], x.dec0.iloc[0]
    if len(b) < 20: return None
    pE, pN = ephem.factors(b.t.values * ephem.YR + ephem.TREF, ra, de); bad = x.multipeak.astype(str).str.lower().eq("true") | x.blended.astype(str).str.lower().eq("true")
    b["s"] = b.s / np.sqrt(np.maximum(b.chi, 1.)); return [b[c].values.astype(float) for c in ("t", "th", "w", "s", "chi", "fw")] + [pE, pN], ra, de, set(x.transit_id[bad])
JN = "c ca cp t0 tE u0 phi piE thE plx G0 c0 noise rms k ek".split(); SC = "nt c5 c7 c9 cl co t0 tE u0 thE phi P aphot plx eplx pmra pmdec acc_ra acc_de nin".split()
def fit1(a):
    import scan, joint, refine, ephem, phot; from chan_a import nev
    sid, t0, tE, u0 = a; z = astro(sid)
    if z is None: return None
    v, ra, de, bad = z; x = phot.load(sid); x = x[np.isfinite(x.m) & (x.e < .3) & ~x.tid.isin(bad)]; tp = x.t.values; m = x.m.values; ep = np.maximum(x.e.values, .001)
    if len(tp) < 15: return None
    r = scan.star(*v[:6], scan.GRID, scan.FREQ, 1e9, True); pE, pN = ephem.factors(tp * ephem.YR + ephem.TREF, ra, de); S = joint.starts([(t0, tE, u0, f, .1) for f in np.arange(6) * np.pi / 3]); A = (*v, tp, m, ep, pE, pN)
    p = joint.joint(*A, 1., S); q = joint.joint(*A, -1., S); b = p if p[0] <= q[0] else q; W = 1 / np.sqrt(v[3] ** 2 * np.maximum(v[4], 1.) + scan.FLOOR ** 2)
    c, k, _, _ = refine.kepler(v[0], np.sin(v[1]), np.cos(v[1]), v[5], v[2], W, np.ones((1, len(v[0])), np.bool_), float(r[11]) if r[11] > .05 else 1., b[1] - 20)
    return [sid, len(tp), *r, *p, *q, c, k[0], k[1], nev(v[0], b[3], b[4], b[5]), nev(tp, b[3], b[4], b[5])]
FC = ["source_id", "nph"] + ["s_" + x for x in SC] + ["p_" + x for x in JN] + ["m_" + x for x in JN] + ["ck", "kP", "ke", "nev", "nevp"]
def achrom(v, a=2.5, f=.06):
    """Same relative amplitude in G, BP and RP within a sigma (plus a 6% systematic term)."""
    q = f * v.kg; return ((v.kb - v.kg).abs() < a * np.hypot(v.eb, q)) & ((v.kr - v.kg).abs() < a * np.hypot(v.er, q)) & ((v.kb - v.kr).abs() < a * np.hypot(np.hypot(v.eb, v.er), q))
def queue():
    """Achromatic events with at least 4 epochs inside, in order of expected astrometric power; one dip (control) after every three bumps."""
    v = pd.read_parquet(VET); v = v[(v.snr > 5) & achrom(v) & (v.nev >= 4) & (v.xg < 2.5)]
    sig = np.maximum(.06, .1 * 10 ** (.25 * (v.g - 16))); v = v.assign(rank=v.tE / sig * np.sqrt(v.nev)).sort_values("rank", ascending=False); o = np.zeros(len(v)); k = v.kind.values > 0; o[k] = np.arange(k.sum()); o[~k] = np.arange((~k).sum()) * 3 + 2.5; return v.iloc[np.argsort(o, kind="stable")]
def fetch(nthr, chunk=8):
    """Follow the queue forever (re-read every pass), skipping what is cached. Stops when the light-curve pass is over and nothing is left."""
    from gdr4 import epochs
    D = epochs.CACHE + "/EPOCH_ASTROMETRY"; T0 = time.time(); N = 0; bad = {}
    def go(ids):
        try: epochs.fetch(ids, chunk=chunk, retries=2); return ids, ""
        except Exception as e: return ids, repr(e)[:150]
    while True:
        have = {x[:-8] for x in os.listdir(D)}; P = R + '/data/lensing/prio.txt'; pr = [int(x) for x in open(P)] if os.path.exists(P) else []; todo = [i for i in pr + queue().source_id.tolist() if str(i) not in have and bad.get(i, 0) < 3][:chunk * nthr * 3]
        if not todo:
            if os.path.exists(R + "/data/lensing/faint.stop"): break
            time.sleep(60); continue
        with cf.ThreadPoolExecutor(nthr - 1 if os.path.exists(R + '/data/lensing/vet.lock') or os.path.exists(R + '/data/ogle/phot.lock') else nthr) as ex:                    # one connection less while the photometry fetch runs
            for ids, e in ex.map(go, [todo[j:j + chunk] for j in range(0, len(todo), chunk)]):
                N += len(ids) if not e else 0
                if e:
                    for i in ids: bad[i] = bad.get(i, 0) + 1
                print(time.strftime("%T"), N, f"{N/(time.time()-T0)*3600:.0f}/h", e, flush=True)
if __name__ == "__main__":
    if sys.argv[1] == "select": select()
    elif sys.argv[1] == "vet": vet(int(sys.argv[2]))
    elif sys.argv[1] == "fetch": fetch(int(sys.argv[2]))
    elif sys.argv[1] == "joint":
        from gdr4 import epochs
        v = queue(); D = epochs.CACHE + "/EPOCH_ASTROMETRY"; v = v[[os.path.exists(f"{D}/{i}.parquet") for i in v.source_id]]; O = R + "/data/lensing/faint_joint.parquet"; old = pd.read_parquet(O) if os.path.exists(O) else None
        if old is not None: v = v[~v.source_id.isin(old.source_id)]
        J = list(zip(v.source_id.tolist(), v.t0, v.tE, v.u0))
        with mp.get_context("spawn").Pool(int(sys.argv[2])) as p: r = [z for z in p.imap_unordered(fit1, J, chunksize=4) if z]
        o = pd.DataFrame(r, columns=FC); o = o if old is None else pd.concat([old, o], ignore_index=True); o.to_parquet(O); print(len(J), "->", len(o))
