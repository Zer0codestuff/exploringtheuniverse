"""OGLE targets with likelihood-profiled visit noise. oscan.py nproc [--null] -> data/ogle/oscan.parquet, oscan_null.parquet.
dL_v / dL_n: 2 ln likelihood ratio of theta_E with a free offset blend / without blend. The null shifts the OGLE light curve by whole years (Gaia photometry left out in both)."""
import sys, os, time, numpy as np, pandas as pd, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
def one(a):
    import ofit, faint, mlsv, oall
    ev, sid, t, tE, u0, dt, null = a; E = np.empty(0)
    try:
        z = faint.astro(sid)
        if z is None: return None
        v, ra, de, bad = z; og = ofit.lc(ev, dt); nk = sum(len(z[0]) for z in og[3])
        if len(og[0]) + nk < 30: return None
        x = None if null else oall.gphot(sid); x = x[~x.tid.isin(bad)] if x is not None else None
        ph = tuple(x[c].values.astype(float) for c in ("t", "m", "e")) if x is not None and len(x) > 10 else (E, E, E); A = (v, ph, og, ra, de); S = ofit.starts(t + dt, tE / 365.25, u0); m = mlsv.masks(A, S); G = np.array([0., .15, .3, .6, 1.])
        a_, b_ = mlsv.prof(A, S, 0., 1, G, m), mlsv.prof(A, S, 0., 0, G, m); c_, d_ = mlsv.prof(A, S, 1., 1, G, m), mlsv.prof(A, S, 1., 0, G, m); r = dict(ev=ev, source_id=sid, dt=dt, nk=nk, dL_v=b_[0] - a_[0], dL_n=d_[0] - c_[0], gv=c_[0] - a_[0], sv=a_[1], svn=c_[1], peak=oall.peak(a_[3], a_[2], ofit))
        for k, p in (("v_", a_[2]), ("n_", c_[2])): r.update({k + n: p[n] for n in ofit.NM}); r[k + "M"] = p["thE"] / 8.144 / p["piE"]
        return r
    except Exception as e: print(ev, repr(e)[:200], flush=True); return None
if __name__ == "__main__":
    from gdr4 import epochs
    null = "--null" in sys.argv; O = R + f"/data/ogle/oscan{'_pub' if os.environ.get('PUB') == '1' else ''}{'_null' if null else ''}.parquet"; T = pd.read_parquet(R + "/data/ogle/targets.parquet"); D = epochs.CACHE + "/EPOCH_ASTROMETRY"; T = T[[os.path.exists(f"{D}/{i}.parquet") and os.path.exists(f"{R}/data/ogle/lc/{e}.dat") for i, e in zip(T.source_id, T.ev)]]
    J = [(e, i, t, x, u, float(d), null) for e, i, t, x, u in zip(T.ev, T.source_id.tolist(), T.t, T.tE, T.u0) for d in ((-4, -3, -2, -1, 1, 2, 3, 4) if null else (0,)) if not null or -2.9 < t + d < 2.5]
    if null: J = [j for j in J if -2.9 < j[2] < 2.5]
    old = pd.read_parquet(O) if os.path.exists(O) and "--new" not in sys.argv else None
    if old is not None: done = set(zip(old.ev, old["dt"])); J = [j for j in J if (j[0], j[5]) not in done]
    t0 = time.time()
    with mp.get_context("spawn").Pool(int(sys.argv[1])) as p: r = pd.DataFrame([z for z in p.imap_unordered(one, J, 2) if z])
    r = r if old is None else pd.concat([old, r], ignore_index=True); r.to_parquet(O); print(len(J), "->", len(r), f"{time.time()-t0:.0f} s")
