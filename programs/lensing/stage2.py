"""Stage 1 -> 2: gather scan candidates, refine with annual parallax + photometric ceiling, then Kepler for the survivors.
Usage: stage2.py nproc [maxfiles]. Output data/lensing/ref_v2/<name>.parquet (one row per refined star); resumable, follows the scan."""
import os, sys, time, numpy as np, pandas as pd, polars as pl, multiprocessing as mp
R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path[:0] = [R, R + "/programs/allsky", R + "/programs/lensing"]
import store, refine
OUT = R + "/data/lensing/ref_v2"; NM = "n cl clp t0 tE u0 phi piE thE plx nout ck P e tau ak pmra pmdec".split()
_gs = {}
def gscat(reg):
    """Catalogue rows (RUWE > 1.15) of a level-2 region: photometric scatter per observation and image flags."""
    if reg not in _gs:
        _gs.clear(); d = R + "/data/allsky/cat/gs/"; f = [d + x for x in os.listdir(d) if x.endswith(".parquet") and refine_region(x) == reg]
        _gs[reg] = pd.concat([pd.read_parquet(x) for x in f]).drop_duplicates("source_id").set_index("source_id") if f else None
    return _gs[reg]
def refine_region(x): return x.split("_")[1][:3]
def one(nm):
    t0 = time.time(); d, s = store.load(nm); a = pd.read_parquet(f"{store.OUT}/stat/{nm}.parquet").astype(float); g = gscat(nm.split("_")[0][:3])
    k = (a.c5 - a.cl > 50) & (a.c9 - a.cl > 20) & (a.cl < 6 * a.nt); ix = np.where(k)[0]; out = []
    G = g.reindex(s.source_id.values[ix]) if g is not None else None
    for q, i in enumerate(ix):
        u = G.iloc[q] if G is not None else None; j = np.arange(d["o"][i], d["o"][i + 1]); j = j[(d["q"][j] & 96) == 0]; j = j[np.argsort(d["t"][j])]; r = a.iloc[i]
        S = np.sqrt(u.phot_g_n_obs) / u.phot_g_mean_flux_over_error * 1.0857362 if u is not None and np.isfinite(u.phot_g_mean_flux_over_error) else 0.05
        cut = min(r.c9 - 15, 1.8 * r.nt, r.co + 20)                  # no Kepler fit when a jerk or a circular orbit already does as well
        o = refine.refine(*[d[c][j] for c in ("t", "th", "w", "s", "x", "fw", "pE", "pN")], max(S, .002), r.t0, r.tE, r.u0, r.phi, r.P, True, cut)
        out.append(np.r_[i, S, o])
    o = pd.DataFrame(np.array(out).reshape(-1, 20), columns=["i", "S"] + ["r_" + x for x in NM]); o.insert(0, "source_id", s.source_id.values[ix]); o["file"] = nm; o["g"] = s.g.values[ix]
    for c in ("c5", "c7", "c9", "cl", "co", "eplx", "nin", "P"): o["s_" + c] = a[c].values[ix]
    if G is not None:
        for c in ("ruwe", "ipd_gof_harmonic_amplitude", "ipd_frac_multi_peak", "ipd_frac_odd_win", "ipd_frac_high_gof", "bp_rp", "parallax", "parallax_error", "phot_variable_flag"): o[c] = G[c].values
    o.to_parquet(f"{OUT}/{nm}.parquet"); return nm, len(s), len(o), int(o.r_ck.notna().sum()), time.time() - t0
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True); done = {x[:-8] for x in os.listdir(OUT)}; mx = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 9; T0 = time.time(); F = N = C = K = 0
    with mp.get_context("spawn").Pool(int(sys.argv[1])) as pool:
        while F < mx:
            todo = sorted(x[:-8] for x in os.listdir(store.OUT + "/stat") if x.endswith(".parquet") and x[:-8] not in done)[:min(300, mx - F)]
            if not todo:
                if not os.path.exists(store.OUT + "/ingest.lock") and len(done) > 12000: break
                time.sleep(60); continue
            for r in pool.imap_unordered(one, todo, chunksize=2 if len(todo) > 50 else 1):
                done.add(r[0]); F += 1; N += r[1]; C += r[2]; K += r[3]
                if F % 50 == 0 or F == mx: print(time.strftime("%T"), F, f"stars {N/1e6:.2f}M refined {C} kepler {K}  {F/(time.time()-T0)*3600:.0f} files/h", flush=True)
