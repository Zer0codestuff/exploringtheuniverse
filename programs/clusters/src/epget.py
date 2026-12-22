"""Raw golden-sample epochs (G < 16) of cluster stars by page-level range reads, binned to transits on the fly.
epget.py list.parquet outdir nproc  -> outdir/<n>.parquet with one row per transit (flags kept, nothing dropped except unusable CCDs)."""
import os, sys, time, hashlib, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, "."); from gdr4 import epochs as E
HOST = "https://cdn.gea.esac.esa.int"; _ctx = None
COLS = """source_id transit_id obs_time_tcb obs_time_bary_corr scan_pos_angle parallax_factor_al colour_factor_al nu_eff_used_in_astrometry centroid_pos_al
centroid_pos_error_al centroid_pos_ac transit_proc_flags ccd_proc_flags multipeak blended g_mag""".split()
OUT = ["source_id","tid","t","th","w","s","n","chi","fw","cf","mp","bl","bad","g","ac","fov"]

def binrow(r):
    w, e, th = (np.asarray(x, float) for x in (r.centroid_pos_al, r.centroid_pos_error_al, r.scan_pos_angle)); tt = np.asarray(r.obs_time_tcb, float); n = len(w)
    if n < 3 or not np.isfinite(r.obs_time_bary_corr) or len(tt) != n or len(th) != n: return None
    fl = np.full(n, 32); g = np.nan_to_num(np.asarray(r.ccd_proc_flags, float), nan=32).astype(int)[:n]; fl[:len(g)] = g
    ok = np.isfinite(w) & np.isfinite(e) & (e > 0) & np.isfinite(th) & np.isfinite(tt) & (np.abs(w) < 1e5) & ((fl & E.BAD_CCD) == 0) & np.isin(fl & 15, E.OK_IPD); ok[0] = False
    if ok.sum() < 3: return None
    w0, s0 = w[ok], e[ok]; m = np.median(w0); mad = 1.4826 * np.median(np.abs(w0 - m)) + 1e-9; k = np.abs(w0 - m) < 4 * np.maximum(mad, s0)
    if k.sum() < 3: return None
    p = 1 / s0[k] ** 2; W = p.sum(); wb = (p * w0[k]).sum() / W; chi = ((w0[k] - wb) ** 2 * p).sum() / max(k.sum() - 1, 1)
    cf = np.asarray(r.colour_factor_al, float); cf = np.nanmean(cf) if len(cf) else np.nan; ac = np.asarray(r.centroid_pos_ac, float); ac = ac[np.isfinite(ac)]
    t = ((tt[ok][k] * p).sum() / W + r.obs_time_bary_corr - E.T_REF_NS) / E.YR_NS; a = np.radians(th[ok][k]); a = np.arctan2((p * np.sin(a)).sum(), (p * np.cos(a)).sum())
    return (r.source_id, r.transit_id, t, a, wb, 1 / np.sqrt(W), int(k.sum()), chi, r.parallax_factor_al, cf, bool(r.multipeak), bool(r.blended), bool((int(r.transit_proc_flags) >> 15) & 1),
            float(r.g_mag) if r.g_mag is not None else np.nan, np.median(ac) if len(ac) else np.nan, 1 + ((int(r.transit_id) >> 15) & 3))

def _go(a):
    global _ctx
    key, ids, out = a; f = f"{out}/{hashlib.sha1((key + str(ids[0]) + str(len(ids))).encode()).hexdigest()[:16]}.parquet"
    if os.path.exists(f): return len(ids)
    for k in range(6):
        try:
            if _ctx is None:
                from datafusion import SessionContext, SessionConfig
                from datafusion.object_store import Http
                p = "datafusion.execution.parquet."
                _ctx = SessionContext(SessionConfig().set(p + "pushdown_filters", "true").set(p + "enable_page_index", "true").set("datafusion.execution.target_partitions", "1"))
                _ctx.register_object_store("https://", Http(HOST), "cdn.gea.esac.esa.int")
            n = "t" + str(abs(hash((key, k, ids[0])))); _ctx.register_parquet(n, f"{HOST}/{key}")
            d = _ctx.sql(f"select {','.join(COLS)} from {n} where source_id in ({','.join(map(str, ids))})").to_pandas(); _ctx.deregister_table(n)
            R = [x for x in map(binrow, d.itertuples(index=False)) if x is not None]
            pd.DataFrame(R, columns=OUT).to_parquet(f); return d.source_id.nunique()
        except Exception as e: err = str(e)[:200]; time.sleep(2 * 2 ** k)
    print("ERR", key[-40:], err, flush=True); return 0

def main(ids, out, nproc, chunk=60):
    os.makedirs(out, exist_ok=True)
    f = pd.read_parquet("programs/planets/out/findex.parquet").groupby("key").agg(lo=("lo", "min"), hi=("hi", "max")).sort_values("lo"); lo, hi, ks = f.lo.values, f.hi.values, f.index.values; J = {}
    for s in sorted(int(i) for i in ids):
        j = np.searchsorted(lo, s, "right") - 1
        for q in (j, j - 1):
            if q >= 0 and lo[q] <= s <= hi[q]: J.setdefault(ks[q], []).append(s)
    L = [(k, v[a:a + chunk], out) for k, v in J.items() for a in range(0, len(v), chunk)]; t = time.time(); n = 0
    with ProcessPoolExecutor(nproc) as ex:
        for i, x in enumerate(ex.map(_go, L)):
            n += x
            if i % 20 == 0: print(time.strftime("%T"), i, len(L), n, f"{time.time()-t:.0f}s", flush=True)
    print(f"DONE {len(ids)} asked, {n} got, {len(L)} reads, {time.time()-t:.0f}s", flush=True)

if __name__ == "__main__": main(pd.read_parquet(sys.argv[1]).source_id.tolist(), sys.argv[2], int(sys.argv[3]))
