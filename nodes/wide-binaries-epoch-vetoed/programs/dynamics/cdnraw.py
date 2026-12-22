"""Raw golden-sample epochs (G < 16) by page-level range reads, binned to transits with the same rules as gdr4.epochs.
fetch(ids, nproc) -> data/dynamics/raw/<source_id>.parquet;  load(source_id) -> transit frame like gdr4.epochs.load.
Reader pattern from programs/planets/src/cdn.py. CLI: cdnraw.py ids.parquet [nproc]"""
import os, sys, time, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../..")); sys.path.insert(0, ROOT)
from gdr4 import epochs as E
RAW = ROOT + "/data/dynamics/raw"; HOST = "https://cdn.gea.esac.esa.int"; _ctx = None
COLS = """source_id transit_id ra0 dec0 obs_time_tcb obs_time_bary_corr scan_pos_angle parallax_factor_al colour_factor_al centroid_pos_al
centroid_pos_error_al used_by_agis_al transit_proc_flags ccd_proc_flags multipeak blended""".split()


def _go(a):
    global _ctx
    key, ids = a
    for k in range(5):
        try:
            if _ctx is None:
                from datafusion import SessionContext, SessionConfig
                from datafusion.object_store import Http
                p = "datafusion.execution.parquet."
                _ctx = SessionContext(SessionConfig().set(p + "pushdown_filters", "true").set(p + "enable_page_index", "true").set("datafusion.execution.target_partitions", "1"))
                _ctx.register_object_store("https://", Http(HOST), "cdn.gea.esac.esa.int")
            n = "t" + str(abs(hash((key, k, ids[0])))); _ctx.register_parquet(n, f"{HOST}/{key}")
            d = _ctx.sql(f"select {','.join(COLS)} from {n} where source_id in ({','.join(map(str, ids))})").to_pandas(); _ctx.deregister_table(n)
            for s, g in d.groupby("source_id"): g.reset_index(drop=True).to_parquet(f"{RAW}/{s}.parquet")
            return d.source_id.nunique()
        except Exception as e: err = str(e)[:200]; time.sleep(2 * 2 ** k)
    print("ERR", key[-40:], err, flush=True); return 0


def fetch(ids, nproc=4):
    os.makedirs(RAW, exist_ok=True); ids = [int(i) for i in ids if not os.path.exists(f"{RAW}/{int(i)}.parquet")]
    f = pd.read_parquet(ROOT + "/programs/planets/out/findex.parquet").groupby("key").agg(lo=("lo", "min"), hi=("hi", "max")).sort_values("lo"); lo, hi, ks = f.lo.values, f.hi.values, f.index.values; J = {}
    for s in sorted(ids):
        j = np.searchsorted(lo, s, "right") - 1
        for q in (j, j - 1):
            if q >= 0 and lo[q] <= s <= hi[q]: J.setdefault(ks[q], []).append(s)
    L = [(k, v[a:a + 25]) for k, v in J.items() for a in range(0, len(v), 25)]; t = time.time()
    with ProcessPoolExecutor(nproc) as ex: n = sum(ex.map(_go, L))
    print(f"{len(ids)} asked, {n} got, {len(L)} reads, {time.time()-t:.0f}s", flush=True)


def ccds(df):
    """Same cuts as gdr4.epochs.ccds, for list columns."""
    o = {k: [] for k in ("tr", "t", "th", "w", "s", "fw", "cf", "used", "fov")}
    for j, r in enumerate(df.itertuples(index=False)):
        w, e, th = (np.asarray(x, float) for x in (r.centroid_pos_al, r.centroid_pos_error_al, r.scan_pos_angle)); tt = np.asarray(r.obs_time_tcb, float); n = len(w)
        fl = np.full(n, 32); g = np.nan_to_num(np.asarray(r.ccd_proc_flags, float), nan=32).astype(int)[:n]; fl[:len(g)] = g
        if n < 3 or (int(r.transit_proc_flags) >> 15) & 1 or not np.isfinite(r.obs_time_bary_corr) or bool(r.multipeak) or bool(r.blended): continue
        ok = np.isfinite(w) & np.isfinite(e) & (e > 0) & np.isfinite(th) & np.isfinite(tt) & (np.abs(w) < 1e5) & ((fl & E.BAD_CCD) == 0) & np.isin(fl & 15, E.OK_IPD); ok[0] = False; i = np.where(ok)[0]
        o["tr"].append(np.full(len(i), j)); o["t"].append((tt[i] + r.obs_time_bary_corr - E.T_REF_NS) / E.YR_NS); o["th"].append(np.radians(th[i])); o["w"].append(w[i]); o["s"].append(e[i])
        o["fw"].append(np.full(len(i), r.parallax_factor_al)); o["cf"].append(np.zeros(len(i))); o["used"].append(np.ones(len(i), bool)); o["fov"].append(np.full(len(i), 1 + ((int(r.transit_id) >> 15) & 3)))
    return pd.DataFrame({k: np.concatenate(v) if v else [] for k, v in o.items()})


def load(sid): return E.bin_transits(ccds(pd.read_parquet(f"{RAW}/{int(sid)}.parquet")))


if __name__ == "__main__": fetch(pd.read_parquet(sys.argv[1]).source_id.tolist() + [510911618569239040], int(sys.argv[2]) if len(sys.argv) > 2 else 4)
