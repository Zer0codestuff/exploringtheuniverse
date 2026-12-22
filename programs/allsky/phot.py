"""Per-transit G photometry of chosen sources straight from the bulk EpochPhotometry files (page-level range reads, no DataLink).
fetch(ids, nproc) -> writes data/allsky/phot/<source_id>.parquet with t [Julian years from J2017.5, at Gaia, not barycentric], m, e, bp, rp, tid, flags."""
import os, sys, time, numpy as np, pandas as pd, pyarrow as pa, pyarrow.parquet as pq, concurrent.futures as cf
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import remote, ephem
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "data", "allsky"); DIR = OUT + "/phot"
def region(key): return key.split("region=")[1].split("/")[0]
def span(r):
    """source_id range of a region name (hex base pixel, then base-4 digits)."""
    L = len(r) - 1; px = int(r[0], 16) * 4 ** L + (int(r[1:], 4) if L else 0); s = 2 ** (59 - 2 * L); return px * s, (px + 1) * s
def index():
    """min and max source_id of every bulk photometry file, cached (one footer read per file, built lazily per region)."""
    f = pd.read_parquet(OUT + "/files_phot.parquet"); f["reg"] = f.key.map(region); a = f.reg.map(span); f["lo"] = [x[0] for x in a]; f["hi"] = [x[1] for x in a]; return f

def build(nthread=1):
    """source_id range of every bulk photometry file -> data/allsky/phot_index.parquet. Resumable."""
    o = OUT + "/phot_index.csv"; done = set(pd.read_csv(o, header=None, names=["key", "lo", "hi"]).key) if os.path.exists(o) else set()
    f = pd.read_parquet(OUT + "/files_phot.parquet"); f = f[~f.key.isin(done)]; h = open(o, "a", buffering=1); ss = remote.sess()
    def go(a):
        _, p = remote.footer(remote.CDN + a[0], a[1], 1 << 16); m = p.metadata
        c = [m.row_group(i).column(1).statistics for i in range(m.num_row_groups)]; return a[0], min(x.min for x in c), max(x.max for x in c)
    with cf.ThreadPoolExecutor(nthread) as ex:
        for r in ex.map(go, list(zip(f.key, f["size"]))): h.write(f"{r[0]},{r[1]},{r[2]}\n")
    print("index done")

_ctx = None
def _query(a):
    global _ctx
    key, ids = a
    from datafusion import SessionContext, SessionConfig
    from datafusion.object_store import Http
    for k in range(6):
        try:
            if _ctx is None:
                q = "datafusion.execution.parquet."; c = SessionConfig().set(q + "pushdown_filters", "true").set(q + "enable_page_index", "true").set("datafusion.execution.target_partitions", "1")
                _ctx = SessionContext(c); _ctx.register_object_store("https://", Http("https://cdn.gea.esac.esa.int"), "cdn.gea.esac.esa.int")
            n = f"t{abs(hash((key, k, ids[0])))}"; _ctx.register_parquet(n, remote.CDN + key)
            d = _ctx.sql(f"select source_id,transit_id,g_n_obs,g_flux,g_flux_error,g_mag,bp_mag,rp_mag,transit_proc_flags from {n} where source_id in ({','.join(map(str, ids))})").to_pandas(); _ctx.deregister_table(n)
            for s, g in d.groupby("source_id"):
                pd.DataFrame(dict(t=(ephem.tcb(g.transit_id.values) - ephem.TREF) / ephem.YR, m=g.g_mag.values, e=1.0857362 * (g.g_flux_error / g.g_flux).values, bp=g.bp_mag.values, rp=g.rp_mag.values,
                                  n=g.g_n_obs.values, tid=g.transit_id.values, fl=g.transit_proc_flags.values)).sort_values("t").to_parquet(f"{DIR}/{s}.parquet")
            return len(ids), sorted(set(ids) - set(d.source_id))
        except Exception as e:
            err = repr(e)[:200]; _ctx = None; time.sleep(3 * 2 ** k)
    return 0, [err]

def fetch(ids, nproc=2, verbose=True):
    os.makedirs(DIR, exist_ok=True); ids = sorted(int(i) for i in set(ids) if not os.path.exists(f"{DIR}/{int(i)}.parquet"))
    x = pd.read_csv(OUT + "/phot_index.csv", header=None, names=["key", "lo", "hi"]).drop_duplicates("key").sort_values("lo"); lo, hi, ks = x.lo.values, x.hi.values, x.key.values; J = {}
    for s in ids:
        j = np.searchsorted(lo, s, "right") - 1
        for q in (j, j - 1):
            if q >= 0 and lo[q] <= s <= hi[q]: J.setdefault(ks[q], []).append(s)
    J = list(J.items()); t0 = time.time(); bad = []
    if verbose: print(len(ids), "sources in", len(J), "files", flush=True)
    with cf.ProcessPoolExecutor(nproc) as ex:
        for i, (n, b) in enumerate(ex.map(_query, J)):
            bad += b
            if verbose and i % 100 == 99: print(time.strftime("%T"), i + 1, len(J), f"{(time.time()-t0)/(i+1):.2f} s/file", flush=True)
    return bad
def load(s): return pd.read_parquet(f"{DIR}/{int(s)}.parquet")
if __name__ == "__main__":
    if sys.argv[1] == "index": build(int(sys.argv[2]))
    else: print("missing", fetch(pd.read_parquet(sys.argv[1]).source_id.tolist(), int(sys.argv[2])))
