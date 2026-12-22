"""Fetch complete raw epoch astrometry of chosen G < 16 sources from the bulk golden sample with page-level range reads.
usage: cdn.py ids.csv [nthreads]     output: data/planets/raw/<source_id>.parquet (all 37 columns, list columns kept as lists)"""
import sys, os, time, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
RAW = 'data/planets/raw'; HOST = 'https://cdn.gea.esac.esa.int'
COLS = """source_id transit_id ra0 dec0 agis_source_excess_noise obs_time_tcb obs_time_bary_corr scan_pos_angle zeta parallax_factor_al
colour_factor_al nu_eff_used_in_astrometry centroid_pos_al centroid_pos_error_al used_by_agis_al transit_proc_flags ccd_proc_flags multipeak blended
g_mag g_class gates source_dist_to_last_ci ac_rate sub_pixel_coord mu""".split()
_ctx = None


def ctx():
    global _ctx
    if _ctx is None:
        from datafusion import SessionContext, SessionConfig
        from datafusion.object_store import Http
        p = 'datafusion.execution.parquet.'
        c = SessionConfig().set(p + 'pushdown_filters', 'true').set(p + 'enable_page_index', 'true').set('datafusion.execution.target_partitions', '1')
        _ctx = SessionContext(c); _ctx.register_object_store('https://', Http(HOST), 'cdn.gea.esac.esa.int')
    return _ctx


def go(a):
    key, ids = a
    for k in range(5):
        try:
            c = ctx(); n = 't' + str(abs(hash((key, k, ids[0]))))
            c.register_parquet(n, f'{HOST}/{key}')
            d = c.sql(f"select {','.join(COLS)} from {n} where source_id in ({','.join(map(str, ids))})").to_pandas()
            c.deregister_table(n)
            for s, g in d.groupby('source_id'): g.reset_index(drop=True).to_parquet(f'{RAW}/{s}.parquet')
            miss = set(ids) - set(d.source_id.unique())
            return len(ids) - len(miss), miss
        except Exception as e:
            err = str(e)[:200]; time.sleep(2 * 2 ** k)
    return 0, {('ERR', err)}


def plan(ids):
    f = pd.read_parquet('programs/planets/out/findex.parquet').groupby('key').agg(lo=('lo', 'min'), hi=('hi', 'max')).sort_values('lo')
    lo, hi, ks = f.lo.values, f.hi.values, f.index.values; jobs = {}
    for s in sorted(ids):
        j = np.searchsorted(lo, s, 'right') - 1
        for q in (j, j - 1):
            if q >= 0 and lo[q] <= s <= hi[q]: jobs.setdefault(ks[q], []).append(int(s))
    return list(jobs.items())


if __name__ == '__main__':
    os.makedirs(RAW, exist_ok=True)
    ids = [i for i in pd.read_csv(sys.argv[1]).source_id if not os.path.exists(f'{RAW}/{i}.parquet')]
    J = plan(ids); print(len(ids), 'sources', len(J), 'files', flush=True); t = time.time(); n = 0; miss = set()
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 5) as ex:
        for i, (a, m) in enumerate(ex.map(go, J, chunksize=4)):
            n += a; miss |= m
            if i % 200 == 199: print(i + 1, n, f'{time.time()-t:.0f}s', flush=True)
    print('done', n, f'{time.time()-t:.0f}s missing', len(miss), list(miss)[:5])
