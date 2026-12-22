"""Fetch DACE RVs for the 10 pc sample, trying several names -> data/planets/rv/<source_id>.parquet"""
import sys; sys.path.insert(0, 'programs/planets/src')
import pandas as pd, os, rv
from concurrent.futures import ThreadPoolExecutor
n = pd.read_parquet('programs/planets/out/nsd.parquet'); n = n[n.model_type == 'lin']
def go(r):
    p = rv.D + f'{r.source_id}.parquet'
    if os.path.exists(p): return
    best = None
    for nm in ([f'HIP {int(r.hip)}'] if r.hip == r.hip else []) + [r.gliese, r.simbad, r.common_name]:
        if not isinstance(nm, str) or not nm.strip(): continue
        try:
            t = rv.get(nm.strip())
            if len(t) and (best is None or len(t) > len(best)): best = t
            if best is not None and len(best) > 20: break
        except Exception as e: print(nm, repr(e)[:80], flush=True)
    if best is None: best = pd.DataFrame(dict(rjd=[]))
    best.to_parquet(p); print(r.common_name, len(best), flush=True)
with ThreadPoolExecutor(3) as ex: list(ex.map(go, n.itertuples()))
