"""Public RV time series from DACE. rv.get(name) -> DataFrame(jd, rv, err [m/s], ins, plus activity columns), cached in data/planets/rv."""
import os, sys, re, warnings; warnings.filterwarnings('ignore')
import numpy as np, pandas as pd
D = 'data/planets/rv/'
def get(name, refresh=False):
    p = D + re.sub(r'\W+', '_', name) + '.parquet'
    if os.path.exists(p) and not refresh: return pd.read_parquet(p)
    from dace_query.spectroscopy import Spectroscopy
    t = Spectroscopy.get_timeseries(name, sorted_by_instrument=False, output_format='pandas')
    t = pd.DataFrame(t); os.makedirs(D, exist_ok=True)
    for c in t.columns:
        if t[c].dtype == object: t[c] = t[c].astype(str)
    t.to_parquet(p); return t
if __name__ == '__main__':
    for n in sys.argv[1:]:
        try: t = get(n); print(n, t.shape, list(t.columns)[:60]); print(t.head(2).T.to_string()[:3000])
        except Exception as e: print(n, 'ERR', repr(e)[:300])
