"""Index of source_id ranges per row group of the golden epoch-astrometry files -> out/findex.parquet"""
import sys; sys.path.insert(0, 'programs/allsky')
import pandas as pd, remote
from concurrent.futures import ThreadPoolExecutor
d = pd.read_parquet('data/allsky/files_astro.parquet'); d = d[d.key.str.endswith('.parquet')]
def go(a):
    k, s = a
    try:
        f, p = remote.footer(remote.CDN + k, s, 1 << 16); m = p.metadata; r = []
        for i in range(m.num_row_groups):
            c = m.row_group(i).column(1); r.append((k, i, c.statistics.min, c.statistics.max, m.row_group(i).num_rows))
        return r
    except Exception as e:
        print('FAIL', k, e, flush=True); return []
with ThreadPoolExecutor(24) as ex: R = [x for l in ex.map(go, zip(d.key, d['size'])) for x in l]
o = pd.DataFrame(R, columns=['key', 'rg', 'lo', 'hi', 'rows']).sort_values('lo'); o.to_parquet('programs/planets/out/findex.parquet'); print(len(o), o.key.nunique())
