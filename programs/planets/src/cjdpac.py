"""Where are the 49 hosts in Gaia's own results? One query per table by source_id -> data/planets/cj/dpac_*.parquet"""
import sys; sys.path.insert(0, '.'); import pandas as pd; from gdr4 import tap; D = 'data/planets/cj/'; o = pd.read_parquet(D + 'open.parquet'); ids = ','.join(map(str, o.sid))
for t in ('nss_two_body_orbit', 'nss_acceleration_astro', 'nss_multiple_orbits', 'gaia_source', 'all_source_astrometry'):
    try: d = tap.tap(f'select * from gaiadr4.{t} where source_id in ({ids})'); d.to_parquet(D + f'dpac_{t}.parquet'); print(t, len(d), d.source_id.nunique(), flush=True)
    except Exception as e: print(t, 'FAILED', str(e)[:200], flush=True)
