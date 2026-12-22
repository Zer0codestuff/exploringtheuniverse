"""Mean star motions of Gaia DR3 per sky cell (level 4, 3.7 deg) and magnitude bin, from a random 1/6 of the catalogue."""
import sys; sys.path[:0]=['.']
from gdr4 import tap
import pandas as pd,time
R=[]
for k in range(6):
    a,b=k*50000000,(k+1)*50000000
    q=f"select gaia_healpix_index(4,source_id) as h, floor(phot_g_mean_mag) as g, count(*) as n, sum(pmra) as sra, sum(pmdec) as sde, sum(pmra*pmra) as qra, sum(pmdec*pmdec) as qde from gaiadr3.gaia_source where random_index >= {a} and random_index < {b} and phot_g_mean_mag between 9 and 19 and abs(pmra)<150 and abs(pmdec)<150 group by h, g"
    for tr in range(6):
        try: d=tap.tap_async(q); break
        except Exception as ex: print(k,tr,repr(ex)[:150],flush=True); time.sleep(60)
    else: continue
    R.append(d); print(k,len(d),d.n.sum(),flush=True)
pd.concat(R).groupby(['h','g'],as_index=False).sum().to_parquet('data/solarsystem/pm/fields.parquet')
