"""Velocities of the stars in the census: gaia_source, all_source_rvs, and the velocity used by the single-star solution."""
import sys,glob,os; sys.path.insert(0,'.')
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from gdr4 import tap
S=[f'data/planets/rvc/{k}{s}.parquet' for k in('acceleration_astro','two_body_orbit','multiple_orbits') for s in('','_supp')]
ids=sorted(set().union(*[set(pd.read_parquet(f).source_id) for f in S])); print(len(ids),'stars')
Q={'gs':'select source_id,ra,dec,phot_g_mean_mag,bp_rp,radial_velocity,radial_velocity_error,rv_nb_transits from gaiadr4.gaia_source',
 'rvs':'select source_id,radial_velocity_single,radial_velocity_single_is_valid,rv_invalid_reason,has_systemic_rv,radial_velocity_sys from gaiadr4.all_source_rvs',
 'asa':'select source_id,rv_used_in_astrometry as rv_used_single from gaiadr4.all_source_astrometry'}
def g(a):
    k,i=a; return k,tap.tap(Q[k]+' where source_id in ('+','.join(map(str,ids[i:i+500]))+')')
o={k:[] for k in Q}
with ThreadPoolExecutor(2) as ex:
    for k,d in ex.map(g,[(k,i) for k in Q for i in range(0,len(ids),500)]): o[k].append(d)
m=pd.DataFrame({'source_id':ids})
for k in Q: m=m.merge(pd.concat(o[k]).drop_duplicates('source_id'),on='source_id',how='left')
m.to_parquet('data/planets/rvc/vel.tmp'); os.rename('data/planets/rvc/vel.tmp','data/planets/rvc/vel.parquet'); print(m.notna().sum())
