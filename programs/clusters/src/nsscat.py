"""Published DR4 orbits of cluster members, ranked by A = a_phot[AU]/P[yr]^(2/3) = M2/(M1+M2)^(2/3) for a dark companion."""
import sys; sys.path.insert(0,'programs/clusters/src')
import pandas as pd,numpy as np, gctab as gt
c=gt.load().set_index('name')
d=pd.concat([pd.read_parquet(f'data/clusters/nss/{t}.parquet').assign(tab=t) for t in ('NssTwoBodyOrbit','NssTwoBodyOrbitSupp')]).reset_index(drop=True)
d['D']=c.D.reindex(d.cluster).values
d['dpm']=np.hypot(d.pmra-c.pmra.reindex(d.cluster).values,d.pmdec-c.pmdec.reindex(d.cluster).values)
d['dplx']=(d.parallax-1/d.D)/np.hypot(d.parallax_error,0.02)
if not d.semi_major_axis.notna().any():
    pass
m=d[d.semi_major_axis.notna()&(d.dpm<1.0+3*d.pmra_error)&(abs(d.dplx)<5)].copy()
m['A']=m.semi_major_axis*m.D/(m.period/365.25)**(2/3); m['eA']=m.A*m.semi_major_axis_error/m.semi_major_axis
pd.set_option('display.width',250,'display.max_rows',500)
if __name__=='__main__':
    print(len(d),d.semi_major_axis.notna().sum(),len(m)); print(m.solution_type.value_counts())
    print(m.sort_values('A',ascending=False)[['source_id','cluster','r_arcmin','solution_type','period','period_error','eccentricity','semi_major_axis','semi_major_axis_error','significance','parallax','parallax_error','D','dplx','dpm','A','eA','gof']].head(70).round(3).to_string())
