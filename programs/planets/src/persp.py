"""Catalogue accelerations (nss_acceleration_astro, nss_multiple_orbits) of nearby fast stars: how many lie along the proper motion, by whether Gaia has a radial velocity?"""
import sys; sys.path.insert(0,'.'); from gdr4 import tap; import numpy as np, pandas as pd
O='programs/planets/out/'
c=["source_id","solution_type","significance","acceleration_ra","acceleration_dec","acceleration_ra_error","acceleration_dec_error","parallax","pmra","pmdec"]
N=pd.concat([pd.read_parquet(O+f"{x}.parquet")[c].assign(tab=x) for x in ("nss_acceleration_astro","nss_acceleration_astro_supp","nss_multiple_orbits")]); print("rows",len(N))
N=N[N.parallax*np.hypot(N.pmra,N.pmdec)>15000]; L=N.source_id.unique(); print("fast stars",len(L)); S=pd.concat([tap.tap("select source_id,radial_velocity,phot_g_mean_mag,bp_rp from gaiadr4.gaia_source where source_id in (%s)"%",".join(map(str,L[i:i+300]))) for i in range(0,len(L),300)]); R=N.merge(S,on="source_id")
mu=np.hypot(R.pmra,R.pmdec); R['mu']=mu; R['al']=(R.acceleration_ra*R.pmra+R.acceleration_dec*R.pmdec)/mu*1e3; R['ac']=(R.acceleration_ra*R.pmdec-R.acceleration_dec*R.pmra)/mu*1e3; R["K"]=2.0457*R.parallax/1e3*mu/1e3; R['rv_equiv']=-R.al/R.K; R['ang']=np.degrees(np.arctan2(abs(R.ac),abs(R.al))); R.to_parquet(O+'persp.parquet')
for t,g in R.groupby('tab'):
    for lab,k in (('RV',g.radial_velocity.notna()),('no RV',g.radial_velocity.isna())): q=g[k]; print(t,lab,len(q),'within 15 deg of the motion',(q.ang<15).sum(),'expected',round(len(q)/6,1),'and |v|<600',((q.ang<15)&(q.rv_equiv.abs()<600)).sum())
print(R[(R.ang<15)&(R.radial_velocity.isna())].sort_values('K',ascending=False)[['source_id','tab','solution_type','significance','phot_g_mean_mag','bp_rp','parallax','mu','al','ac','rv_equiv','ang']].head(25).round(1).to_string())
