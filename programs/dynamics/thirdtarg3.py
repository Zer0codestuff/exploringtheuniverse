"""G1, clean fresh sample: heavy dark companions of the wider GAMS list (class III at 5%, DR4 host mass without flag M) that are not in the first sample. Writes targ3 (all of them) and cones3 (those without cones in targ2)."""
import pandas as pd,numpy as np
from thirdtarg import cones,D
c=pd.read_csv('data/dynamics/light/gams_ptr05.csv',low_memory=False);t=pd.read_parquet(D+'targ1.parquet',columns=['source_id','grp']);c=c[~c.source_id.isin(t.source_id)&~c.m1_flag_m.astype(bool)];c['m2']=c.m1*c.q_min
o=pd.read_parquet(D+'orbits.parquet');x=c[['source_id','m1','m2','p_tr','amrf','goodness_of_fit','phot_g_mean_mag','b']].merge(o,on='source_id');x=x[x.period.between(50,3500)&(x.parallax>.6)&(x.significance>5.2)].copy()
x['plx']=x.parallax;x['ep']=x.parallax_error;x['P']=x.period/365.25;e=x.eccentricity;x['grp']=np.where(x.m2.between(1.2,2.5)|(x.m2.between(.95,1.2)&(e>.25)),'heavy3',np.where(x.m2.between(.45,.85),'light3','other3'));x=x[x.grp!='other3'].reset_index(drop=True)
u=pd.read_parquet(D+'targ2.parquet',columns=['source_id','grp']);x['in2']=x.source_id.isin(u[u.grp=='fresh'].source_id);print(x.groupby(['grp','in2']).size());x.to_parquet(D+'targ3.parquet');k=cones(x,0);k.to_parquet(D+'cones3.parquet');print(len(k),'cones',x.groupby('grp')[['m2','period','significance','plx','p_tr']].median())
