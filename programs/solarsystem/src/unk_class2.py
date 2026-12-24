"""Check of unk_class.py on the tracks of known asteroids: class and H against the catalogue; table class.csv for all."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import pandas as pd,numpy as np,glob; D='data/solarsystem/unk/'; CL=['NEO','MC','HUN','MB','OUT']
c=pd.read_csv(D+'census.csv').set_index('source_id'); z=pd.concat([pd.read_parquet(f) for f in glob.glob(D+'class/*_0.4.parquet')]); z.to_parquet(D+'class_smp.parquet'); g=z.groupby('source_id'); r=pd.DataFrame({n:(z.cls==i).groupby(z.source_id).mean() for i,n in enumerate(CL)}); r['H16'],r['H50'],r['H84']=[g.H.quantile(x) for x in (.16,.5,.84)]; r=r.join(c[['A','B','ntr','span_d','rate_ash','G','elong','eclat','t0','ra','dec']]); r['known']=r.A|r.B
m=pd.read_parquet(D+'mpcorb.parquet').drop_duplicates('name').set_index('name'); x=pd.concat([pd.read_csv(D+'idA_type5.csv'),pd.read_csv(D+'idB_type5.csv')]); x['source_id']=-(x.sid.abs()); x=x.sort_values('sep').drop_duplicates('source_id').set_index('source_id'); r['name']=x.name; r.to_csv(D+'class.csv'); k=r[r.known].copy()
for h in 'Haei': k['t'+h]=k.name.map(m[h])
q=k.ta*(1-k.te); k['tc']=np.select([q<1.3,q<1.666,k.ta<2,k.ta<3.6],['NEO','MC','HUN','MB'],'OUT'); print('tracks known',len(k),'objects',k.name.nunique(),'unmatched',(~r.known).sum()); print('true',k.tc.value_counts().to_dict(),'expected',k[CL].sum().round(1).to_dict()); print('unmatched expected',r[~r.known][CL].sum().round(1).to_dict())
print(k[k.tc!='MB'][['name','span_d','ntr','G','NEO','MC','HUN','MB','tH','H16','H50','H84','ta','te','ti']].round(2).to_string())
d=k.tH-k.H50; print('H true minus median: quantiles',d.quantile([.05,.16,.5,.84,.95]).round(2).tolist(),'inside 16 to 84',((k.tH>k.H16)&(k.tH<k.H84)).mean().round(2))
for h in (16,17,17.5,18,18.5,19): p=(z.H<h).groupby(z.source_id).mean(); print('H <',h,'known tracks true',(k.tH<h).sum(),'expected',round(p[k.index].sum(),1),'unmatched expected',round(p[r.index[~r.known]].sum(),1))
