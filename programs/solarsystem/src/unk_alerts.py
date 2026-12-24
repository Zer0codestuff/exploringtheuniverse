"""Were the unmatched Gaia movers already announced as Gaia Solar System alerts (gaiadr4.sso_alerts)? Match by transit_id."""
import sys; sys.path[:0]=['.']
import pandas as pd
from gdr4 import tap
A=tap.tap("select alert_id,transit_id from gaiadr4.sso_alerts"); print('alert rows',len(A),'alerts',A.alert_id.nunique())
k=pd.read_csv('nodes/unknown-asteroids-seen-by-gaia/data/tracks.csv'); s=','.join(map(str,k.source_id)); G=tap.tap(f"select distinct source_id,transit_id from gaiadr4.sso_observation where source_id in ({s})")
m=G.merge(A,on='transit_id'); print('movers with an alert transit',m.source_id.nunique(),'of',k.source_id.nunique())
r=m.groupby('source_id').agg(alerts=('alert_id',lambda x:' '.join(map(str,sorted(set(x))))),n=('transit_id','nunique')).reset_index().merge(k[['source_id','date','G','dec','status','counts_as_unknown']],on='source_id',how='left'); r.to_csv('data/solarsystem/unk/alerts.csv',index=False)
print(r[r.counts_as_unknown].to_string()); print('known ones',(~r.counts_as_unknown).sum()); print(r[r.status.str.contains('body')|r.status.str.contains('PB161|VX3')].status.tolist())
u=k[k.counts_as_unknown]; print('unknown by year',u.date.str[:4].value_counts().sort_index().to_dict())
