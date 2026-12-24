"""Where does the ground miss asteroids? Unknown movers of DR4 against all transits of known asteroids with the same limits (after 2016-12-01, same magnitude), by declination and ecliptic latitude."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,duckdb; D='data/solarsystem/unk/'; T0=2526.
from astropy.coordinates import SkyCoord
con=duckdb.connect(); con.execute("set threads=3; set memory_limit='3GB'")
import os
if not os.path.exists(D+'known_tr.parquet'): con.execute(f"copy (select source_id,transit_id,avg(epoch) t,avg(ra) ra,avg(dec) dec,avg(g_mag) g from read_parquet('data/solarsystem/obs/*.parquet') where epoch>{T0} and ra is not null group by 1,2 having avg(g_mag)>18.5) to '{D}known_tr.parquet' (format parquet)")
k=pd.read_parquet(D+'known_tr.parquet'); s=pd.read_parquet(D+'src.parquet').drop_duplicates('source_id').set_index('source_id'); k=k[k.source_id.map(s.type).eq(3)]; c=pd.read_csv(D+'census.csv').set_index('source_id'); print(c.cls.value_counts().to_string()); o=pd.read_parquet(D+'type5.parquet'); u=o.dropna(subset=['ra']).groupby(['source_id','transit_id']).agg(t=('epoch','mean'),ra=('ra','mean'),dec=('dec','mean'),g=('g_mag','mean')).reset_index(); u=u[u.source_id.map(c.cls).str.startswith('real')&(u.t>T0)]; com={-4164632357,-4161343285,-4172281477,-4171251926}; u=u[~u.source_id.isin(com)]; u['known']=u.source_id.isin(c.index[c.A|c.B])|u.source_id.isin([-4161390590,-4162401559,-4163320937,-4156977495,-4159022555,-4161653804]); u['g']=u.g.fillna(u.source_id.map(c.G))
print(len(k),'transits of known',u.groupby('known').size().to_dict(),u.groupby('known').source_id.nunique().to_dict())
for z in (k,u): z['lat']=SkyCoord(z.ra.values,z.dec.values,unit='deg').barycentrictrueecliptic.lat.deg
print('G of known',k.g.quantile([.1,.5,.9]).tolist(),'unknown',u.g.quantile([.1,.5,.9]).tolist())
def tab(v,bins):
    a=pd.cut(k[v],bins); b=pd.cut(u[v],bins); r=pd.DataFrame(dict(known=a.value_counts(),unmatched=b[~u.known].value_counts(),later=b[u.known].value_counts())).sort_index(); r['src']=u[~u.known].groupby(pd.cut(u[~u.known][v],bins)).source_id.nunique(); r['src_all']=u.groupby(b).source_id.nunique(); r['per 1e5']=(r.unmatched/r.known*1e5).round(1); r['all per 1e5']=((r.unmatched+r.later)/r.known*1e5).round(1); print(v); print(r.to_string())
tab('g',[18.5,19,19.5,20,20.25,20.5,20.75,21.5]); k=k[(k.g>19.5)]; u=u[u.g>19.5]; tab('dec',[-90,-60,-45,-30,-15,0,30,90]); tab('lat',[-90,-30,-20,-10,0,10,20,30,90])
