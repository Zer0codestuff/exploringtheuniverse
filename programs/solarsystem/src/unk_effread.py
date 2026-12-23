"""Detection rate per predicted transit (numbered asteroids) and expected against found pairs for objects DR4 has not under their name. unk_effread.py"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,re,os,duckdb; D='data/solarsystem/unk/'; q=pd.read_parquet(D+'src.parquet',columns=['source_id','number_mp','denomination','type']).drop_duplicates('source_id')
c=pd.read_parquet(D+'eff_cal.parquet').reset_index(drop=True); s=dict(zip(q.number_mp,q.source_id)); c['sid']=c.num.map(s); ids=pd.DataFrame(dict(source_id=c.sid.dropna().astype('int64').unique())); k=duckdb.connect(config=dict(threads=2,memory_limit='1GB')).execute(f"select source_id,t,g from read_parquet('{D}known_tr.parquet') where source_id in (select source_id from ids)").df(); print('numbered sample',c.num.nunique(),'objects with predicted transits,',c[c.V<20.5].num.nunique(),'brighter than 20.5; in DR4',c[c.V<20.5].drop_duplicates('num').sid.notna().mean())
def match(c,k):
    g={a:(b.t.values,b.g.values) for a,b in k[k.source_id.isin(c.sid.dropna())].groupby('source_id')}; o=np.zeros(len(c),bool); G=np.full(len(c),np.nan)
    for i,(a,t) in enumerate(zip(c.sid.values,c.t.values)):
        if a in g: d=abs(g[a][0]-t); j=d.argmin(); o[i]=d[j]<.03; G[i]=g[a][1][j] if o[i] else np.nan
    return o,G
c['obs'],c['G']=match(c,k); b=np.arange(18.5,21.6,.25); r=c.groupby(pd.cut(c.V,b)).agg(n=('obs','size'),p=('obs','mean'),VG=('G',lambda x:(c.V[x.index]-x).median())); print(r.round(3).to_string()); P=c.groupby(pd.cut(c.V,np.arange(18.5,21.6,.1))).obs.mean().fillna(0); 
c['blat']=c.dec; print('south of -45:',c[(c.dec<-45)&c.V.between(18.8,20.2)].obs.agg(['size','mean']).tolist(),'north of -15:',c[(c.dec>-15)&c.V.between(18.8,20.2)].obs.agg(['size','mean']).tolist()); P.to_frame().assign(mid=[i.mid for i in P.index]).to_csv(D+'eff_curve.csv',index=False)
