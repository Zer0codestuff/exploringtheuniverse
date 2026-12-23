import numpy as np,pandas as pd; D='data/solarsystem/unk/'
d=pd.read_parquet(D+'mpcorb.parquet'); c=pd.read_parquet(D+'cand_control.parquet'); s=pd.read_parquet(D+'src.parquet').drop_duplicates('source_id').set_index('source_id'); t=pd.read_parquet(D+'targets_control.parquet').set_index('tid'); dg='0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'
def num(x):
    if x.isdigit(): return int(x)
    if len(x)==5 and x[0]=='~': return 620000+sum(dg.index(q)*62**(3-i) for i,q in enumerate(x[1:]))
    if len(x)==5 and x[1:].isdigit(): return dg.index(x[0])*10000+int(x[1:])
    return 0
d['num']=[num(x) for x in d.des]; c['num']=d.num.values[c.j]; c['sid']=-((-c.tid+5)//10); c['true']=s.number_mp.reindex(c.sid).values==c.num; c['sep']=np.hypot(c.dra,c.dde); c['g']=t.g.reindex(c.tid).values
x=c[c.true]; print('targets',len(t),'true object found',x.tid.nunique(),'separation arcsec median %.2f 90%% %.2f 99%% %.2f max %.1f'%(x.sep.median(),*x.sep.quantile([.9,.99]),x.sep.max()),'V-G median %.2f range %.2f %.2f'%((x.V-x.g).median(),*(x.V-x.g).quantile([.02,.98]))); m=set(t.index)-set(x.tid); print('missed',[(k,int(s.number_mp[-((-k+5)//10)])) for k in m][:10])
f=c[~c.true]; f=f[f.V<23]; print('wrong objects brighter than V 23 per target within 1000 arcsec %.2f, within 60: %.4f, within 10: %.5f'%(len(f[f.sep<1000])/len(t),(f.sep<60).sum()/len(t),(f.sep<10).sum()/len(t)))
