"""Prediction, then count: objects designated after January 2025 (several oppositions) that DR4 should hold among its unidentified sources."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,re; D='data/solarsystem/unk/'; rng=np.random.default_rng(1)
p=pd.read_csv(D+'eff_curve.csv'); n=pd.read_parquet(D+'eff_new.parquet').reset_index(drop=True); n['p']=np.interp(n.V,p.mid,p.obs,left=.72,right=0); n=n.sort_values(['name','t']); print('objects',n.name.nunique(),'expected detected transits',n.p.sum().round(1))
def runs(x,gap): return (x.t.diff().fillna(9)>gap).cumsum()
for gap in (.3,.6,1.2):
    n['run']=n.groupby('name',group_keys=False).apply(lambda x:runs(x,gap)); C=[]
    for _ in range(300): d=n[rng.random(len(n))<n.p]; z=d.groupby(['name','run']).size(); z=z[z>=2]; C.append((len(z),z.index.get_level_values(0).nunique(),(z>=3).sum()))
    C=np.array(C); print(f'gap {gap} d: expected groups of 2 or more {C[:,0].mean():.1f}, objects {C[:,1].mean():.1f} +- {C[:,1].std():.1f}, groups of 3 or more {C[:,2].mean():.1f}')
c=pd.read_csv(D+'census.csv').set_index('source_id'); a=pd.read_csv(D+'idA_type5.csv'); print(a.columns.tolist()); b=pd.read_csv(D+'idB_type5.csv')
l=pd.concat([a,b]); k='name'; h=l[k].astype(str).str.extract(r'(\d{4}) ([A-Z])'); l['new']=(h[0].astype(float)>=2025)&~((h[0]=='2025')&(h[1]=='A')); print('matched sources',len(l),'of new designations',l.new.sum()); f=l[l.new].drop_duplicates(k); S=set(n.name); print('new ones: objects',len(f),'among the several-opposition list',f[k].isin(S).sum()); print(f[k].tolist()); z=n[n.p>.1].groupby('name').agg(nt=('p','size'),ex=('p','sum'),V=('V','min')); z['found']=z.index.isin(set(l[k])); print(z.sort_values('ex').tail(25).round(2).to_string())
