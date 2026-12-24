"""Two lists. Ground: objects designated after January 2025 (several oppositions or more than days of arc). Gaia: type 5 tracks. For every ground object the chance that DR4 holds at least two detected transits within 0.6 d (a group), then what was found, by H and declination."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd; D='data/solarsystem/unk/'; n=pd.read_csv(D+'eff_new_match.csv'); m=pd.read_parquet(D+'mpcorb.parquet').drop_duplicates('name').set_index('name'); rng=np.random.default_rng(2)
n=n.sort_values(['name','t']); n['run']=(n.groupby('name').t.diff().fillna(9)>.6).groupby(n.name).cumsum(); P=np.zeros((2000,n.name.nunique())); nm=n.name.unique(); ix=pd.Series(range(len(nm)),nm); j=n.name.map(ix).values; rk=n.groupby(['name','run'],sort=False).ngroup().values; own=pd.Series(j).groupby(rk).first().values
for h in range(2000): d=rng.random(len(n))<n.p.values; c=np.bincount(rk[d],minlength=len(own)); P[h][own[c>=2]]=1
o=pd.DataFrame(dict(p2=P.mean(0),ex=n.groupby('name',sort=False).p.sum().reindex(nm).values,dec=n.groupby('name').dec.median().reindex(nm).values),index=nm); f=n[n.kind=='unidentified'].groupby(['name','run']).size(); o['found']=o.index.isin(f[f>=2].index.get_level_values(0)); o['single']=o.index.isin(f.index.get_level_values(0))&~o.found
o=o.join(m[['H','a','e','i','nopp']]); o['q']=o.a*(1-o.e); o['src']=[','.join(str(int(x)) for x in sorted(set(n.src[(n.name==k)&(n.kind=='unidentified')].dropna()))) for k in o.index]
print(o[o.found|o.single].round(2).to_string()); print('sum p2',o.p2.sum(),'found',o.found.sum(),'single',o.single.sum())
for v,b in (('H',[14,16,17,17.5,18,18.5,19,21]),('dec',[-90,-60,-30,0,90]),('i',[0,10,20,30,90]),('p2',[0,.1,.5,.9,1.01])): g=o.groupby(pd.cut(o[v],b)); print(g.agg(n=('p2','size'),exp=('p2','sum'),found=('found','sum'),single=('single','sum')).round(2).to_string())
o.to_csv(D+'reach_new.csv')
