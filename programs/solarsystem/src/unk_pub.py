"""What DR4 publishes under the wrong names: row counts per solar system table and the filled columns of sso_source. unk_pub.py"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import pandas as pd; from gdr4.tap import tap; D='data/solarsystem/unk/'
w=pd.read_csv(D+'wrong_names.csv'); ids=[int(x) for x in w.source_id]
t=tap("select table_name,column_name from tap_schema.columns where table_name like 'gaiadr4.sso%'"); T={k:g.column_name.tolist() for k,g in t.groupby('table_name')}
for k,c in T.items(): print(k,len(c),'source_id' in c)
out=None
for k,c in T.items():
    if 'source_id' not in c: continue
    N=[]
    for i in range(0,len(ids),200):
        q=','.join(map(str,ids[i:i+200]))
        if k=='gaiadr4.sso_source': N.append(tap(f'select * from {k} where source_id in ({q})'))
        else: N.append(tap(f'select source_id,count(*) as n from {k} where source_id in ({q}) group by source_id'))
    d=pd.concat(N)
    if k=='gaiadr4.sso_source': out=d; d.to_parquet(D+'wrong_sso_source.parquet'); print(k,len(d)); n=d.notna().sum(); print(n[n>0].to_string())
    else: print(k,len(d),'sources',int(d.n.sum()) if len(d) else 0,'rows')
