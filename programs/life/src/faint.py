"""List of lone peaks of faint stars (S/N < 100) with the state of the single-visit test."""
import os, pandas as pd, rvsio as R, vet, epochline as X, gsget, sys
d=pd.read_parquet(R.D+"l1v.parquet"); q=vet.lone(d); q=q[(q.sgn>0)&(q.sn<100)].sort_values("S1",ascending=False); o=[]
for x in q.itertuples():
    p=f"{gsget.DIR}{x.source_id}.parquet"; r={}
    if os.path.exists(p) and len(pd.read_parquet(p,columns=["transit_id"])): r=X.test(x.source_id,x.wb) or {}
    o.append(dict(id=x.source_id,wl=x.wl,wb=x.wb,S0=x.S0,S1=x.S1,S3=x.S3,S4=x.S4,sn=x.sn,nccd=x.nccd,n=x.n,grvs=x.grvs,teff=x.teff,rv=x.rv,flag=x.flag,npk=x.npk,l=x.l1,w1=x.w1,chi=x.chi,qloc=x.qloc,**{k:r.get(k) for k in("nv","Z","half","Zm2","chi2","zmax","Znull")}))
o=pd.DataFrame(o); o.to_parquet(R.D+"faint.parquet"); pd.set_option("display.width",260); print(len(o)); print(o.head(60).round(2).to_string())
