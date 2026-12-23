"""Own astrometric orbits against the DR4 ones, and what ordinary white dwarfs injected on the same scans come out as"""
import sys; sys.path[:0]=["programs/dynamics","."]; import pandas as pd, numpy as np, gamsfit as G
r=pd.read_parquet("data/dynamics/light/gamsfit.parquet"); d=G.sample().set_index("source_id"); x=r[r.kind=="data"].set_index("source_id"); x["ec"]=d.e; x["Ac"]=d.A; x["Pc"]=d.P; x["bad"]=(x.j>.5)|(x.x2>1.5)
for g,lo,hi in (("ordinary",.5,.8),("heavy",.8,.95),("heavy",.95,1.2),("heavy",1.2,2.5)):
    y=x[(x.group==g)&x.m2.between(lo,hi)]; q=y[~y.bad]; print(g,lo,hi,len(y),"bad",y.bad.sum(),"| e mine",q.e.mean().round(3),"cat",q.ec.mean().round(3),"robust diff",(1.48*(q.e-q.ec).abs().median()).round(3),"|de|>.15:",((q.e-q.ec).abs()>.15).sum(),"A ratio med",(q.A/q.Ac).median().round(3),"scatter",(1.48*np.nanmedian(np.abs(q.A/q.Ac-(q.A/q.Ac).median()))).round(3),"jit",q.j.median())
i=r[r.kind=="inj"].copy(); i["mm"]=[G.O.m2dark(a,m) if np.isfinite(a) and a<5 else 99 for a,m in zip(i.A,i.M1)]; i["bad"]=(i.j>.5)|(i.x2>1.5)
for a,b in ((0,.3),(.3,.6),(.6,.85)): y=i[i.e0.between(a,b)&~i.bad]; print("inj e",a,b,len(y),"m>.8:",(y.mm>.8).sum(),"m>.95:",(y.mm>.95).sum(),"e out",y.e.mean().round(3),"in",y.e0.mean().round(3),"A/A0",(y.A/y.A0).median().round(3),(y.A/y.A0).std().round(3))
print(x[x.bad|((x.e-x.ec).abs()>.15)][["Pc","P","ec","e","Ac","A","j","x2","m2"]].round(2).to_string())
