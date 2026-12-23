import pandas as pd, numpy as np; from scipy.stats import norm
d=pd.read_parquet("data/lensing/long/pub/why.parquet"); d=d[d.th50.notna()]
d["sL"]=.5*np.log(d.th84/d.th16).clip(lower=.05)
def P(e,k=5,s=1.): return norm.sf((np.log(k*e/(s*d.th50)))/d.sL)
em=d[["e_n","e_v"]].max(axis=1); d["both"]=(d.th_n/d.e_n>5)&(d.th_v/d.e_v>5); d["nb"]=d.th_n/d.e_n>5; d["s25"]=(d.s>25); d["ok"]=d.s>1.5*d.own.fillna(0)
d["Pn"]=P(d.e_n); d["Pv"]=P(em); d["Pn8"]=P(d.e_n,5,.8)
d["dr"]=d.paczynski3_einstein_radius/d.paczynski3_einstein_radius_error>5
bins=[(0,16),(16,17),(17,18),(18,22)]
for lo,hi in bins+[(0,22)]:
    x=d[d.gm.between(lo,hi)]; print(lo,hi,len(x),"frozen %.1f | own err %.1f found %d (with null ok %d, s>25 %d) | err free blend %.1f found %d | theta x0.8 %.1f"%(x.P20.sum(),x.Pn.sum(),x.nb.sum(),(x.nb&x.ok).sum(),(x.nb&x.s25).sum(),x.Pv.sum(),x.both.sum(),x.Pn8.sum()))
# ratio th_n/th50 for events where error small vs forecast median
x=d[(d.e_n/d.th50<.2)]; r=x.th_n/x.th50; print(len(x),"events with e_n<0.2 th50: ratio median %.2f mean-log %.2f; expected spread"%(r.median(),np.exp(np.log(r.clip(lower=.05)).mean())),x.sL.median(), "Pn sum",x.Pn.sum(),"found",x.nb.sum())
print(x.groupby(pd.cut(x.th50,[0,.5,.8,1.2,3])).apply(lambda q: pd.Series(dict(n=len(q),fc=q.th50.median(),got=q.th_n.median(),v=q.th_v.median(),dr4=q.paczynski3_einstein_radius.median()))).round(2))
print(x[["gm","tE","u0","fs","piE","ref","th16","th50","th84","th_n","e_n","th_v","e_v","paczynski3_einstein_radius","paczynski3_einstein_radius_error","s","own"]].sort_values("gm").round(2).to_string())
