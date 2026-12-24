"""Search 4, final tables: classes of all stars with rs > 0.40, limits, figure and data of the node. Run after covrun.py all and covvet.py all."""
import numpy as np, pandas as pd, covspec as V, covrun as C, sys
from scipy.stats import chi2
D="data/life/"; 
def classes(v):
    v=v.copy(); v["ir"]=v[["dJ","dH","dK"]].mean(axis=1); c=np.full(len(v),"unexplained",object)
    chem=(v.cnpct>.997)|(v.anom>.997); c[chem]="odd chemistry"; c[(v.cnpct>.997)]="nitrogen-rich (CN)"; c[(v.rs-v.ir).abs()>=.25]="not grey"; v["cls"]=c; return v
def limit(v,s):
    n=C.neff(s,F=(.3,.4,.5,.6,.7,.8,.9,.95)); o=[]
    for r in n.itertuples():
        a=(v.rs>max(C.THR,r.dm-.15)); g=a&(v.cls!="not grey"); u=a&(v.cls=="unexplained"); k=int(u.sum()); kg=int(g.sum()); up=lambda k: chi2.ppf(.95,2*k+2)/2
        o.append(dict(f=r.f,dm=r.dm,stars=r.N,grey=kg,unexplained=k,limit_share=up(k)/max(r.N,1),limit_any=up(kg)/max(r.N,1)))
    return pd.DataFrame(o)
if __name__=="__main__":
    v=pd.read_parquet(D+"covvet_all.parquet"); s=pd.read_parquet(D+"cov_all.parquet"); v["half"]=v.half.map({0:"dev",1:"held"})
    v=classes(v); print("stars",len(s),"candidates",len(v)); print(pd.crosstab(v.cls,v.half)); L=limit(v,s); print(L.to_string(float_format="%.3g"))
    b=np.arange(.4,1.01,.1); print(pd.crosstab(v.cls,pd.cut(v.rs,b)))
    print(v[v.cls!="not grey"].sort_values("rs",ascending=False)[["source_id","rs","ir","cls","cnz","cnpct","anom","zw3","xw4","zhalf","vt","dist","phot_g_mean_mag","bp_rp","teff","mh","sn"]].to_string(float_format="%.3g"))
    v.to_parquet(D+"covfinal.parquet"); L.to_csv(D+"covlimit.csv",index=False)
