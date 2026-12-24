"""Search 1, final counts. Every L1 peak and dip goes into the first class that fits; one line per class for bright and dark."""
import numpy as np, pandas as pd, rvsio as R, natural as N
def classes(d):
    d=d.copy(); d["tri"]=d.groupby(["source_id","sgn"]).ztri.transform("max"); c=np.full(len(d),"left",object)
    w=lambda col,L,t: (np.abs(d[col].values[:,None]-np.asarray(L)[None])<t).any(1)
    inv=((d.flag&4)>0).values
    pile=pd.Series(0,index=d.index); g=d[d.good&(d.tri<5)]
    # pile-up: stars per 3-bin window in the frame of the star against the mean density (same sign)
    for sg in(1,-1):
        for lo,hi in((0,5500),(5500,8000),(8000,1e5)):
            k=(d.sgn==sg)&d.teff.between(lo,hi-1); h=np.bincount(g[(g.sgn==sg)&g.teff.between(lo,hi-1)].drop_duplicates(["source_id","bin"]).bin,minlength=R.NB+6); s=np.convolve(h,np.ones(3),"same"); m=max(np.median(s),s.mean()); pile[k]=s[d.bin[k].values]*(s[d.bin[k].values]>max(5,5*m))
    d["pile"]=pile
    emi=((d.teff==0)&((d.flag&16)==0)&((d.flag&4)>0)).values                                       # spectra that DPAC combined without a velocity (emission-line stars)
    for nm,k in (("no velocity: emission-line star",emi),("piles up with other stars",(pile>0).values),("extended natural list",(d.w1.abs()<.08).values|(inv&(d.w2.abs()<.08).values)),("frozen natural list",w("wl",N.FROZEN,.0755)),("calcium triplet at another velocity",(d.tri>=5).values),("edge of the spectrum",~d.wl.between(846.5,869.7).values),("broken error array",~d.good.values)): c[k]=nm
    d["cls"]=c; return d
if __name__=="__main__":
    d=classes(pd.read_parquet(R.D+"l1v.parquet")); d.to_parquet(R.D+"l1c.parquet"); print("files",d.file.nunique())
    t=d.groupby(["cls","sgn"]).agg(lines=("bin","size"),stars=("source_id","nunique")).unstack(); print(t)
    q=d[(d.cls=="left")]; print(pd.crosstab([q.sgn,pd.cut(q.sn,[0,3,10,30,100,1e4])],pd.cut(q.nccd,[0,20,40,80,1000])))
    pd.set_option("display.width",250); print(q[q.sgn>0].sort_values("S1",ascending=False)[["source_id","wl","wb","S0","S1","S3","sn","nccd","grvs","teff","rv","flag","chi","l1","w1"]].head(70).round(2).to_string())
