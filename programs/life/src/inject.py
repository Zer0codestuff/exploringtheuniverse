"""Injection and recovery on development files: a Gaussian line of the instrument width (FWHM 3 bins, plus 4 and 5 for velocity smearing) with a
given expected S is added to flux before the template fit. The expected S uses the true error array."""
import os, sys, numpy as np, pandas as pd, rvsio as R, linefind as L
fl=R.files(); fl=fl[fl.dev]; fl["b"]=fl.key.str.split("/").str[-1]; fl=fl[[os.path.exists(R.D+"raw/"+b) for b in fl.b]]
Q=L.basis(40); rng=np.random.default_rng(5); out=[]
for x in fl.itertuples():
    for m,f,e,n in R.groups(R.get(x.key,x.size)):
        ns=len(f); s0=rng.choice([5,6,7,8,9,10,12,15,20,30,50,100],ns); fw=rng.choice([3.,3.,4.,5.],ns); c=rng.uniform(20,940,ns); g=np.arange(R.NB)
        G=np.exp(-.5*((g-c[:,None])/(fw[:,None]/2.3548))**2).astype(np.float32)
        with np.errstate(all="ignore"): den=np.sqrt(np.nansum(G*G/e**2,1)); a=s0/den
        ok0=np.isfinite(a)&(den>0); a=np.where(ok0,a,0).astype(np.float32)
        r,w,ok,mod,cf,sn,err=L.residual(f+a[:,None]*G,e,n,m.combined_ccds.values,Q); S,mad=L.stat(r,w)
        j=np.clip(np.rint(c).astype(int),2,958); i=np.arange(ns)
        J=j[:,None]+np.arange(-2,3); s3=S[1][i[:,None],J]; b=s3.argmax(1); jj=J[i,b]
        out.append(pd.DataFrame(dict(s0=s0,fw=fw,c=c,S1=S[0][i,jj],S3=S[1][i,jj],S5=S[2][i,jj],S8=S[3][i,jj],S14=S[4][i,jj],sn=sn,nccd=m.combined_ccds.values,a=a/np.maximum(np.nanmedian(f,1),1e-3)))[ok0])
d=pd.concat(out); d.to_parquet(R.D+"dev/inject.parquet")
d["sel"]=(d.S3>=7)&(d.S3>d.S1)&(d.S3>d.S8)
for fw in (3,4,5):
    q=d[d.fw==fw]; print(fw,q.groupby("s0").agg(S3=("S3","median"),r7=("S3",lambda v:(v>=7).mean()),sel=("sel","mean")).round(3).T.to_string())
q=d[(d.fw==3)&(d.s0>=12)]
print(q.groupby(pd.cut(q.sn,[-1e9,0,.5,1,3,10,30,100,1e9])).sel.agg(["mean","size"]).round(3).T.to_string()); print(q.groupby(pd.cut(q.nccd,[0,6,12,20,40,80,400])).sel.agg(["mean","size"]).round(3).T.to_string())
print(q.groupby(pd.cut(q.c,[0,40,80,130,190,310,370,780,850,920,961])).sel.agg(["mean","size"]).round(3).T.to_string())
