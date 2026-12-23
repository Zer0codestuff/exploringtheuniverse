"""Collect peaks that pass the frozen L1 rule (and the mirrored dips) from all finished files."""
import glob, sys, numpy as np, pandas as pd, rvsio as R
dev=set(R.files().query("dev").key.str.split("/").str[-1].str[:-8].str.replace("RvsMeanSpectrum_",""))
def run():
    out=[]; n=0; ns=0
    for f in sorted(glob.glob(R.D+"out/peak/*.parquet")):
        d=pd.read_parquet(f); b=f.split("/")[-1][:-8]; n+=1
        s=d.sgn.values
        k=(s*d.S1>=7)&(s*d.S1>s*d.S0)&(s*d.S1>s*d.S3)&(d.nccd>=12)&((d.flag&1)==0)
        d=d[k].copy(); d["file"]=b; d["dev"]=b in dev; out.append(d)
    d=pd.concat(out,ignore_index=True); d["wl"]=846+.025*d.bin; d["wb"]=d.wl*(1+d.rv/R.CC)
    d.to_parquet(R.D+"l1.parquet"); print(n,"files; L1 peaks",(d.sgn>0).sum(),"dips",(d.sgn<0).sum())
    return d
if __name__=="__main__":
    d=run()
    for s in (1,-1):
        q=d[d.sgn==s]; print(s,"by S/N of star:",pd.cut(q.sn,[-1e9,0,1,3,10,30,100,1e9]).value_counts(sort=False).tolist())
        h=np.bincount(q.bin,minlength=961); j=np.argsort(-np.convolve(h,np.ones(5),"same"))[:400]; use=[]
        for i in j:
            if all(abs(i-u)>6 for u in use): use.append(i)
            if len(use)>=25: break
        c=np.convolve(h,np.ones(5),"same"); print([(round(846+.025*u,2),int(c[u])) for u in use])
