"""Search 1, stars with S/N > 10 and a valid velocity: is a lone narrow line also present in the most similar stars? A laser is not; a natural feature or a template error is.
Added after the freeze as a description of survivors: it never removes a line from the counts of rule L1, it adds a class.
For every remaining peak or dip: 40 nearest stars in the space of the 52 coefficients (scaled), S/N > 10; ratio = median residual of the neighbours at that bin (+-1) / residual of the star.
Null: the same number at 200 random bins of the same star."""
import glob, os, numpy as np, pandas as pd, rvsio as R, linefind as L
def bank(snmin=10):
    Q=L.basis(40); I,C,F,N,K=[],[],[],[],[]
    for f in sorted(glob.glob(R.D+"out/spec/*.npz")):
        z=np.load(f); m=np.nanmedian(z["f"],1)/np.nanmedian(z["e"],1); k=m>snmin*.9
        if not k.any(): continue
        f_,e,n=z["f"][k],z["e"][k],z["n"][k]; r,w,ok,mod,c,sn,err=L.residual(f_,e,n,n.max(1).astype(np.int16),Q); g=sn>snmin; I.append(z["id"][k][g]); C.append(c[g]); F.append(r[g].astype(np.float16)); N.append(sn[g])
    return map(np.concatenate,(I,C,F,N))
def run():
    d=pd.read_parquet(R.D+"l1c.parquet"); q=d[(d["cls"]=="left")&(d.sn>10)&((d.flag&4)==0)].copy(); I,C,F,N=bank(); print("bank",len(I),flush=True); pos={int(i):k for k,i in enumerate(I)}
    s=1.48*np.median(abs(C-np.median(C,0)),0)+1e-6; Z=C/s; rng=np.random.default_rng(0); o=[]
    for x in q.itertuples():
        k=pos.get(int(x.source_id))
        if k is None: o.append((np.nan,)*4); continue
        dd=((Z-Z[k])**2).sum(1)+20*np.log(N/N[k])**2; dd[k]=1e9; nn=np.argpartition(dd,40)[:40]; a=F[nn].astype(np.float32); m=np.median(a,0); own=F[k].astype(np.float32); j=x.bin
        i0=max(0,j-1); v=own[i0:j+2].mean(); u=m[i0:j+2].mean(); same=(np.sign(a[:,i0:j+2].mean(1))==np.sign(v)).mean(); b=rng.integers(5,955,200); null=np.std([m[t-1:t+2].mean() for t in b]); o.append((u/v,same,u/null*np.sign(v),np.sqrt(dd[nn].mean())))
    q[["ratio","same","zn","dist"]]=np.array(o); q["twin"]=(q.same>=.8)&(q.zn>2); q.to_parquet(R.D+"twins.parquet"); pd.set_option("display.width",250)
    for sg in(1,-1): g=q[q.sgn==sg]; print(sg,len(g),"in twins",g.twin.sum()); print(g[~g.twin].sort_values("S1",key=abs,ascending=False)[["source_id","wl","S0","S1","S3","sn","teff","rv","chi","ratio","same","zn","dist"]].head(60 if sg>0 else 15).round(2).to_string())
if __name__=="__main__": run()
