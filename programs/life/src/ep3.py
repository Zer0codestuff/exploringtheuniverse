"""Search 3, evaluation with the frozen rule: >= 3 visits of a star with S3 >= 6 at the same wavelength (within 1 bin, Sun frame), on >= 2 days, S3 the largest width in most, away from listed lines, star not dominated by listed lines, not contaminated. Null: dips."""
import glob,sys,numpy as np,pandas as pd
sys.path.insert(0,"programs/life/src"); import natural as N
W=np.array(sorted(set(N.W))); D="data/life/"; far=lambda b:np.abs(846+.025*np.asarray(b,float)[:,None]-W[None]).min(1)>.12; o=[]; pairs=[]; nst=nvi=0
F=sorted(glob.glob(D+"epout/peak/*.parquet"))
for f in F:
    s=pd.read_parquet(f.replace("/peak/","/star/"),columns=["nv"]); nst+=len(s); nvi+=int(s.nv.sum()); p=pd.read_parquet(f); p=p[~p.cont&(p.S3.abs()>=6)]
    if not len(p): continue
    p["far"]=far(p.bin.values); p["sg"]=np.sign(p.S3); fr=1-p.groupby("source_id").far.mean(); q=p[p.far&(p.source_id.map(fr)<.3)]; n=q.groupby(["source_id","sg"]).size(); n=n[n>=2]
    for (i,sg),_ in n.items():
        g=q[(q.source_id==i)&(q.sg==sg)].sort_values("bin"); b=g.bin.values; best=None
        for x in np.unique(b):
            h=g[np.abs(g.bin-x)<=1].drop_duplicates("transit_id"); 
            if len(h)>=2 and (best is None or len(h)>len(best[1])): best=(x,h)
        if best is None: continue
        x,h=best; days=len(np.unique(np.floor(h.t/1.0))); wide=((h.S3.abs()>=h.S1.abs())&(h.S3.abs()>=h.S8.abs())).mean(); (o if len(h)>=3 and days>=2 and wide>.5 else pairs).append((i,sg,x,846+.025*x,len(h),days,wide,h.S3.abs().median(),h.m.median(),h.r.abs().median(),len(p[p.source_id==i]),f[-19:-8]))
c="source_id sign bin wl visits days widest3 S3 template r allpeaks file".split(); o=pd.DataFrame(o,columns=c); a=pd.DataFrame(pairs,columns=c); print("files",len(F),"stars",nst,"visits",nvi); print("candidates: lines",(o.sign>0).sum(),"dips",(o.sign<0).sum()," weaker groups: lines",(a.sign>0).sum(),"dips",(a.sign<0).sum())
o.to_csv(D+"ep3_cand.csv",index=False); a.to_csv(D+"ep3_pairs.csv",index=False); print(o.sort_values(["sign","visits"],ascending=False).to_string(max_rows=90)); print(o.bin.value_counts().head(12))
