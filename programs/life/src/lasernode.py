"""Export of the laser node: lib/basis.npz, files.csv.gz, lines.csv.gz (all L1 lines with class), survivors.csv (bright lines left after the classes, with the reason why each is not a candidate), limits.csv.
Reasons that need an eye are in programs/life/survivors_by_eye.csv (source_id, bin, why)."""
import glob, os, sys, numpy as np, pandas as pd, pyarrow.parquet as pq, rvsio as R, linefind as L
sys.path.insert(0,R.ROOT+"/programs/allsky"); import remote as RR
O="nodes/laser-lines-250-million-stars/"; K=["source_id","bin","sgn"]
c=pd.read_parquet(R.D+"l1c.parquet"); t=pd.read_parquet(R.D+"twins.parquet"); l=pd.read_parquet(R.D+"l3.parquet"); l["bin"]=((l.wl-846)/.025).round().astype(int)
c=c.merge(t[K+["same","zn","twin"]],on=K,how="left").merge(l[K+["half","Zm2","chi2","nv","L3"]],on=K,how="left"); q=c["cls"]=="left"; c["twin"]=c.twin.fillna(False).astype(bool)
c["visit"]=c.L3.map({True:"pass",False:"fail"}).fillna("none"); c.loc[q&(c.visit=="fail"),"cls"]="not confirmed by the single visits"; q=c["cls"]=="left"; c.loc[q&c.twin,"cls"]="also in the most similar stars"; q=c["cls"]=="left"; c.loc[q&(c.visit=="none"),"cls"]="no single visits public"
print(c.groupby(["cls","sgn"]).bin.size().unstack(fill_value=0).to_string())
fl=R.files(); fl["file"]=fl.key.str.split("/").str[-1].str[:-8].str.replace("RvsMeanSpectrum_",""); n={os.path.basename(f)[:-8]:pq.read_metadata(f).num_rows for f in glob.glob(R.D+"out/star/*.parquet")}; fl["spectra"]=fl.file.map(n); print("files",len(fl),"without result",fl.spectra.isna().sum(),"spectra",fl.spectra.sum())
fl[["file","key","size","spectra"]].to_csv(O+"files.csv.gz",index=False)
u=c[["file","source_id","bin","sgn","S0","S1","S3","nccd","sn","grvs","teff","rv","flag","cls"]].copy()
for a,b in(("S0",3),("S1",3),("S3",3),("sn",2),("grvs",2),("rv",1)): u[a]=u[a].astype(float).round(b)
u.to_csv(O+"lines.csv.gz",index=False); np.savez_compressed(O+"lib/basis.npz",Q=L.basis(40))
s=c[(c.sgn>0)&c["cls"].isin(["left","no single visits public"])].copy(); p="programs/life/survivors_by_eye.csv"; e=pd.read_csv(p) if os.path.exists(p) else pd.DataFrame(dict(source_id=[],bin=[],why=[])); s=s.merge(e,on=["source_id","bin"],how="left")
s=s[(s["cls"]=="left")|s.why.notna()|(s.S1>=8)]; print("survivors",len(s),"without reason",s.why.isna().sum())
W={}; f2=fl.set_index("file")
for f,g in s.groupby("file"):
    r=f2.loc[f]; h=set(g.source_id); F,P=RR.footer(RR.CDN+r.key,r["size"])
    for k in range(P.metadata.num_row_groups):
        for a,b in RR.spans(P.metadata,["source_id"],[k]): F.add(a,RR.rng(RR.CDN+r.key,a,b))
        for i in h.intersection(P.read_row_group(k,columns=["source_id"])["source_id"].to_pylist()): W[i]=(r.key,int(r["size"]),k)
for j,a in enumerate(("key","size","rg")): s[a]=[W[i][j] for i in s.source_id]
s[["source_id","bin","wl","wb","S0","S1","S3","sn","nccd","grvs","teff","rv","flag","nv","half","Zm2","visit","why","key","size","rg"]].sort_values("S1",ascending=False).round(3).to_csv(O+"survivors.csv",index=False)
w=pd.read_parquet(R.D+"power.parquet"); w=w[np.isfinite(w.Pw)]; o=[]
for a,b in((0,25),(25,50),(50,100),(100,200),(200,500),(500,1000)):
    k=w[(w.d>=a)&(w.d<b)]; x=k.Pw/1e3; o.append((a,b,len(k),*np.percentile(x,[10,50,90]).round(1),int((x<100).sum()),int((x<1000).sum()),int((x<1e4).sum())))
o=pd.DataFrame(o,columns="d0 d1 stars kW10 kW50 kW90 below_100kW below_1MW below_10MW".split()); o.to_csv(O+"limits.csv",index=False); print(o.to_string())
