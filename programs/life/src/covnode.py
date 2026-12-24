"""Export the shipped files of the search 4 node: lib/model.npz, stars.parquet, candidates.csv. Run after covall.sh."""
import numpy as np, pandas as pd, pickle, covspec as V, covcn as N, covgrav as G, linefind as L, rvsio as R
from covfit import X,fit
D="data/life/"; O="nodes/faint-nitrogen-stars-low-mass/"
a=pd.read_parquet(D+"cov_all.parquet"); c=pd.read_parquet(D+"covfinal.parquet"); mod=pickle.load(open(D+"cov_model_frozen.pkl","rb"))
Q=L.basis(40); Q=Q if Q.shape[0]==R.NB else Q.T
# CN index, as in covvet.py (reference: development stars of the frozen run)
dev=pd.read_parquet(D+"cov_dev.parquet"); A,ref=N.index(dev); v,cap=N.vector(); x=A@v/cap**2; od=(abs(dev.rs)<.15).values; sg=lambda y:1.48*np.median(abs(y-np.median(y))); ed=[25,30,40,55,80,130]; b=np.digitize(dev.sn,ed); S=np.array([sg(x[od&(b==i)]) for i in range(7)]); md=np.median(x[od])
# gravity projector, as in covgrav.py
c0,_=fit(a[a.half==0]); a["r0"]=a.mg-X(a)@c0; s=a[a.bp_rp.between(.82,1.2)].reset_index(drop=True); o=((abs(s.r0)<.12)&(abs(s.rs)<.12)).values; Y=s[V.C].values.astype(float); p=N.P(s); rg=np.linalg.lstsq(p[o],Y[o],rcond=None)[0]; B=Y-p@rg
e=(s.r0.between(-1.6,-1.1)&(s.sn>30)).values; g=(np.median(B[e],0)-np.median(B[o&(s.sn>30)],0))/(.4*s.r0[e].median()); q=np.digitize(s.sn,G.SNB)-1; PR=np.zeros((7,2,52)); MU=np.zeros((7,52)); s["dg"]=np.nan
for i in range(7):
    k=q==i; iC=np.linalg.inv(np.cov(B[k&o].T)+1e-6*np.eye(52)); M=np.c_[g,v]; PR[i]=np.linalg.inv(M.T@iC@M)@(M.T@iC); MU[i]=B[k&o].mean(0); s.loc[k,"dg"]=(B[k]-MU[i])@PR[i][0]
np.savez_compressed(O+"lib/model.npz",Q=Q.astype(np.float32),m=mod[0][0],s=mod[0][1],w=mod[1],cnref=ref,cnv=v/cap**2,cnmd=md,cnS=S,cned=ed,gref=rg,gP=PR,gmu=MU,gsn=np.array(G.SNB),dfx=np.load(D+"cov_dfx.npy"))
t=a[["source_id","half","rs","r0","sn","bp_rp","mh"]].merge(s[["source_id","dg"]],on="source_id",how="left"); t["half"]=t.half.astype(np.int8)
for k in("rs","r0","sn","bp_rp","mh","dg"): t[k]=t[k].astype(np.float32).round(3)
t.sort_values("source_id").to_parquet(O+"stars.parquet",compression="zstd",index=False)
W={}; fl=R.files(); fl["b"]=fl.key.str.split("/").str[-1].str[:-8].str.replace("RvsMeanSpectrum_",""); fl=fl.set_index("b"); G2=pd.read_csv(D+"grav2.csv"); want=set(c.source_id.tolist())|set(G2.id.tolist())   # which file and row group holds each candidate
import glob, os, sys, pyarrow.parquet as pq; sys.path.insert(0,R.ROOT+"/programs/allsky"); import remote as RR
for f in sorted(glob.glob(D+"out/star/*.parquet")):
    h=want.intersection(pq.read_table(f,columns=["source_id"])["source_id"].to_pylist())
    if h:
        r=fl.loc[os.path.basename(f)[:-8]]; F,P=RR.footer(RR.CDN+r.key,r["size"])
        for g in range(P.metadata.num_row_groups):
            for x0,x1 in RR.spans(P.metadata,["source_id"],[g]): F.add(x0,RR.rng(RR.CDN+r.key,x0,x1))
            for i in h.intersection(P.read_row_group(g,columns=["source_id"])["source_id"].to_pylist()): W[i]=(r.key,int(r["size"]),g)
c["key"]=[W[i][0] for i in c.source_id]; c["size"]=[W[i][1] for i in c.source_id]; c["rg"]=[W[i][2] for i in c.source_id]
import bulkget; RB=bulkget.Bulk("Gaia/gdr4/Spectroscopy/RvsEpochParametersSingle/"); RP={}                              # single-visit velocities of the CN-strong stars
for (f,g),ids in RB.plan(c.source_id[c.cnz>4].tolist()).items():
    for i in ids: RP.setdefault(i,[]).append(f"{RB.f.key[f]}:{RB.f['size'][f]}:{g}")
c["rvfile"]=[";".join(RP.get(i,[])) for i in c.source_id]
c[["source_id","ra","dec","half","phot_g_mean_mag","bp_rp","dist","mh","sn","rs","dJ","dH","dK","xw3","zw3","xw4","cnz","cnpct","anom","zhalf","vt","rv_nb_transits","rv_renormalised_gof","cls","key","size","rg","rvfile"]].sort_values("rs",ascending=False).round(6).to_csv(O+"candidates.csv",index=False); print(len(c),"candidates",len(t),"stars")

pd.read_csv(D+"covlimit.csv").to_csv(O+"limits.csv",index=False)
G2["key"]=[W[i][0] for i in G2.id]; G2["size"]=[W[i][1] for i in G2.id]; G2["rg"]=[W[i][2] for i in G2.id]; G2.rename(columns={"id":"source_id"}).to_csv(O+"earlier_list.csv",index=False); import shutil; shutil.copy(D+"grav2.npz",O+"lib/model2.npz"); print(len(G2),"stars of the earlier list")
