"""Side project B: which published-type fast-star candidates (fast.parquet, ub = passes the cuts of 2612.25759) have emission in the RVS spectrum? Uses the peak lists of the stream."""
import glob, os, numpy as np, pandas as pd, rvsio as R
CA=np.array([850.036,854.444,866.452])
d=pd.read_parquet("data/life/fast.parquet"); q=d[d.ub].copy(); ids=set(q.source_id)|set(d.source_id[abs(d.radial_velocity)>500]); o=[]; seen=[]
for f in sorted(glob.glob("data/life/out/peak/*.parquet")):
    p=pd.read_parquet(f,columns=["source_id","bin","wid","sgn","S1","S2","S3","S4","sn","chi","rv","nccd"]); o.append(p[p.source_id.isin(ids)])
    s=pd.read_parquet(f.replace("/peak/","/star/"),columns=["source_id","sn","chi","pS","pb","dS","db","flag"]); seen.append(s[s.source_id.isin(ids)])
p=pd.concat(o); s=pd.concat(seen).drop_duplicates("source_id"); p.to_parquet("data/life/fastpk.parquet"); q=q.merge(s,on="source_id"); print("unbound",d.ub.sum(),"with spectrum so far",len(q))
def tri(g,sg):
    """best sum of the triplet at free velocity (frame of the listed velocity)"""
    w=846+.025*g.bin.values; S=np.abs(g[["S1","S2","S3","S4"]].values).max(1); b=(0,0,0)
    for x in w:
        for c in CA:
            z=x/c; m=[(S[np.abs(w-C*z)<.15].max() if (np.abs(w-C*z)<.15).any() else 0) for C in CA]; v=sum(m)/np.sqrt(3); n=sum(a>0 for a in m)
            if n>=2 and v>b[0]: b=(v,n,(z-1)*R.CC)
    return b
E_=p[p.sgn>0].groupby("source_id").apply(lambda g: tri(g,1),include_groups=False); A_=p[p.sgn<0].groupby("source_id").apply(lambda g: tri(g,-1),include_groups=False)
q["em"]=q.source_id.map(E_.str[0]).fillna(0); q["emv"]=q.source_id.map(E_.str[2]); q["emn"]=q.source_id.map(E_.str[1]); q["ab"]=q.source_id.map(A_.str[0]).fillna(0)
print("emission triplet >6:",(q.em>6).sum(),">8:",(q.em>8).sum()," absorption >6 (null)",(q.ab>6).sum()); q["vtrue"]=q.emv+q.radial_velocity
print(q[q.em>6].sort_values("em",ascending=False)[["source_id","ra","dec","phot_g_mean_mag","bp_rp","radial_velocity","emv","vtrue","em","emn","ab","sn_y" if "sn_y" in q else "sn","rv_single_outlier_probability","phot_variable_best_class","plxc"]].to_string(float_format="%.4g"))
q.to_parquet("data/life/fastem.parquet")
