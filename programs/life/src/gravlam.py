"""Does the published LAMOST gravity follow the size of small stars? Stars of the node (six sky patches) that LAMOST observed: gravity against faintness at equal LAMOST temperature and metal content.
And: how poor in metals would the CN stars have to be to look normal?"""
import io,glob,os,requests,numpy as np,pandas as pd
from scipy.spatial import cKDTree
H="nodes/faint-nitrogen-rich-dwarfs/"; S=pd.read_parquet(H+"stars.parquet"); C=pd.read_csv(H+"candidates.csv")
p=pd.concat([pd.read_parquet(f) for f in glob.glob(H+"raw/patch*.parquet")]).drop_duplicates("source_id"); p=p.merge(S[["source_id","rs","r0","dg"]],on="source_id"); p["MG"]=p.phot_g_mean_mag+5*np.log10(p.parallax/100); print("patch stars",len(p))
f="data/life/lamost_full.parquet"
if not os.path.exists(f):
    o=[]
    for a in range(-8,60,4):
        g=f"data/life/lam_{a}.parquet"
        if os.path.exists(g): o.append(pd.read_parquet(g)); continue
        t=requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",params={"-source":"V/156/dr7slrs","-out":"RAJ2000,DEJ2000,Teff,logg,[Fe/H],snrg","DEJ2000":f"{a}..{a+4}","Teff":"4300..6300","logg":">3.6","snrg":">40","-out.max":"300000"},timeout=900).text
        L=[l for l in t.splitlines() if l and not l.startswith("#")]
        if len(L)>4: o.append(pd.read_csv(io.StringIO("\n".join([L[0]]+L[3:])),sep="\t")); o[-1].to_parquet(g); print(a,len(o[-1]),flush=True)
    o=pd.concat(o); o.columns=["ra","de","teff","logg","feh","snl"]; o.to_parquet(f)
t=pd.read_parquet(f); uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]; tr=cKDTree(uv(t.ra,t.de))
def lam(d):
    dt=-4.; de=d.dec+d.pmdec*dt/3.6e6; ra=d.ra+d.pmra*dt/3.6e6/np.cos(np.radians(d.dec)); h,i=tr.query(uv(ra,de)); k=np.degrees(h)*3600<2.5; return d[k].reset_index(drop=True).join(t.iloc[i[k]].reset_index(drop=True)[["teff","logg","feh","snl"]])
j=lam(p); a=j[(j.r0.abs()<.1)&(j.rs.abs()<.1)]; print("LAMOST rows",len(t),"matched",len(j),"reference",len(a)); j.to_parquet("data/life/lam_match.parquet")
def rel(d):
    o=[]
    for x in d.itertuples():
        k=((a.teff-x.teff).abs()<60)&((a.feh-x.feh).abs()<.08)&(a.source_id!=x.source_id); o.append((x.logg-a.logg[k].median(),x.MG-a.MG[k].median()) if k.sum()>=10 else (np.nan,np.nan))
    return np.array(o).reshape(-1,2)
j[["dl","dM"]]=rel(j); g=j.groupby(pd.cut(j.dM,[-1.6,-1,-.6,-.3,-.1,.1,.2,.3,.45,1.2])); print(g.agg(n=("dl","size"),dM=("dM","median"),dl=("dl","median"),sd=("dl","std")).assign(expected=lambda x:.4*x.dM).round(3).to_string())
k=pd.read_parquet(H+"raw/cand.parquet").merge(C[["source_id","cls","cnz","rs"]],on="source_id"); q=lam(k); 
if len(q): q["MG"]=q.phot_g_mean_mag+5*np.log10(q.parallax/100); q[["dl","dM"]]=rel(q); print(q[["source_id","cls","cnz","rs","mh","teff","logg","feh","dl","dM"]].round(2).to_string())
n=k[(k.cnz>4)&(k.cls!="not grey")].copy(); n["MG"]=n.phot_g_mean_mag+5*np.log10(n.parallax/100)
for r in n.itertuples():
    z=p[((p.bp_rp-r.bp_rp).abs()<.03)&(p.r0.abs()<.35)]; b=[(m,z.MG[(z.mh-m).abs()<.07].median(),((z.mh-m).abs()<.07).sum()) for m in np.arange(-.6,.55,.1)]; b=[x for x in b if x[2]>=8]; print(r.source_id,round(r.bp_rp,2),"mh %.2f"%r.mh,"MG %.2f"%r.MG,"normal at own metal %.2f"%np.interp(r.mh,[x[0] for x in b],[x[1] for x in b]),"at %.1f: %.2f"%(b[0][0],b[0][1]))
