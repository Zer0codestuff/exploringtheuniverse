"""Search 7: rates of unresolved lines inside Earth's transit zone against strips of the same width at other ecliptic latitudes (rules frozen in LOG.md)."""
import glob,sys,numpy as np,pandas as pd,healpy as hp
from scipy.stats import norm
sys.path.insert(0,"programs/life/src"); import natural as N
E=np.radians(23.4392911); H=.264; Wl=np.array(sorted(set(N.W))); D="data/life/"
def lat(i):
    x,y,z=hp.pix2vec(4096,np.asarray(i)>>35,nest=True); return np.degrees(np.arcsin(z*np.cos(E)-y*np.sin(E)))
def masked(b,rv=0.):
    w=846+.025*np.asarray(b,float); far=lambda x:np.abs(x[:,None]-Wl[None]).min(1)>.12; v=np.nan_to_num(np.asarray(rv,float))*np.ones(len(w)); return far(w)&far(w*(1+v/299792.458))&far(w/(1+v/299792.458))
C=np.arange(.8,9.81,.6)[:16]; ZN=[0.]+[s*c for c in C for s in(1,-1)]+[.43,-.43]                       # last two: just outside
def strip(b): o=np.full(len(b),-1); 
def count(b,w=None):
    return np.array([(np.abs(b-z)<H).sum() if w is None else w[np.abs(b-z)<H].sum() for z in ZN],float)
def main():
    K={k:np.zeros(len(ZN)) for k in("noise","line2","dip2","visits","line3","dip3","stars3","star3","stardip3")}; hit=[]
    for f in sorted(glob.glob(D+"out/peak/*.parquet")):
        p=pd.read_parquet(f,columns=["source_id","bin","sgn","S0","S1","S2","S3","S4","sn","rv","grvs","nccd"]); b=lat(p.source_id.values); k=np.abs(b)<10.2; p,b=p[k],b[k]
        if not len(p): continue
        S=p[["S0","S1","S2","S3","S4"]].abs(); m=S.max(axis=1).values; K["noise"]+=count(b[(m>4.5)&(m<5.5)]); q=(m>=6.5)&(S[["S0","S1"]].max(axis=1).values>=m); q[q]=masked(p.bin.values[q],p.rv.values[q]); s=p.sgn.values>0; K["line2"]+=count(b[q&s]); K["dip2"]+=count(b[q&~s])
        z=q&s&(np.abs(b)<H); hit.append(p[z].assign(beta=b[z]))
    hit=pd.concat(hit); hit.to_parquet(D+"etz_hits.parquet"); nf=0; h3=[]
    old=set(open(D+"etz_files1.txt").read().split()) if len(sys.argv)>1 else set()
    for f in sorted(glob.glob(D+"epout/star/*.parquet")):
        if f in old: continue
        s=pd.read_parquet(f,columns=["source_id","nv"]); b=lat(s.source_id.values); 
        if (np.abs(b)<10.2).any(): K["visits"]+=count(b,s.nv.values); K["stars3"]+=count(b)
        else: continue
        p=pd.read_parquet(f.replace("/star/","/peak/")); 
        if not len(p): continue
        b=lat(p.source_id.values); q=(np.abs(p.S3.values)>=6)&~p.cont.values&(np.abs(p.S3.values)>=np.abs(p.S1.values))&(np.abs(p.S3.values)>=np.abs(p.S8.values)); q[q]=masked(p.bin.values[q]); s=p.S3.values>0; K["line3"]+=count(b[q&s]); K["dip3"]+=count(b[q&~s]); u=pd.Series(b[q&s],index=p.source_id.values[q&s]); K["star3"]+=count(u[~u.index.duplicated()].values); u=pd.Series(b[q&~s],index=p.source_id.values[q&~s]); K["stardip3"]+=count(u[~u.index.duplicated()].values); nf+=1; z=q&s&(np.abs(b)<H); h3.append(p[z])
    pd.concat(h3).to_parquet(D+"etz_hits3.parquet"); l=pd.read_csv("nodes/laser-lines-250-million-stars/lines.csv.gz"); print(l.cls.value_counts().to_string()); sv=pd.read_csv("nodes/laser-lines-250-million-stars/survivors.csv"); print(sv.columns.tolist()); K["line1"]=count(lat(sv.source_id.values)); K["dip1"]=count(lat(l.source_id.values[l.sgn<0])); K["bright_all"]=count(lat(l.source_id.values[l.sgn>0]))
    t=pd.DataFrame(K); t.insert(0,"beta",ZN); t.to_csv(D+"etz_counts.csv",index=False); print(t.astype(float).round(2).to_string()); F=np.arange(1,33); x=np.abs(t.beta.values)
    for a,n in(("line1","noise"),("bright_all","noise"),("line2","noise"),("dip2","noise"),("line3","visits"),("dip3","visits"),("star3","visits"),("stardip3","visits"),("noise","noise")):
        if a==n: continue
        r=t[a]/t[n]; w=np.sqrt(t[n]); c=np.polyfit(x[F],r[F],1,w=w[F]); ex=np.polyval(c,x)*t[n]; chi=((t[a]-ex)**2/ex)[F].sum()/30; z=(t[a]-ex)/np.sqrt(ex*max(chi,1)); print(f"{a:11s} zone {t[a][0]:.0f} expected {ex[0]:.1f} z {z[0]:+.2f}  just outside {t[a][33:].sum():.0f} expected {ex[33:].sum():.1f}  scatter of the false zones chi2/dof {chi:.2f}  largest false zone {np.abs(z[F]).max():.1f}")
main()
