"""Search 7: event lists for channel 1 (unresolved lines and dips, S >= 6.5, in combined spectra) within 12.5 degrees of the ecliptic. No latitude is printed. Output data/life/etz_ev1.parquet."""
import glob,sys,numpy as np,pandas as pd,healpy as hp
sys.path.insert(0,"programs/life/src"); import natural as N
E=np.radians(23.4392911); Wl=np.array(sorted(set(N.W))); D="data/life/"
def lat(i):
    x,y,z=hp.pix2vec(4096,np.asarray(i)>>35,nest=True); return np.degrees(np.arcsin(z*np.cos(E)-y*np.sin(E)))
def masked(b,rv):
    w=846+.025*np.asarray(b,float); far=lambda x:np.abs(x[:,None]-Wl[None]).min(1)>.12; v=np.nan_to_num(np.asarray(rv,float)); return far(w)&far(w*(1+v/299792.458))&far(w/(1+v/299792.458))
o=[]
for f in sorted(glob.glob(D+"out/peak/*.parquet")):
    p=pd.read_parquet(f,columns=["source_id","bin","sgn","S0","S1","S2","S3","S4","rv"]); p=p[p[["S0","S1"]].abs().max(axis=1)>=6.5]; p=p[np.abs(lat(p.source_id.values))<12.7]
    S=p[["S0","S1","S2","S3","S4"]].abs(); p=p[S[["S0","S1"]].max(axis=1)>=S.max(axis=1)]
    if len(p): o.append(p[masked(p.bin.values,p.rv.values)])
o=pd.concat(o,ignore_index=True); o.to_parquet(D+"etz_ev1.parquet"); print(len(o),"events",(o.sgn>0).sum(),"bright")
