"""Search 7, channel 3: single-visit flashes (and fades as null) in the light curves of all stars with G < 16.1 within 12.5 degrees of the ecliptic. Rule frozen in LOG.md. Output data/life/etzflash.parquet: one row per star with a light curve: number of visits, of visits that have a partner within 0.3 days, flashes, fades."""
import sys,os; import numpy as np,pandas as pd,healpy as hp,pyarrow.parquet as pq
from numba import njit
from multiprocessing import Pool
A="data/allsky/"; E=np.radians(23.4392911); x,y,z=hp.pix2vec(64,np.arange(12*64*64),nest=True); NEAR=np.abs(np.degrees(np.arcsin(z*np.cos(E)-y*np.sin(E))))<12.5; CS=np.r_[0,np.cumsum(NEAR)]
@njit(cache=True)
def go(o,t,m,near):
    R=np.zeros((len(o)-1,6),np.float64)
    for i in range(len(o)-1):
        if not near[i]: continue
        a=t[o[i]:o[i+1]]; v=m[o[i]:o[i+1]]; k=v<65535; a=a[k].astype(np.float64)*100/86400; v=v[k].astype(np.float64)/4000; n=len(v)
        if n<20: continue
        q=np.argsort(a); a=a[q]; v=v[q]; md=np.median(v); s=max(1.4826*np.median(np.abs(v-md)),.001); R[i,0]=n; R[i,1]=md; R[i,2]=s
        for j in range(n):
            b=-1
            if j>0 and a[j]-a[j-1]<=.3: b=j-1
            if j<n-1 and a[j+1]-a[j]<=.3 and (b<0 or a[j+1]-a[j]<a[j]-a[j-1]): b=j+1
            if b<0: continue
            R[i,3]+=1; d=v[j]-md
            if abs(d)>max(6*s,.02) and abs(v[b]-md)<2*s: R[i,4 if d<0 else 5]+=1
    return R
def one(nm):
    s=pq.read_table(f"{A}lc/{nm}.s.parquet"); sid=s["source_id"].to_numpy(); o=np.r_[0,np.cumsum(s["n"].to_numpy())].astype(np.int64); near=NEAR[sid>>47]
    if not near.any(): return None
    d=pq.read_table(f"{A}lc/{nm}.d.parquet",use_threads=False); R=go(o,d["t"].to_numpy(),d["m"].to_numpy(),near); k=R[:,0]>0; return pd.DataFrame(dict(source_id=sid[k],n=R[k,0].astype(np.int16),g=R[k,1].astype(np.float32),s=R[k,2].astype(np.float32),pairs=R[k,3].astype(np.int16),flash=R[k,4].astype(np.int16),fade=R[k,5].astype(np.int16)))
if __name__=="__main__":
    X=pd.read_csv(A+"phot_index.csv",header=None,names=["key","lo","hi"]).drop_duplicates("key"); X["nm"]=[os.path.basename(k)[len("EpochPhotometry_"):-8] for k in X.key]; X=X[[CS[(int(b)>>47)+1]-CS[int(a)>>47]>0 for a,b in zip(X.lo,X.hi)]]; X=X[[os.path.exists(f"{A}lc/{n}.d.parquet") for n in X.nm]]; print(len(X),"files",flush=True); O=[]
    with Pool(2) as p:
        for i,r in enumerate(p.imap_unordered(one,X.nm.tolist(),chunksize=20)):
            if r is not None: O.append(r)
            if i%2000==0: print(i,sum(map(len,O)),flush=True)
    o=pd.concat(O); o.to_parquet("data/life/etzflash.parquet"); print("stars",len(o))                   # no rates are printed: they are looked at only by etz2.py
