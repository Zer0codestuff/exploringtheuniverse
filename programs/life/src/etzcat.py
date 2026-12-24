"""Search 7: all Gaia DR4 stars with a mean RVS spectrum or G < 16.1 within 12.5 degrees of the ecliptic, compact, one parquet per bulk file (data/life/etz/)."""
import sys,os; sys.path[:0]=["programs/allsky","programs/life/src"]
import numpy as np,pandas as pd,healpy as hp,remote as RR
from listing import listing
from concurrent.futures import ThreadPoolExecutor
O="data/life/etz/"; os.makedirs(O,exist_ok=True); E=np.radians(23.4392911)
C=["source_id","ra","dec","l","b","parallax","parallax_error","phot_g_mean_mag","bp_rp","rvs_spec_sig_to_noise","rv_nb_transits","astrometric_matched_transits","phot_g_n_obs"]
x,y,z=hp.pix2vec(64,np.arange(12*64*64),nest=True); NEAR=np.abs(np.degrees(np.arcsin(z*np.cos(E)-y*np.sin(E))))<13.5; CS=np.r_[0,np.cumsum(NEAR)]
def one(r):
    n=O+os.path.basename(r.key)[11:]
    if os.path.exists(n) or os.path.exists(n+".none"): return 0
    u=RR.CDN+r.key; f,p=RR.footer(u,int(r.size)); i=p.schema_arrow.names.index("source_id"); o=[]
    for g in range(p.metadata.num_row_groups):
        s=p.metadata.row_group(g).column(i).statistics; a,b=int(s.min)>>47,int(s.max)>>47
        if CS[b+1]-CS[a]==0: continue
        for q in RR.spans(p.metadata,C,[g]): f.add(q[0],RR.rng(u,*q))
        d=p.read_row_group(g,columns=C).to_pandas(); f.seg=f.seg[:1]; e=np.degrees(np.arcsin(np.sin(np.radians(d.dec))*np.cos(E)-np.cos(np.radians(d.dec))*np.sin(np.radians(d.ra))*np.sin(E))); k=(np.abs(e)<12.5)&(d.rvs_spec_sig_to_noise.notna()|(d.phot_g_mean_mag<16.3)); d=d[k]
        o.append(d.astype({c:np.float32 for c in C if c not in("source_id","ra","dec")}))
    o=pd.concat(o) if o else []
    if len(o): o.to_parquet(n+".tmp",compression="zstd"); os.rename(n+".tmp",n)
    else: open(n+".none","w").close()
    return len(o)
def safe(r):
    for t in range(4):
        try: return one(r)
        except Exception as e: m=repr(e)[:120]
    print("failed",r.key,m,flush=True); return 0
if __name__=="__main__":
    L=listing("Gaia/gdr4/GaiaSource/data/"); L=L[L.key.str.endswith("parquet")]; N=0
    with ThreadPoolExecutor(8) as ex:
        for i,n in enumerate(ex.map(safe,L.itertuples())):
            N+=n
            if i%100==0: print(i,len(L),N,flush=True)
    print("done",N)
