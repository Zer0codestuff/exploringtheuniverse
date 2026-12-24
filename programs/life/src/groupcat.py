"""All Gaia DR4 stars with parallax 6 to 25 mas within 26 degrees of the dusty star (bulk files). Output data/life/dusty/group.parquet"""
import sys,os; sys.path[:0]=["programs/allsky","programs/life/src"]
import numpy as np,pandas as pd,healpy as hp,remote as RR
from listing import listing
from concurrent.futures import ThreadPoolExecutor
C=["source_id","ra","dec","l","b","parallax","parallax_error","pmra","pmdec","phot_g_mean_mag","bp_rp","ruwe","radial_velocity","radial_velocity_error","phot_variable_flag","astrometric_matched_transits"]
R0,D0,RAD=236.969,-1.499,26.; v0=hp.ang2vec(R0,D0,lonlat=True); xyz=np.array(hp.pix2vec(64,np.arange(12*64*64),nest=True)); NEAR=np.degrees(np.arccos(np.clip(v0@xyz,-1,1)))<RAD+1; CS=np.r_[0,np.cumsum(NEAR)]
def one(r):
    u=RR.CDN+r.key; f,p=RR.footer(u,int(r.size)); i=p.schema_arrow.names.index("source_id"); o=[]
    for g in range(p.metadata.num_row_groups):
        s=p.metadata.row_group(g).column(i).statistics; a,b=int(s.min)>>47,int(s.max)>>47
        if CS[b+1]-CS[a]==0: continue
        for q in RR.spans(p.metadata,C,[g]): f.add(q[0],RR.rng(u,*q))
        d=p.read_row_group(g,columns=C).to_pandas(); f.seg=f.seg[:1]; o.append(d[(d.parallax>6)&(d.parallax<25)&(d.parallax/d.parallax_error>10)])
    return pd.concat(o) if o else None
def safe(r):
    for t in range(4):
        try: return one(r)
        except Exception as e: m=repr(e)[:120]
    print("failed",r.key,m,flush=True)
L=listing("Gaia/gdr4/GaiaSource/data/"); L=L[L.key.str.endswith("parquet")]; O=[]
with ThreadPoolExecutor(8) as ex:
    for i,d in enumerate(ex.map(safe,L.itertuples())):
        if d is not None: O.append(d)
        if i%400==0: print(i,len(L),sum(map(len,O)),flush=True)
o=pd.concat(O); o.to_parquet("data/life/dusty/group.parquet"); print("done",len(o))
