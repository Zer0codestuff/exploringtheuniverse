"""Are the unidentified DR4 detections stars? Gaia DR4 sources near every transit position (healpix level 12 ranges of source_id), nearest distance at the true position and at positions moved by 8 arcsec."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,healpy as hp; from gdr4 import tap; from concurrent.futures import ThreadPoolExecutor
D='data/solarsystem/unk/'
def get(v,B=60):
    P=[]
    for r,d in zip(v.ra,v.dec): P.append(hp.query_disc(4096,hp.ang2vec(r,d,lonlat=True),np.radians(14/3600),inclusive=True,fact=4,nest=True))
    J=[np.unique(np.concatenate(P[k:k+B])) for k in range(0,len(P),B)]
    def one(p):
        a=p[np.r_[True,np.diff(p)>1]]; b=p[np.r_[np.diff(p)>1,True]]; w=' or '.join(f'source_id between {int(x)<<35} and {((int(y)+1)<<35)-1}' for x,y in zip(a,b)); return tap.tap('select source_id,ra,dec,phot_g_mean_mag as g,pmra,pmdec,parallax,astrometric_matched_transits as mt,astrometric_excess_noise as aen from gaiadr4.gaia_source where '+w)
    with ThreadPoolExecutor(3) as e: return pd.concat(list(e.map(one,J))).drop_duplicates('source_id')
def near(v,s,dx=0,dy=0):
    from scipy.spatial import cKDTree
    f=lambda r,d: np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
    y=(v.t.values-2737.0)/365.25 if v.t.max()<9000 else np.zeros(len(v)); T=cKDTree(f(s.ra.values,s.dec.values)); d,j=T.query(f(v.ra.values+dx/3600/np.cos(np.radians(v.dec.values)),v.dec.values+dy/3600)); return d*206264.8,s.g.values[j],s.source_id.values[j],s.mt.values[j]
if __name__=='__main__':
    v=pd.read_parquet(D+'vel_type5.parquet').reset_index(drop=True); s=get(v); s.to_parquet(D+'stars_type5.parquet'); print(len(v),'transits',len(s),'stars'); v['ds'],v['gs'],v['star'],v['mt']=near(v,s)
    q=pd.concat([pd.Series(near(v,s,*o)[0]) for o in ((8,0),(-8,0),(0,8),(0,-8))]); 
    v['slow']=v.val.abs()<2; print('nearest star within .1 .2 .5 1 2 arcsec: moved',[(q<x).mean().round(4) for x in (.1,.2,.5,1,2)])
    for k,g in v.groupby('slow'): print(' speed below 2 arcsec/h' if k else ' faster',len(g),[(g.ds<x).mean().round(4) for x in (.1,.2,.5,1,2)])
    v.to_parquet(D+'velstar_type5.parquet')
