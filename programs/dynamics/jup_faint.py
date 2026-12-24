"""Goal J: all Gaia stars of any magnitude within 150 arcsec (Jupiter) or 90 arcsec (Saturn) of the planet at a passage; forecast of the flattening term"""
import sys,numpy as np,pandas as pd,concurrent.futures as cf
sys.path[:0]=['.','programs/dynamics'];from gdr4 import tap;from jup_fit import *
D='data/dynamics/jup/';p=pd.read_parquet(D+'passages.parquet');p=p[p.ac.abs()<.42].sort_values('planet').reset_index(drop=True);p=p[p.planet=='jupiter'];R=dict(jupiter=150,saturn=90)
def q(r):
    d=tap.tap(f"SELECT source_id,ra,dec,phot_g_mean_mag AS g,bp_rp,ruwe FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({r.ra:.6f},{r.dec:.6f},{R[r.planet]/3600:.6f}))");d['pi']=r.Index;return d
with cf.ThreadPoolExecutor(3) as ex:s=pd.concat(list(ex.map(q,p.itertuples())),ignore_index=True)
s=s.merge(p.rename(columns=dict(ra='pra',dec='pdec')),left_on='pi',right_index=True);m=model.__wrapped__ if hasattr(model,'__wrapped__') else model;o=[]
for n,g in s.groupby('planet'):
    a,b,c,bb,al,ac=m(n,g.pra.values,g.pdec.values,g.dist.values,g.jd.values,g.ra.values,g.dec.values,np.radians(g.scan.values));o.append(g.assign(main=a,quad=b,inst=c,b=bb,al=al,dac=ac))
s=pd.concat(o);s.to_parquet(D+'faint.parquet');sg=np.interp(s.g,[6,12,13,14,15,16,17,18,19,20,20.7],[.07,.06,.06,.065,.09,.13,.2,.33,.58,1.1,1.8]);s['w']=1/(sg**2+.04**2)
for n,g in s.groupby('planet'):
    for bm in(20,30,45):
        for gm in(16,18,19,20.8):k=(g.b>bm)&(g.g<gm);print(n,'b >',bm,'G <',gm,'stars',k.sum(),'error on flattening factor %.2f'%((g.quad**2*g.w)[k].sum()**-.5),'on l %.3f'%((g.inst**2*g.w)[k].sum()**-.5))
