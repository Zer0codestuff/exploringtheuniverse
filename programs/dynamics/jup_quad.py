"""Goal J: can fainter stars (to G = 20.7, DataLink) bring out the flattening term? Expected information per passage from real star counts (allsky histogram by region and G, scaled to the G < 16 stars seen near each passage)"""
import sys,glob,numpy as np,pandas as pd,healpy as hp;sys.path[:0]=['programs/dynamics'];from jup_fit import *
D='data/dynamics/jup/';H=sum(np.load(f).sum(-1).astype(float) for f in glob.glob('data/allsky/cat/gs/*.npy'));G=np.arange(9,20,.5)[:H.shape[1]+1];mid=G[:-1]+.25
sg=np.interp(mid,[9,12,13,14,15,16,17,18,19,20,20.7],[.06,.06,.06,.065,.09,.13,.2,.33,.58,1.1,1.8]);w=1/(sg**2+.04**2)
p=pd.read_parquet(D+'passages.parquet');p=p[p.ac.abs()<.42];pix=hp.ang2pix(4,p.ra.values,p.dec.values,nest=True,lonlat=True)
st=pd.concat([pd.read_parquet(f,columns=['ra0','dec0','g']) for f in glob.glob(D+'ex/*.star')]);from scipy.spatial import cKDTree;u=triad(st.ra0.values,st.dec0.values)[2];T=cKDTree(u);n16=np.array([len(x) for x in T.query_ball_point(triad(p.ra.values,p.dec.values)[2],np.radians(.5))])/(np.pi*1800**2)
rng=np.random.default_rng(1)
for n in('jupiter','saturn'):
    k=(p.planet==n).values;q=p[k];h=H[pix[k]].astype(float);h*=(n16[k]/h[:,mid<16].sum(1))[:,None]   # stars per square arcsec and G bin
    for bm in(20,25,30,40):
        x,y=np.meshgrid(np.arange(-150,150.1,2),np.arange(-150,150.1,2));b=np.hypot(x,y);x,y=x[b>bm],y[b>bm];I=np.zeros(len(mid))
        for j,r in enumerate(q.itertuples()):
            e=len(x);ra=r.ra+x/3600/np.cos(np.radians(r.dec));m=model(n,np.full(e,r.ra),np.full(e,r.dec),np.full(e,r.dist),np.full(e,r.jd),ra,r.dec+y/3600,np.full(e,np.radians(r.scan)));I+=(m[1]**2).sum()*4*h[j]*w*(abs(r.ac)<.36)
        c=lambda g:I[mid<g].sum()**-.5;print(n,f'b > {bm}: error on the flattening factor, transit noise only: G<16 {c(16):.2f}, G<18 {c(18):.2f}, G<19.5 {c(19.6):.2f}; expected stars G<19.5 within 40 arcsec',round(float((h[:,mid<19.6].sum(1)*np.pi*(1600-bm**2)).sum()),0))
