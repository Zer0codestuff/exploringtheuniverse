"""Goal J step 1b: how many star transits are kept near the planets (counts and flags only, no residual is printed)"""
import glob,numpy as np,pandas as pd,sys
sys.path[:0]=['programs/allsky','programs/dynamics'];from jup_pass import place
c=['sid','jd','th','sg','h','x','q','planet','sep'];d=pd.concat([pd.read_parquet(f,columns=c) for f in glob.glob('data/dynamics/jup/ex/*.near')],ignore_index=True);Q=d.q.values.astype(int);d['k']=Q&15;d['cl']=Q>>7&1;d['mp']=Q>>5&1;d['bl']=Q>>6&1;d['x']=.01*np.exp(d.x/25)
for p,R in(('jupiter',71492.),('saturn',60268.)):
    g=d[d.planet==p].copy();r=place(p,g.jd.values)[2];rp=np.degrees(R/149597870.7/r)*3600;g['b']=g.sep*3600;g['br']=g.b/rp
    print(p,len(g),'transits; planet radius arcsec',rp.min().round(1),rp.max().round(1),'| within 2,3,5,10,30,100 radii:',[int((g.br<k).sum()) for k in(2,3,5,10,30,100)],'closest',g.br.nsmallest(5).round(2).tolist())
    B=np.array([20,30,45,60,90,120,180,300,600,1200,2400,3600]);h=np.histogram(g.b,B)[0]/(np.pi*np.diff(B**2.));h/=h[-3:-1].mean();q=g.groupby(pd.cut(g.b,B),observed=False)
    print(pd.DataFrame(dict(n=q.size(),dens=h.round(3),sg=q.sg.median().round(3),x=q.x.median().round(2),ccd=q.k.mean().round(2),clip=q.cl.mean().round(3),mpk=q.mp.mean().round(3),bl=q.bl.mean().round(3))).to_string())
    a={'jupiter':322.,'saturn':50.}[p];k=g.b>30
    for lo in(25,30,60,120):
        z=g[g.b>lo];print('  formal S/N on factor, b >',lo,round(np.sqrt(((a/z.b)**2/2/(z.sg**2+.06**2+z.h)).sum()),0),end='')
    print()
