"""Goal J: what is left after the blinded best fit and the time spline, as a map in along-scan distance (positive: scan angle direction, star ahead) and across-scan distance [micro-arcsec]"""
import sys,numpy as np,pandas as pd
sys.path[:0]=['programs/dynamics'];from jup_real import *
d=load()
for p,g in d.groupby('planet'):
    g=g.sort_values(['pas','jd']).copy();x,*_=fit(g,[g.main.values,g.quad.values,g.inst.values],bmin=45);R=g.y.values-x[0]*g.main.values-x[1]*g.quad.values-x[2]*g.inst.values;z=np.full(len(g),np.nan);pas=g.pas.values;t=g.jd.values*86400
    for a in np.split(np.arange(len(g)),np.flatnonzero(np.diff(pas))+1):
        if len(a)<40:continue
        u=(t[a]-t[a[0]])/20;m=max(int(np.ceil(u.max())),1);u*=m/max(u.max(),1e-9);N=np.stack([np.clip(1-abs(u-i),0,None) for i in range(m+1)]+[g.ac.values[a]/1800],1);w=1/g.sig.values[a]**2;k=np.ones(len(a),bool)
        for _ in range(3):
            W=w*k;c=np.linalg.solve((N.T*W)@N+1e-3*np.eye(m+2),(N.T*W)@R[a]);e=R[a]-N@c;k=abs(e)/g.sig.values[a]<4.5
        z[a]=np.where(k,e,np.nan)
    g['z']=z;g=g[np.isfinite(g.z)];A=[-3600,-1800,-900,-600,-300,-150,-75,-30,30,75,150,300,600,900,1800,3600];C=[0,15,30,60,120,300,900,3600]
    w=1/g.sig**2;i=pd.cut(g['al'],A);j=pd.cut(g.ac.abs(),C)
    n=(g.z*w).groupby([i,j],observed=False).sum().unstack();s=w.groupby([i,j],observed=False).sum().unstack();print(p,'mean residual, micro-arcsec');print((1e3*n/s).round(0).astype('Int64').to_string());print('significance');print((n/np.sqrt(s)).round(1).to_string())
    g.to_parquet(D+f'resmap_{p}.parquet')
