"""Goal J: collect the transits near the real planets and add a SECRET multiple of the three patterns (main, flattening, instantaneous position), drawn from the system's random source and
written to data/dynamics/jup/secret.json, which is not printed and not read before the freeze. -> near_blind.parquet (the only file used for tuning)"""
import glob,json,os,secrets,sys,numpy as np,pandas as pd
sys.path[:0]=['programs/dynamics'];from jup_fit import *
D='data/dynamics/jup/';J=D+'secret.json'
if not os.path.exists(J):
    u=lambda a:a*(2*secrets.randbelow(10**9)/1e9-1);json.dump({p:[u(.05),u(1.5),u(.3)] for p in('jupiter','saturn')},open(J,'w'))
k=json.load(open(J));st=pd.concat([pd.read_parquet(f,columns=['source_id','ra0','dec0','g','nueff','exn','use','chi2']) for f in sorted(glob.glob(D+'ex/*.star'))],ignore_index=True)
d=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(D+'ex/*.near'))],ignore_index=True).merge(st.rename(columns=dict(source_id='sid')),on='sid');d=d[np.isfinite(d.r)&(d.use>=12)].reset_index(drop=True);d['fov']=d.q.values.astype(int)>>4&1;o=[]
for p,g in d.groupby('planet'):
    a,b,r=place(p,g.jd.values);m,q,l,bb,al,ac=model(p,a,b,r,g.jd.values,g.ra0.values,g.dec0.values,g.th.values.astype(float));g=g.assign(main=m,quad=q,inst=l,b=bb,al=al,ac=ac,rp=np.degrees(J2[p][1]/(r*AU))*3600)
    g['y']=g.r.astype(float)+k[p][0]*m+k[p][1]*q+k[p][2]*l;g=g.sort_values(['fov','jd']);g['pas']=np.cumsum(np.r_[True,(np.diff(g.jd)>.01)|(np.diff(g.fov)!=0)]);o.append(g)
d=pd.concat(o,ignore_index=True).drop(columns='r');d.to_parquet(D+'near_blind.parquet');print(d.groupby('planet').agg(n=('b','size'),pas=('pas','nunique')))
