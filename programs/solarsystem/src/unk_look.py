"""First description of the 1,957 unidentified sources: span, transits, motion, magnitude, elongation, ecliptic latitude."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd; D='data/solarsystem/unk/'
def tracks(f):
    o=pd.read_parquet(D+f); o=o.sort_values(['source_id','epoch']); r=np.radians(o.ra);d=np.radians(o.dec); o['ux']=np.cos(d)*np.cos(r);o['uy']=np.cos(d)*np.sin(r);o['uz']=np.sin(d); t=o.groupby(['source_id','transit_id'],sort=False).agg(t=('epoch','mean'),x=('ux','mean'),y=('uy','mean'),z=('uz','mean'),g=('g_mag','mean'),n=('ra','size'),pa=('position_angle_scan','mean'),gx=('x_gaia','mean'),gy=('y_gaia','mean'),gz=('z_gaia','mean')).reset_index(); q=np.sqrt(t.x**2+t.y**2+t.z**2)
    for c in 'xyz': t[c]/=q
    return o,t.sort_values(['source_id','t']).reset_index(drop=True)
def summary(t):
    R=[]; eps=np.radians(23.4392911)
    for s,g in t.groupby('source_id',sort=False):
        a,b=g.iloc[0],g.iloc[-1]; u=np.array([a.x,a.y,a.z]);w=np.array([b.x,b.y,b.z]); G=np.array([a.gx,a.gy,a.gz]); sep=2*np.degrees(np.arcsin(np.linalg.norm(u-w)/2))*3600; dt=b.t-a.t; el=np.degrees(np.arccos(np.clip(-(u@G)/np.linalg.norm(G),-1,1))); lat=np.degrees(np.arcsin(-np.sin(eps)*u[1]+np.cos(eps)*u[2])); R.append((s,len(g),int(g.n.sum()),dt,sep,sep/dt/24 if dt>0 else np.nan,g.g.mean(),el,lat,a.t,np.degrees(np.arctan2(u[1],u[0]))%360,np.degrees(np.arcsin(u[2])),np.diff(g.t.values).max() if len(g)>1 else 0))
    return pd.DataFrame(R,columns='source_id ntr nobs span_d sep_as rate_ash G elong eclat t0 ra dec maxgap'.split())
if __name__=='__main__':
    o,t=tracks('type5.parquet'); s=summary(t); s.to_csv(D+'type5_summary.csv',index=False); print(len(s),s[['ntr','nobs','span_d','rate_ash','G','elong','eclat']].describe(percentiles=[.05,.5,.95]).round(2)); print('gaia vector size',np.sqrt(o.x_gaia**2+o.y_gaia**2+o.z_gaia**2).describe()[['min','max']].tolist(),'epoch',o.epoch.min(),o.epoch.max(),'utc',o.epoch_utc.min())
    print(s.sort_values('nobs',ascending=False).head(25).round(2).to_string(index=False)); print('span above 10 d',(s.span_d>10).sum(),'single transit',(s.ntr==1).sum(),'|eclat|>40',(s.eclat.abs()>40).sum(),'elong<60',(s.elong<60).sum()); print(s[s.nobs>3].sort_values('rate_ash').head(8).round(3).to_string(index=False))
