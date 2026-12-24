"""Are short tracks that look near-Earth one of the 47,060 designated objects with q < 1.4 au? All are integrated to the time of each track; place, motion, magnitude compared. unk_neoid2.py ID ID .."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,response as Q,unk_fit as F,unk_orb as U; D='data/solarsystem/unk/'; JD=2455197.5
src=open('programs/solarsystem/src/unk_neoid.py').read(); ob=np.radians(84381.448/3600); GM=2.9591220828411956e-4; i=src.index('def kep('); exec(src[i:src.index('ep=(m.ep',i)])
ph=lambda al:-2.5*np.log10(.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22)); Tr=[]
for x in map(int,sys.argv[1:]):
    g=F.load([x]).sort_values('epoch'); a=g.groupby('transit_id').agg(t=('epoch','mean'),ra=('ra','mean'),dec=('dec','mean')).sort_values('t'); G=g[['x_gaia','y_gaia','z_gaia']].values; uv=lambda r,d:np.array([np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]); p=a.iloc[0]; q=a.iloc[-1]; Tr.append(dict(id=x,t=p.t,t2=q.t,u=uv(p.ra,p.dec),v=(uv(q.ra,q.dec)-uv(p.ra,p.dec))/(q.t-p.t),g0=G[:3].mean(0),g1=G[-3:].mean(0),G=g.g_mag.mean()))
m=pd.read_parquet(D+'mpcorb.parquet'); d=m[(m.a*(1-m.e)<1.4)&(m.a>0)&(m.e<.995)].copy(); ep=(d.ep-JD if m.ep.iloc[0]>2e6 else d.ep).round(2); T=np.array([z for h in Tr for z in (h['t'],h['t2'])]); print(len(d),'objects'); R=[]
o=np.argsort(T); bak=np.argsort(o)
for e_ in ep.unique():
    x=d[ep==e_]; S=Q.planets(e_)[0]; V=Q.planets(e_+.5)[0]-Q.planets(e_-.5)[0]; Y=kep(x)+np.r_[S,V]
    for b in range(0,len(x),300):
        try: X=Q.prop(e_,Y[b:b+300],np.zeros((len(Y[b:b+300]),3)),T[o])[bak]
        except Exception as err: print('failed',e_,b,err); continue
        for k,h in enumerate(Tr):
            z=X[2*k][:,:3]-h['g0']; r=np.linalg.norm(z,axis=1); r_=z/r[:,None]; z=z-X[2*k][:,3:]*(r/173.1446)[:,None]; c=z/np.linalg.norm(z,axis=1)[:,None]; z2=X[2*k+1][:,:3]-h['g1']; z2=z2-X[2*k+1][:,3:]*(np.linalg.norm(z2,axis=1)/173.1446)[:,None]; c2=z2/np.linalg.norm(z2,axis=1)[:,None]; v=(c2-c)/(h['t2']-h['t']); s=X[2*k][:,:3]-Q.planets(h['t'])[0]; rs=np.linalg.norm(s,axis=1); al=np.arccos(np.clip((s*z).sum(1)/rs/np.linalg.norm(z,axis=1),-1,1)); y=x.iloc[b:b+300]
            R.append(pd.DataFrame(dict(id=h['id'],name=y['name'].values,arc=y.arc.values,H=y.H.values,a=y.a.values,e=y.e.values,i=y.i.values,sep=np.degrees(np.arccos(np.clip(c@h['u'],-1,1))),dmot=np.linalg.norm(v-h['v'],axis=1)*206264.8/24,V=y.H.values+5*np.log10(rs*r)+ph(al),G=h['G'])).query('sep<25'))
R=pd.concat(R); R.to_parquet(D+'neoid2.parquet')
for k,x in R.groupby('id'): print(k,'within 25 deg',len(x)); print(x[(x.V-x.G).abs()<2.5].sort_values('sep').head(8).round(2).to_string())
