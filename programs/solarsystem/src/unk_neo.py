"""The unmatched track -4157684062: all orbits it allows, where they were before and after, closest approach, size, and which DECam exposures could show it. unk_neo.py"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,requests,json,os,unk_orb as U,response as Q,ephem as E; D='data/solarsystem/unk/'; F=D+'neo/'; os.makedirs(F,exist_ok=True); A=206264.806
o=pd.read_parquet(D+'type5.parquet'); g=o[o.source_id==-4157684062]; d,t0,dof=U.fit(g,rho=np.geomspace(.01,1.,130),rd=np.linspace(-.02,.02,161),sal=U.salof(g),sac=.6); d=d[np.isfinite(d.chi2)]; m=d.chi2.min(); b=d[(d.chi2-m<9)&(d.e<.97)&(d.q>.1)].copy(); print('best chi2 %.1f dof %d, allowed grid orbits %d'%(m,dof,len(b))); print(b[['rho','rd','a','e','i','q']].quantile([0,.05,.5,.95,1]).round(4).to_string())
b['Q']=b.a*(1+b.e); print('classes: Apollo (a>1,q<1.017)',((b.a>1)&(b.q<1.017)).sum(),'Amor',((b.q>=1.017)&(b.q<1.3)).sum(),'Aten',((b.a<=1)&(b.Q>.983)).sum(),'rest',(b.q>=1.3).sum())
tb=float(E.tcb2tdb(np.array([t0]))[0]); P=Q.planets(tb); S=P[0]; Vs=(Q.planets(tb+.5)[0]-Q.planets(tb-.5)[0]); Y=b[[f'y{k}' for k in range(6)]].values+np.r_[S,Vs]; T=np.r_[np.arange(-30,30.1,.5)]+tb; X=Q.prop(tb,Y,np.zeros((len(Y),3)),T); G=np.array([Q.planets(t)[3] for t in T]); Sn=np.array([Q.planets(t)[0] for t in T]); v=X[:,:,:3]-G[:,None]; r=np.linalg.norm(v,axis=2); hs=np.linalg.norm(X[:,:,:3]-Sn[:,None],axis=2); u=v/r[:,:,None]; ra=np.degrees(np.arctan2(u[:,:,1],u[:,:,0]))%360; de=np.degrees(np.arcsin(u[:,:,2]))
ph=lambda r,h,R:np.arccos(np.clip((r**2+h**2-R**2)/(2*r*h),-1,1)); R=np.linalg.norm(G-Sn,axis=1)[:,None]; al=ph(r,hs,R); f=lambda al:-2.5*np.log10(.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22)); k=np.argmin(abs(T-tb)); b['H']=20.04-5*np.log10(r[k]*hs[k])-f(al[k]); V=b.H.values+5*np.log10(r*hs)+f(al)
b['dmin']=r.min(0); b['tmin']=T[r.argmin(0)]-tb; print('H, diameter (m, albedo .15), least distance to the Earth in +-30 d (au), its day'); print(pd.DataFrame(dict(H=b.H,D=1329e3/np.sqrt(.15)*10**(-b.H/5),dmin=b.dmin,day=b.tmin)).quantile([0,.05,.5,.95,1]).round(3).to_string())
for x in (-20,-10,-5,-2,-1,0,1,2,5,10,20): j=np.argmin(abs(T-tb-x)); c=np.r_[np.cos(np.radians(de[j]))*np.cos(np.radians(ra[j]))].mean(); print('%+3d d  RA %.1f to %.1f  Dec %.1f to %.1f  mag %.1f to %.1f'%(x,*np.percentile(ra[j],[2,98]),*np.percentile(de[j],[2,98]),*np.percentile(V[j],[2,98])))
b.to_parquet(F+'orbits.parquet'); np.savez(F+'eph.npz',T=T-tb,ra=ra,de=de,V=V,tb=tb)
def dec():
    p=F+'decam.json'
    if not os.path.exists(p):
        q=dict(outfields=['md5sum','archive_filename','ra_center','dec_center','dateobs_center','ifilter','exposure','proc_type','prod_type'],search=[['dateobs_center','2019-03-14','2019-04-24'],['instrument','decam'],['prod_type','image'],['proc_type','instcal'],['dec_center',-90,20]]); open(p,'w').write(requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/?limit=20000',json=q,timeout=300).text)
    return pd.DataFrame(json.load(open(p))[1:])
x=dec(); x['t']=pd.to_datetime(x.dateobs_center,format='ISO8601').map(lambda z:z.to_julian_date())-2455197.5-tb; print(len(x),'DECam exposures'); L=[]
for e in x.itertuples():
    if abs(e.t)>30: continue
    j=np.clip(np.searchsorted(T-tb,e.t)-1,0,len(T)-2); w=(e.t-(T[j]-tb))/.5; uu=u[j]*(1-w)+u[j+1]*w; c=np.array([np.cos(np.radians(e.dec_center))*np.cos(np.radians(e.ra_center)),np.cos(np.radians(e.dec_center))*np.sin(np.radians(e.ra_center)),np.sin(np.radians(e.dec_center))]); s=np.degrees(np.arccos(np.clip(uu@c/np.linalg.norm(uu,axis=1),-1,1))); z=s<1.1
    if z.any(): L.append((e.t,e.ra_center,e.dec_center,e.ifilter[:2],e.exposure,z.mean(),np.median(V[j][z]),e.archive_filename.split('/')[-1],e.md5sum))
L=pd.DataFrame(L,columns='t ra dec fil exp frac mag file md5'.split()).sort_values('t'); L.to_csv(F+'decam_hits.csv',index=False); print(len(L),'could contain it'); print(L.sort_values('frac').tail(25).sort_values('t').round(2).drop(columns='md5').to_string())
