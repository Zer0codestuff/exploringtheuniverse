"""How many near-Earth objects (or Mars crossers) of kilometre size can be unknown today if the DR4 search found none? Orbits of known objects with H below 17.75, node, perihelion and anomaly at random, H as catalogued (faint half: H 17 to 17.75).
For every one: (1) groups of Gaia transits inside the tested range of the search (rate below 80 arcsec/h, V inside the measured detection curve), (2) chances of the ground surveys 2005 to 2026: windows of 10 d with V < VG, elongation > 80 deg, declination -30 to +75. unk_neolim.py neo|mc N"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,response as Q,time; D='data/solarsystem/unk/'; kind=sys.argv[1]; NC=int(sys.argv[2])
src=open('programs/solarsystem/src/unk_eff.py').read(); ns=dict(np=np); import numba as nb; ns['nb']=nb
i=src.index('GM=2.95'); exec('GM=2.9591220828411956e-4; ob=np.radians(84381.448/3600); JD=2455197.5',ns)
for a,b in (('def kep(','ph=lambda'),('ph=lambda','T0,T1='),('@nb.njit','R=[]; t_=')): s=src.index(a); exec(src[s:src.index(b,s)].replace('cache=True,',''),ns)
kep,mag,hits=ns['kep'],ns['mag'],ns['hits']; ec=pd.read_csv(D+'eff_curve.csv')
m=pd.read_parquet(D+'mpcorb.parquet'); q=m.a*(1-m.e); mall=m; m=m[(m.H<17.75)&(m.a<4.2)&((q<1.3) if kind=='neo' else ((q>=1.3)&(q<1.666)))]; rng=np.random.default_rng(3); print(kind,'known H<17.75',len(m))
if kind=='mc': m=m.sample(900,random_state=1)
if kind=='belt':                                  # smooth chance of being listed as a function of H, q, a: orbits of the catalogue, half of them with q below 2.0, H flat from 15 to 20
    m=mall[(mall.H<17)&mall.a.between(1.78,3.6)&(q>1.3)]; qq=m.a*(1-m.e); m=pd.concat([m[qq<2.0].sample(3000,random_state=1),m.sample(3000,random_state=2)]); m['H']=15+5*rng.random(len(m))
m=pd.concat([m]*NC,ignore_index=True); n=len(m); m['node'],m['w'],m['M']=[rng.random(n)*360 for _ in range(3)]
# ground chances
tg=np.arange(2005.,2026.9,10/365.25); ch={v:np.zeros(n,int) for v in (19.0,19.5,20.0)}
for y in tg:
    t=(y-2010)*365.25; P=Q.planets(t); h=kep(m,t)[0]; G=P[3]-P[0]; V,el=mag(h,G,m.H.values); d=h-G; de=np.degrees(np.arcsin(d[:,2]/np.linalg.norm(d,axis=1))); ok=(el>80)&(de>-30)&(de<75)
    for v in ch: ch[v]+=ok&(V<v)
for v in ch: m[f'c{v}']=ch[v]
z=np.load(D+'scan.npz'); jd,u1,u2=z['jd'],z['u1'].astype(float),z['u2'].astype(float); o=np.argsort(jd); ax=np.cross(u1,u2); ax/=np.linalg.norm(ax,axis=1)[:,None]
from scipy.interpolate import CubicSpline as CS
gt=np.arange(2518.,3681.); g=np.array([Q.planets(t)[[0,3]] for t in gt]); G=CS(gt,g[:,1]-g[:,0])(jd)*1.01; tt=np.arange(2520.,3678.,2.); t_=time.time(); R=[]     # heliocentric throughout, Gaia at 1.01 Earth distance
for a in range(0,n,300):
    x=m.iloc[a:a+300]; X=np.stack([np.concatenate(kep(x,t),axis=1) for t in tt],1)
    for j in range(len(x)):
        o=hits(X[j],tt,jd,u1,u2,ax,G)
        if len(o)<2: continue
        i=np.array([k for k,_ in o]); t=jd[i]; xx=x.iloc[[j]*len(i)]; f=(t-tt[0])/2; k=f.astype(int); w=(f-k)[:,None]; A,B=X[j][k],X[j][k+1]; p=A[:,:3]*(1-w)+B[:,:3]*w; V,el=mag(p,G[i],x.H.values[j]); d=p-G[i]; r=np.linalg.norm(d,axis=1); v=(A[:,3:]*(1-w)+B[:,3:]*w)-(np.array([np.interp(t+.02,jd,G[:,c]) for c in range(3)]).T-np.array([np.interp(t-.02,jd,G[:,c]) for c in range(3)]).T)/.04; u=d/r[:,None]; rt=np.linalg.norm(v-(v*u).sum(1)[:,None]*u,axis=1)/r*206264.8/24; R.append(pd.DataFrame(dict(j=a+j,t=t,V=V,rate=rt)))
    if a%3000==0: print(a,round(time.time()-t_),flush=True)
R=pd.concat(R); R['p']=np.interp(R.V,ec.mid,ec.obs,left=.72,right=0); R.to_parquet(D+f'neolim_{kind}_tr.parquet'); m.to_parquet(D+f'neolim_{kind}.parquet'); print(len(R),R.j.nunique(),'of',n)
