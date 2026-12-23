"""Positive control: 2008 HS3 as if it were unknown. Three Gaia-like transits (times, places of Gaia, scan angles and errors of the real track, JPL place plus noise) and the real TESS measurements -> orbit -> prediction for May 2019 against JPL. unk_hsfit.py [H]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_tess2 as T2,unk_tess3 as T3,unk_neoztf as N,unk_neopred as P; D=T3.D
q=json.load(open(D+'hs3.json')); Y,t0=np.array(q['y']),q['t0']; rng=np.random.default_rng(3); G=L.Set(); G.gaia([-4157684062])
class S2(L.Set):
    def gaia(s,ids): t,o,u,p,qq,sp,sq,lab=G.arr(); c,J,r=L.predict(dict(y=Y,t0=t0),t,o); n,m=rng.normal(size=(2,len(t))); v=c+p*(n*sp/L.AS)[:,None]+qq*(m*sq/L.AS)[:,None]; s.add(t,o,v/np.linalg.norm(v,axis=1)[:,None],p,qq,sp,sq,lab)
R=pd.concat([T3.measure(Y,t0,a,b,.5,2.) for a,b in ((-3.2,1.8),(3.8,5.2),(8.3,12.5))]); R=R[R.sn>5]
rng2=np.random.default_rng(5); k=float(sys.argv[1]) if len(sys.argv)>1 else 1.   # k: worsen the TESS places to the S/N of the unknown body
if k>1: f=np.sqrt(k**2-1); R['dec']+=rng2.normal(size=len(R))*R.err*f/3600; R['ra']+=rng2.normal(size=len(R))*R.err*f/3600/np.cos(np.radians(R.dec)); R['ea']*=k; R['err']*=k
L.Set,old=S2,L.Set; y=Y+np.r_[1e-4,1e-4,0,0,1e-6,0]; s,z=T3.joint(R,y,t0,5.); print(z.round(1).T.to_string()); print('chi2 %.0f/%d'%(s['chi2'],s['dof'])); tz=np.array([t0+20,t0+25,t0+30,t0+33,3420.417]); p=N.place(s,tz); p0=N.place(dict(y=Y,t0=t0,C=np.eye(6)*1e-9),tz)
for i,t in enumerate(tz): w=np.linalg.eigvalsh(p[2][i]); print('day %.1f from the start: error of the prediction %.1f %.1f arcsec, predicted error %.1f by %.1f'%(t-t0,(p[0][i]-p0[0][i])*np.cos(np.radians(p0[1][i]))*3600,(p[1][i]-p0[1][i])*3600,w[1]**.5,w[0]**.5))
