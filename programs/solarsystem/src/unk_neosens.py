"""How far does the predicted ZTF place move if the TESS places are changed: subsets, common shifts, noise. unk_neosens.py best7"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_tess3 as T3,unk_neopred as P,unk_neoztf as N; D=T3.D
n=sys.argv[1]; s0=P.load(D+n+'.json'); R=pd.read_csv(D+n+'.csv'); t0=s0['t0']; tz=np.array([3408.445,3409.376,3411.478]); p0=N.place(s0,tz)
def go(lab,R,sn=2.9):
    s,z=T3.joint(R,s0['y'],t0,sn); p=N.place(s,tz); w,E=np.linalg.eigh(p[2][0]); dx=(p[0]-p0[0])*np.cos(np.radians(p0[1]))*3600; dy=(p[1]-p0[1])*3600; print('%-26s n %2d chi2 %.0f/%d a %.4f shift arcsec'%(lab,len(R),s['chi2'],s['dof'],P.N.full(s)['a']),' '.join('(%.0f, %.0f)'%q for q in zip(dx,dy)),'sigma %.0f'%np.sqrt(w[1]),flush=True); return s
go('all',R); go('days < 2',R[R.day<2]); go('days < 5',R[R.day<5]); go('days > 0',R[R.day>0]); go('days > 3',R[R.day>3]); go('days > 8',R[R.day>8]); go('days < 0 and > 8',R[(R.day<0)|(R.day>8)])
for dx,dy in ((2,0),(-2,0),(0,2),(0,-2)): q=R.copy(); q['ra']+=dx/3600/np.cos(np.radians(q.dec)); q['dec']+=dy/3600; go(f'all TESS moved {dx},{dy}"',q)
q=R.copy(); q['t']+=5.58/1440; go('time without BARYCORR',q)
q=R.copy(); q['t']-=5.58/1440; go('time BARYCORR twice',q)
for d in R.day: go('without day %.1f'%d,R[R.day!=d]) if d>8 or d<-2 else None
