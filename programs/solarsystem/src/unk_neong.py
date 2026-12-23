"""Joint orbit with an extra force away from the Sun (A1, 1/r2) and with weaker Gaia weights; ZTF places. unk_neong.py best7"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_tess3 as T3,unk_neopred as P,unk_neoztf as N; D=T3.D; Q=L.Q; n=sys.argv[1]; s0=P.load(D+n+'.json'); R=pd.read_csv(D+n+'.csv'); t0=s0['t0']; tz=np.array([3408.445,3409.376,3410.389,3411.478]); p0=N.place(s0,tz); prop0=Q.prop
base=dict(rel=0.)
for scale in (1,30,300,3000):
    G0=L.Set.gaia
    def g(s,ids,G0=G0): G0(s,ids); s.sp[-1]=np.asarray(s.sp[-1])*scale; s.sq[-1]=np.asarray(s.sq[-1])*(scale if scale<30 else 3); return s
    L.Set.gaia=g; s,z=T3.joint(R,s0['y'],t0,2.9); L.Set.gaia=G0; p=N.place(s,tz); print('Gaia errors times',scale,'chi2 %.1f'%s['chi2'],'shift',np.round((p[0]-p0[0])*np.cos(np.radians(p0[1]))*3600).astype(int),np.round((p[1]-p0[1])*3600).astype(int),'sigma',[round(float(np.linalg.eigvalsh(c)[1]**.5)) for c in p[2]])
for A1 in (-3e-8,-1e-8,-3e-9,-1e-9,0,1e-9,3e-9,1e-8,3e-8):
    Q.prop=lambda t0,Y,ng,ts,A1=A1: prop0(t0,Y,np.tile([A1,0,0],(len(Y),1)),ts); s,z=T3.joint(R,s0['y'],t0,2.9); p=N.place(s,tz); print('A1 %.0e au/d2 chi2 %.1f'%(A1,s['chi2']),'shift',np.round((p[0]-p0[0])*np.cos(np.radians(p0[1]))*3600).astype(int),np.round((p[1]-p0[1])*3600).astype(int)); Q.prop=prop0
