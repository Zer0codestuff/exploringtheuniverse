"""Extra force on the near-Earth body: chi2 along A1, A2, A3 (radial, along the motion, across; 1/r2) from Gaia and TESS alone, and the ZTF place that follows. unk_neong2.py best7"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import json,numpy as np,pandas as pd,unk_link as L,unk_tess3 as T3,unk_neopred as P,unk_neoztf as N; D=T3.D; Q=L.Q; n=sys.argv[1]; s0=P.load(D+n+'.json'); R=pd.read_csv(D+n+'.csv'); t0=s0['t0']; tz=np.array([3408.445,3409.376,3410.389,3411.478]); p0=N.place(s0,tz); prop0=Q.prop
for k in (0,1,2):
    y=s0['y'].copy()
    for sg in (1,-1):
        y=s0['y'].copy()
        for A in (1e-8,3e-8,1e-7,2e-7,4e-7,8e-7):
            v=np.zeros(3); v[k]=A*sg; Q.prop=lambda t0,Y,ng,ts: prop0(t0,Y,np.tile(v,(len(Y),1)),ts); s,z=T3.joint(R,y,t0,2.9); y=s['y']; p=N.place(s,tz); print('A%d %.0e chi2 %.1f'%(k+1,A*sg,s['chi2']),'shift',np.round((p[0]-p0[0])*np.cos(np.radians(p0[1]))*3600).astype(int),np.round((p[1]-p0[1])*3600).astype(int),flush=True); Q.prop=prop0
