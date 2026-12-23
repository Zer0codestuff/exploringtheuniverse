"""Radiation pressure on the near-Earth body from all four instruments: chi2 along A1, limit on area to mass. unk_neosrp.py"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_link as L,unk_neopred as P,unk_neojoint as J; D=J.D; s0=P.load(D+'best10.json'); R=pd.read_csv(D+'best7.csv'); M=pd.read_csv(D+'arch/sm_pos.csv'); Z=pd.read_csv(D+'arch/ztf_pos.csv'); Z=Z[Z.sn>4]; p0=L.Q.prop; A=np.array([-2e-7,-1e-7,-5e-8,0,5e-8,1e-7,2e-7,3e-7]); c=[]; y=s0['y']
for a in A: L.Q.prop=lambda t0,Y,ng,ts:p0(t0,Y,np.tile([a,0,0],(len(Y),1)),ts); s=L.solve(J.build(R,M,True,Z),y,s0['t0'],it=40); c.append(s['chi2']); L.Q.prop=p0
q=np.polyfit(A*1e7,c,2); b=-q[1]/2/q[0]; e=1/np.sqrt(q[0]); f=20.04/4.54e-6*1e-7; print(dict(zip(A,np.round(c,1)))); print('A1 = %.2f +- %.2f e-7 au/d2; area to mass %.3f +- %.3f m2/kg'%(b,e,b*f,e*f))
