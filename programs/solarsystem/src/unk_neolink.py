"""Search the isolated tracklets (MPC) from -60 to +120 d for the near-Earth track -4157684062: every tracklet whose place and motion lie on one of the allowed orbits is fitted together with the Gaia track. unk_neolink.py [SHIFT days, null test]"""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,unk_orb as U,unk_link as L,response as Q,ephem as E; D='data/solarsystem/unk/'; sh=float(sys.argv[1]) if len(sys.argv)>1 else 0.; A=206264.806; I_=-4157684062
o=pd.read_parquet(D+'type5.parquet'); g=o[o.source_id==I_]; sal=np.full(len(g.dropna(subset=['ra'])),.012)
d,t0,dof=U.fit(g,rho=np.geomspace(.012,.6,500),rd=np.linspace(-.02,.012,321),sal=sal,sac=.6); d=d[np.isfinite(d.chi2)]; b=d[(d.chi2-d.chi2.min()<16)&(d.e<.98)&(d.q>.1)]; tb=float(E.tcb2tdb(np.array([t0]))[0]); P=Q.planets(tb); Vs=(Q.planets(tb+.5)[0]-Q.planets(tb-.5)[0]); Y=b[[f'y{k}' for k in range(6)]].values+np.r_[P[0],Vs]; print(len(b),'orbits; rho',b.rho.min(),b.rho.max())
T=tb+np.arange(-60,120.01,.25); X=Q.prop(tb,Y,np.zeros((len(Y),3)),T); G=np.array([Q.planets(t)[3] for t in T]); v=X[:,:,:3]-G[:,None]; r=np.linalg.norm(v,axis=2); print('least distance to the Earth: quantiles',np.quantile(r.min(0),[0,.05,.5,.95,1]).round(4),'day',np.quantile(T[r.argmin(0)]-tb,[0,.05,.5,.95,1]).round(1))
for x in (15,20,25,30,40,60): j=np.argmin(abs(T-tb-x)); u=v[j]/r[j][:,None]; print(x,'d dec',np.degrees(np.arcsin(np.percentile(u[:,2],[2,50,98]))).round(1),'dist',np.percentile(r[j],[2,50,98]).round(3))
k=pd.read_parquet(D+'itf/trk.parquet'); k=k[(k.st!='258')&(k.t0+sh>tb-60)&(k.t0+sh<tb+120)&(k.t1-k.t0>.003)].copy(); k['tid']=k.index; print(len(k),'tracklets'); R=[]
k['a']=k.t0+sh; k['b']=k.t1+sh; k=k.sort_values('a'); jj=np.clip(((k.a.values-T[0])/.25).astype(int),0,len(T)-2)
for j in np.unique(jj):
    q=k[jj==j]; oa=np.array([Q.planets(x)[3] for x in q.a])+Q.topo(q.st.tolist(),q.a.values); ob=np.array([Q.planets(x)[3] for x in q.b])+Q.topo(q.st.tolist(),q.b.values)
    f=lambda t:X[j]*(1-(t-T[j])/.25)+X[j+1]*((t-T[j])/.25)
    ua=L.uv(q.ra0.values,q.dec0.values); ub=L.uv(q.ra1.values,q.dec1.values)
    for i in range(len(q)):
        ta,tb_=q.a.values[i],q.b.values[i]; w=lambda t:X[j,:,:3]+X[j,:,3:]*(t-T[j]); pa=w(ta)-oa[i]; pb=w(tb_)-ob[i]; pa/=np.linalg.norm(pa,axis=1)[:,None]; pb/=np.linalg.norm(pb,axis=1)[:,None]; s=np.linalg.norm(pa-ua[i],axis=1)*A; dt=(tb_-ta)*24; m=np.linalg.norm((pb-pa)-(ub[i]-ua[i]),axis=1)*A/dt; c=np.hypot(s/3600,m/np.maximum(10,3/dt)); h=c.argmin(); R.append((q.tid.values[i],q.trk.values[i],q.st.values[i],ta-tb,s[h],m[h],h,q.mag.values[i],np.linalg.norm(ub[i]-ua[i])*A/dt))
R=pd.DataFrame(R,columns='tid trk st day sep dm orb mag rate'.split()); C=R[(R.sep<5400)&(R.dm<np.maximum(20,.25*R.rate))]; print('on the family (place 1.5 deg, motion)',len(C)); best=[]
for c in C.sort_values('sep').itertuples():
    try:
        S=L.Set(); S.gaia([I_]); S.ground(int(c.tid),shift=sh); s=L.solve(S,Y[c.orb],tb,it=25); best.append((s['chi2']-0,s['dof'],c.trk,c.st,round(c.day,1),c.mag,round(c.rate,1),L.show(s)))
    except Exception as ex: pass
best.sort(key=lambda x:x[0]); print('fits',len(best)); [print(x) for x in best[:12]]
hs=X[:,:,:3]-np.array([Q.planets(t)[0] for t in T])[:,None]; hr=np.linalg.norm(hs,axis=2); Rr=np.linalg.norm(G-np.array([Q.planets(t)[0] for t in T]),axis=1)[:,None]; al=np.arccos(np.clip((r**2+hr**2-Rr**2)/(2*r*hr),-1,1)); el=np.degrees(np.arccos(np.clip((r**2+Rr**2-hr**2)/(2*r*Rr),-1,1))); ph=-2.5*np.log10(.85*np.exp(-3.33*np.tan(al/2)**.63)+.15*np.exp(-1.87*np.tan(al/2)**1.22)); j=np.argmin(abs(T-tb)); H=20.04-5*np.log10(r[j]*hr[j])-ph[j]; V=H+5*np.log10(r*hr)+ph
u=v/r[:,:,None]; de=np.degrees(np.arcsin(u[:,:,2])); w=np.interp(np.log(b.rho),np.sort(np.log(b.rho)),np.arange(len(b))) if 0 else None
print('day   V 5,50,95%   elongation 5,50,95%   dec 5,50,95%   share of orbits: V<20, dec>-30, elongation>60')
for x in (-60,-45,-30,-20,-10,0,5,10,14,18,20,22,24,26,28,30,35,40,50,60,90): j=np.argmin(abs(T-tb-x)); print('%4d'%x,np.percentile(V[j],[5,50,95]).round(1),np.percentile(el[j],[5,50,95]).round(0),np.percentile(de[j],[5,50,95]).round(0),'%.2f'%np.mean((V[j]<20)&(de[j]>-30)&(el[j]>60)))
W=((V<20)&(de>-30)&(el>60)); print('nights visible to northern surveys per orbit: 5,50,95%',np.percentile(W.sum(0)*.25,[5,50,95])); print('H 5,50,95%',np.percentile(H,[5,50,95]).round(1),'i',np.percentile(b.i,[5,50,95]).round(1),'q',np.percentile(b.q,[5,50,95]).round(3),'a',np.percentile(b.a,[5,50,95]).round(2)); np.savez(D+'neo/fam.npz',H=H,rho=b.rho.values,rd=b.rd.values,Y=Y,tb=tb,chi=b.chi2.values,a=b.a.values,e=b.e.values,i=b.i.values,q=b.q.values)
