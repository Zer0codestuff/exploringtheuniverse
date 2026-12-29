"""Fast movers of the isolated file, checks 2 and 3: copies removed, then one orbit per group (Sun, planets, Moon, observer on the ground) from many starting distances, 0.0005 to 3 au, so that bodies near the Earth and in orbit around it are found too. -> data/solarsystem/unk/fast_fit.json"""
import sys,json,time; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,response as Q,unk_link as L; D=L.D; T=L.table(0.).set_index('tid'); d=pd.read_csv('data/solarsystem/fastpairs_tid.csv'); AS=206264.806
SIG={'X05':.25,'W84':.3,'F51':.3,'F52':.3,'T09':.3,'T14':.3,'O18':.3,'G96':.5,'V00':.5}; R=[]; T0=time.time(); k,nw=(int(sys.argv[1]),int(sys.argv[2])) if len(sys.argv)>2 else (0,1); OUT=D+f'fast_fit{k}.json'
for gi,g in d.groupby('grp'):
    if gi%nw!=k: continue
    tid=sorted(set(g.ti)|set(g.tj),key=lambda x:T.t0[x]); keep=[]; seen=[]                 # a copy: same station, same minute, same place
    for x in tid:
        o=L.itfobs(x); key=[(s,round(t*1440),round(r*1200),round(q*1200)) for s,t,r,q in zip(o.st,o.t,o.ra,o.dec)]
        if any(len(set(key)&set(z))>=max(1,len(key)//2) for z in seen): continue
        seen.append(key); keep.append(x)
    S=L.Set(); [S.ground(x,sig=SIG.get(T.st[x],.7)) for x in keep]; t,o,u,*_=S.arr(); n=len(np.unique(np.floor(t-.2))); t0=float(np.median(t)); i=np.argsort(t); t_,u_,o_=t[i],u[i],o[i]
    P=np.array([np.polyfit(t_-t0,u_[:,a],min(2,n-1) if np.ptp(t_)>1.5 else 1) for a in range(3)]); c=P[:,-1]; v=P[:,-2]; c0=c/np.linalg.norm(c); v=v-(v@c0)*c0; E=np.array([np.interp(t0,t_,o_[:,a]) for a in range(3)]); Ve=Q.planets(t0+.5)[3]-Q.planets(t0-.5)[3]; B=[]
    for rho in (.0008,.003,.01,.03,.08,.16,.3,.6,1.,1.8,3.):
        y=np.r_[E+rho*c0,Ve+rho*v]
        try: f=L.solve(S,y,t0,it=25)
        except Exception: continue
        if np.isfinite(f['chi2']): B.append((f['chi2'],rho,f))
    if not B: print(gi,'no fit'); continue
    B.sort(key=lambda z:z[0]); f=B[0][2]; X=f['y']; geo=X[:3]-Q.planets(t0)[3]; vg=X[3:]-Ve; e=L.elems(f).iloc[0]; r=np.linalg.norm(geo); eb=(vg@vg)/2-Q.GM[3]/r
    alt=[(round(z[0]-B[0][0],1),round(float(np.linalg.norm(z[2]['y'][:3]-Q.planets(t0)[3])),4)) for z in B[1:]]; other=[z for z in alt if z[0]<9 and abs(np.log(z[1]/r))>.2]
    try: s=L.elems(f,400); sd={q:float(s[q].std()) for q in 'aeiq'}; qr=[float(z) for z in np.quantile(s.q,[.05,.95])]
    except Exception: sd={}; qr=[]
    R.append(dict(grp=int(gi),tids=[int(x) for x in keep],names=[f'{T.trk[x]}:{T.st[x]}' for x in keep],copies=len(tid)-len(keep),nights=int(n),nobs=len(t),t0=t0,arc=float(np.ptp(t)),chi2=float(f['chi2']),dof=int(f['dof']),rho=float(r),bound=bool(eb<0),vgeo=float(np.linalg.norm(vg)*1731.46),el={q:float(e[q]) for q in 'aeiq'},sd=sd,q90=qr,mag=[float(T.mag[x]) for x in keep],other=other,y=f['y'].tolist(),C=f['C'].tolist())); print(gi,R[-1]['nights'],'n %d'%len(t),'chi2 %.0f/%d'%(f['chi2'],f['dof']),'rho %.4f'%r,'bound' if eb<0 else '','vg %.2f km/s'%R[-1]['vgeo'],{q:round(z,3) for q,z in R[-1]['el'].items()},'sq %.3f'%sd.get('q',np.nan),other[:2],'%.0f s'%(time.time()-T0),flush=True); json.dump(R,open(OUT,'w'))
