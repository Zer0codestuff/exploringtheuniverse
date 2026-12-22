"""Is the per-transit noise shared by neighbours on the same scan? Covariance of single-star residuals vs time separation (s), all-sky store."""
import sys, os; os.environ['OMP_NUM_THREADS']='2'; sys.path.insert(0,'programs/planets/src'); sys.path.insert(0,'programs/allsky')
import store, ephem; from pl import *
nm = sys.argv[1:] or store.names()[100:400:60]
P=[]
for name in nm:
    d,src=store.load(name); o=d['o']; T=[]
    for i in np.where((src.g>8)&(src.g<13)&(src.n>40))[0]:
        a=slice(o[i],o[i+1]); b=pd.DataFrame({k:d[k][a] for k in ('t','th','w','s','fw','q')}); b=b[(b.q&0b01100000)==0]
        if len(b)<35: continue
        X=base(b,2); e=np.hypot(b.s.values,.04); y=b.w.values; k=np.ones(len(b),bool)
        for _ in range(3):
            p,C,r,chi=solve(X[k],y[k],e[k]); r=y-X@p; sg=max(1,1.48*np.median(np.abs(r/e))); k=np.abs(r)<5*sg*e
        sd=1.4826*np.median(np.abs(r))
        if sd>.12: continue
        T.append(np.column_stack([np.full(k.sum(),i),b.t.values[k]*ephem.YR,r[k],b.s.values[k],(b.q.values[k]>>4)&1,np.full(k.sum(),src.nueff[i])]))
    T=np.concatenate(T); T=T[np.argsort(T[:,1])]; n=len(np.unique(T[:,0]))
    out=[]
    for L in range(1,60):
        dt=T[L:,1]-T[:-L,1]; m=(dt<200)&(T[L:,0]!=T[:-L,0])&(T[L:,4]==T[:-L,4]); out.append(np.column_stack([dt[m],T[L:,2][m]*T[:-L,2][m]]))
    out=np.concatenate(out); P.append(out)
    print(name,'stars',n,'rms',T[:,2].std(),'formal',np.sqrt((T[:,3]**2).mean()),'pairs',len(out),flush=True)
P=np.concatenate(P)
for a,b in ((0,2),(2,5),(5,10),(10,20),(20,40),(40,80),(80,200)):
    m=(P[:,0]>=a)&(P[:,0]<b); v=np.clip(P[m,1],-.06,.06); print(f'{a}-{b}s n={m.sum()} cov={v.mean()*1e6:.0f} +- {v.std()/np.sqrt(max(m.sum(),1))*1e6:.0f} uas^2  shared rms={np.sign(v.mean())*np.sqrt(abs(v.mean()))*1e3:.1f} uas')
