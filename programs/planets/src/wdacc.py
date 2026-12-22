"""Acceleration vector (uas/yr2) of a star, whole data, per telescope, with scan-angle harmonics; visit-level null of the acceleration gain. wdacc.py sid..."""
import sys; A=[int(x) for x in sys.argv[1:]]; sys.argv=sys.argv[:1]; sys.path.insert(0,'programs/planets/src'); from occ import *
cat=pd.read_parquet(O+'cat.parquet'); T=pd.concat([pd.read_parquet(O+f,filters=[('sid','in',A)]) for f in ('trwd.parquet','trwdf.parquet','tr25f.parquet')]).drop_duplicates(['sid','tid'])
def gls(X,y,e): W=X/e[:,None]; C=np.linalg.pinv(W.T@W); p=C@(W.T@(y/e)); return p,C,(((y-X@p)/e)**2).sum()
for s in A:
    b=T[T.sid==s].reset_index(drop=True); st=star(s,b,cat.loc[s]); b=st.b; t,th=b.t.values,b.th.values; E=np.column_stack([.5*t**2*np.sin(th),.5*t**2*np.cos(th)]); X0=st.X[:, :5]; print("nuis prior", 1 / st.prior[5:] if st.X.shape[1] > 5 else None, "pm", (1e3 * np.array(st.fit()[0][3:5]) / 1e3).round(1)); y=st.y0; e=st.e0; h=np.column_stack([f(k*th) for k in (2,3,4) for f in (np.sin,np.cos)])
    print(s,cat.loc[s][['G','C','plx']].round(2).tolist(),'n',len(y))
    for lab,k,X in (('all',slice(None),X0),('fov1',b.fov.values==b.fov.min(),X0),('fov2',b.fov.values!=b.fov.min(),X0),('+scan harmonics',slice(None),np.column_stack([X0,h])),('+colour factor',slice(None),np.column_stack([X0,(b.fov.values!=b.fov.min()).astype(float)]))):
        p0,_,c0=gls(X[k],y[k],e[k]); p,C,c1=gls(np.column_stack([X,E])[k],y[k],e[k]); print('  %-16s acc E %.1f +- %.1f N %.1f +- %.1f uas/yr2  chi2 %.1f -> %.1f'%(lab,1e3*p[-2],1e3*C[-2,-2]**.5,1e3*p[-1],1e3*C[-1,-1]**.5,c0,c1))
    d=np.sort(t); g=np.searchsorted(d[np.r_[True,np.diff(d)*365.25>1]],t,side='right'); p,_,c0=gls(X0,y,e); r=y-X0@p; _,_,c1=gls(np.column_stack([X0,E]),y,e); rng=np.random.default_rng(0); D=[]
    for _ in range(4000): z=r*rng.choice([-1,1],g.max()+1)[g]; D.append(gls(X0,z,e)[2]-gls(np.column_stack([X0,E]),z,e)[2])
    print('  visit null: gain %.1f, null 99%% %.1f, max %.1f, p %.5f'%(c0-c1,np.quantile(D,.99),max(D),np.mean(np.array(D)>=c0-c1)))
