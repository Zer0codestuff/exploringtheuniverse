import sys; sys.path[:0]=['programs/lensing','.','programs/allsky']
import odd,store,chan_a,glob,pandas as pd,numpy as np,time
D=[pd.read_parquet(f) for f in glob.glob('data/lensing/odd/*.parquet')]; d=pd.concat([x for x in D if len(x)]).reset_index(drop=True); W=d.iloc[[22,63,92,292,396,427,438,442]]; t0=time.time()
for r in W.itertuples():
    q,s=store.load(r.file); v,_=chan_a.star(q,r.i); o=odd.star(v,1,True); print(r.source_id,'old P1 %.2f L1 %.0f L2 %.0f'%(r.P1,r.L1,r.L2),'| new',{k:round(float(o[k]),3) for k in ('P1','e1','a1','sv1','chi1','L1','Lh','Lp','L2','L2s','Pa','Pb','ea','eb','plx') if k in o})
print((time.time()-t0)/len(W),'s/star')
import look,nestA,ofit
for sid in (6054502667204629760,4097487315379752576):
    r,v,*_=look.get(sid); V=ofit.visits(v,0.); t,th,y,s,_,fw,*_=V; s=np.hypot(s,.02); S,C=np.sin(th),np.cos(th); X=np.array([S,C,fw,t*S,t*C]); k=odd.first(X,t,S,C,fw,y,s)
    D,ST,m=nestA.setup(sid); b=ofit.fit(D,ST,1,m,mode=1.); from refine import lens_vec; z=np.empty(len(t)); dm=np.empty(len(t)); lens_vec(b['q'],*D['V'],len(t),z,dm)
    print(sid,'2lnL none %.1f lens %.1f best orbit %.1f P %.3f e %.2f a %.2f'%(odd.like(X,y,s),odd.like(np.vstack([X,z]),y,s),k[0],k[4][0],k[4][1],np.sqrt((k[2][5:]**2).sum()/2)))
