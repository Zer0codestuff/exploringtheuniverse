"""Fast movers of the isolated file, check 1: every catalogued orbit with q < 1.67 au integrated in full (Sun, planets, Moon) to the date of each group of fast tracklets; place, motion and magnitude compared. fast_id.py MPCORB.DAT.gz [first last]  -> data/solarsystem/unk/fast_id.parquet"""
import sys,gzip,time; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,response as Q,unk_link as L,unk_known as K,unk_mpccheck as MC; D=L.D; T=L.table(0.); T=T.set_index('tid')
d=pd.read_csv('data/solarsystem/fastpairs_tid.csv'); ids=sorted(set(d.ti)|set(d.tj)); uv=L.uv; X=T.loc[ids]; t=((X.t0+X.t1)/2).values; A,B=uv(X.ra0.values,X.dec0.values),uv(X.ra1.values,X.dec1.values); mid=A+B; mid/=np.linalg.norm(mid,axis=1)[:,None]; v=(B-A)/(X.t1-X.t0).values[:,None]
R=[]; head=True
for l in gzip.open(sys.argv[1],'rt',errors='replace'):
    if head: head=not l.startswith('-----'); continue
    if len(l)<200: continue
    try: a=float(l[92:103]); e=float(l[70:79])
    except ValueError: continue
    if a*(1-e)<1.67 and e<.999: R.append((l[166:194].strip(),l[8:13],l[20:25],l[26:35],l[37:46],l[48:57],l[59:68],e,a,l[123:126],l[127:136]))
m=pd.DataFrame(R,columns='name H ep M w node i e a opp arc'.split()); [m.__setitem__(c,pd.to_numeric(m[c],errors='coerce')) for c in ('H','M','w','node','i','opp')]; m['ep']=m.ep.map({k:K.unpack(k) for k in m.ep.unique()}); m=m.dropna(subset=['M','w','node','i']).reset_index(drop=True); print(len(m),'orbits with q < 1.67',flush=True)
o=np.argsort(t); ts=t[o]; tu,iu=np.unique(ts.round(6),return_inverse=True); E3=np.array([Q.planets(x)[3] for x in ts])+0.; topo=Q.topo(X.st.values[o].tolist(),ts); ob=E3+topo; mid=mid[o]; v=v[o]; ids=np.array(ids)[o]; O=[]; h=.01; T0=time.time()
for ep,g in m.groupby('ep'):
    P=Q.planets(ep)[0]; Vs=(Q.planets(ep+.5)[0]-Q.planets(ep-.5)[0]); Y=np.c_[MC.state(g,ep),(MC.state(g,ep+h)-MC.state(g,ep-h))/2/h]+np.r_[P,Vs]
    for b in range(0,len(g),400):
        y=Y[b:b+400]; q=g.iloc[b:b+400]
        try: Z=np.asarray(Q.prop(ep,y,np.zeros((len(y),3)),tu))[iu]
        except Exception as err: print('failed',ep,b,err,flush=True); continue
        for k in range(len(ts)):
            x=Z[k][:,:3]-ob[k]; r=np.linalg.norm(x,axis=1); x=x-Z[k][:,3:]*(r/173.1446)[:,None]; r=np.linalg.norm(x,axis=1); c=x/r[:,None]; s=np.degrees(np.linalg.norm(c-mid[k],axis=1)); j=np.flatnonzero(s<12)
            if len(j):
                w=Z[k][j,3:]-(Q.planets(ts[k]+.5)[3]-Q.planets(ts[k]-.5)[3]); vv=(w-(w*c[j]).sum(1)[:,None]*c[j])/r[j][:,None]; O.append(pd.DataFrame(dict(tid=ids[k],name=q.name.values[j] if False else q['name'].values[j],H=q.H.values[j],opp=q.opp.values[j],arc=q.arc.values[j],sep=s[j],dv=np.degrees(np.linalg.norm(vv-v[k],axis=1)),V=q.H.values[j]+5*np.log10(r[j]*np.linalg.norm(Z[k][j,:3]-Q.planets(ts[k])[0],axis=1)),rho=r[j])))
        if b%8000==0: print(ep,b,len(g),'%.0f s'%(time.time()-T0),flush=True)
pd.concat(O).to_parquet(D+'fast_id.parquet'); print('done')
