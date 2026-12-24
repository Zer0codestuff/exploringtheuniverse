"""Are the linked bodies among the one-opposition objects of the MPC file, whose orbits may be too poor to compare today? For every one-opposition object the place on the date of its LAST observation (there its orbit is good whatever its quality) is compared with the body's own orbit on that date.
All 216,000 orbits are integrated in full to that date (about an hour, cached). unk_oneopp.py MPCORB.DAT.gz objects.json   Control: PB161 orbit (joined_4161390590.json) against 2002 PB161."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np,pandas as pd,json,gzip,unk_link as L,unk_mpccheck as MC; from datetime import datetime as dt; D=L.D; Q=L.Q
R=[]; head=True
for l in gzip.open(sys.argv[1],'rt',errors='replace'):
    if head: head=not l.startswith('-----'); continue
    if len(l)<202 or l[123:126].strip()!='1': continue
    try: R.append((l[166:194].strip(),l[8:13],l[20:25],l[26:35],l[37:46],l[48:57],l[59:68],l[70:79],l[92:103],l[127:136],(dt.strptime(l[194:202],'%Y%m%d')-dt(2010,1,1)).days+.5))
    except Exception: pass
m=pd.DataFrame(R,columns='name H ep M w node i e a arc last'.split()); 
for c in ('H','M','w','node','i','e','a'): m[c]=pd.to_numeric(m[c],errors='coerce')
import unk_known as K; m['ep']=m.ep.map({k:K.unpack(k) for k in m.ep.unique()}); m=m[(m.a>0)&(m.e<1)].reset_index(drop=True); print(len(m),'one-opposition orbits',flush=True)
items=[(x['id'],x) for x in json.load(open(sys.argv[2]))]+[('PB161 (control)',json.load(open(D+'joined_4161390590.json')))]
def kep(m):                                                                       # velocity by difference of the two-body state
    h=.01; a=MC.state(m,m.ep.values-h); b=MC.state(m,m.ep.values+h); return np.c_[MC.state(m,m.ep.values),(b-a)/2/h]
cache=D+'oneopp_places.parquet'                                                     # fully integrated place of every one-opposition object on its last date
import os,time
if not os.path.exists(cache):
    out=[]; T0=time.time(); m=m.sort_values(['ep','last']).reset_index(drop=True)
    import response as RS
    def acc(t,X): P=Q.planets(t); o=np.zeros_like(X); [o.__iadd__(RS.GM[k]*(P[k]-X)/(((P[k]-X)**2).sum(1)**1.5)[:,None]) for k in range(len(RS.GM))]; return o
    for ep,g in m.groupby('ep'):                                                    # Runge-Kutta, 3 d steps, Sun, planets, Moon; good to arcminutes or better for main belt orbits
        P=Q.planets(ep)[0]; V=(Q.planets(ep+.5)[0]-Q.planets(ep-.5)[0]); Y=kep(g)+np.r_[P,V]; last=g['last'].values; R=np.full((len(g),3),np.nan)
        for sg in (-1,1):
            act=np.flatnonzero((last-ep)*sg>=0) if sg==1 else np.flatnonzero(last<ep); X,W=Y[act,:3].copy(),Y[act,3:].copy(); t=ep; h=3.*sg
            while len(act):
                A=acc(t,X); dt_=last[act]-t; fin=np.abs(dt_)<=1.5+1e-9
                if fin.any(): d=dt_[fin][:,None]; R[act[fin]]=X[fin]+W[fin]*d+A[fin]*d*d/2; X,W,A,act=X[~fin],W[~fin],A[~fin],act[~fin]
                if not len(act): break
                k1x,k1v=W,A; k2x=W+h/2*k1v; k2v=acc(t+h/2,X+h/2*k1x); k3x=W+h/2*k2v; k3v=acc(t+h/2,X+h/2*k2x); k4x=W+h*k3v; k4v=acc(t+h,X+h*k3x); X=X+h/6*(k1x+2*k2x+2*k3x+k4x); W=W+h/6*(k1v+2*k2v+2*k3v+k4v); t+=h
                if int(abs(t-ep)/3)%200==0: print(ep,t,len(act),'%.0f s'%(time.time()-T0),flush=True)
        x=R-np.array([Q.planets(z)[3] for z in last]); r=np.linalg.norm(x,axis=1); x/=r[:,None]; out.append(g.assign(x=x[:,0],y=x[:,1],z=x[:,2],rho=r))
    pd.concat(out).to_parquet(cache)
m=pd.read_parquet(cache); print(len(m),'places'); ut=np.unique(m['last'].values); E3=np.array([Q.planets(t)[3] for t in ut]); ix=np.searchsorted(ut,m['last'].values); u=m[['x','y','z']].values
for n,q in items:
    s=dict(y=np.array(q['y']),t0=q['t0'],C=np.array(q['C'])); c,J,r=L.predict(s,ut,E3); sep=np.degrees(np.linalg.norm(u-c[ix],axis=1)); k=np.argsort(sep)[:4]; print(n,[(round(float(sep[j]),3),m.name[j],m.H[j],m.arc[j].strip(),'rho %.2f body %.2f'%(m.rho[j],r[ix[j]]),'i %.1f a %.2f'%(m.i[j],m.a[j])) for j in k],flush=True)
