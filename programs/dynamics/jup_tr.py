"""Goal J: every G < 16 star within 1.05 deg of a planet passage: 5-parameter fit WITHOUT the transits within 1 deg of Jupiter or Saturn, then the residual of every transit.
Input: all-sky store data/allsky (one normal point per transit). Output per file in data/dynamics/jup/ex/: <name>.star, <name>.near (transits within 1 deg of a planet, not looked at before the freeze), <name>.ctrl (all others).
Usage: jup_tr.py nproc"""
import sys,os,glob,time,numpy as np,pandas as pd,pyarrow.parquet as pq,multiprocessing as mp
from numba import njit
from scipy.spatial import cKDTree
sys.path[:0]=['programs/allsky','programs/dynamics'];import ephem;from jup_pass import place
D='data/dynamics/jup/';O=D+'ex/';A='data/allsky/';YR=ephem.YR;FL=.06
def vec(r,d):r,d=np.radians(r),np.radians(d);return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
def jdtdb(t):
    """TCB seconds since J2010.0 -> TDB Julian day"""
    x=t/86400+2455197.5;return x-1.550519768e-8*(x-2443144.5003725)
_p=pd.read_parquet(D+'passages.parquet');_p=_p[_p.ac.abs()<1.1];TREE=cKDTree(vec(_p.ra.values,_p.dec.values))
@njit(cache=True)
def fits(o,F,w,s,use):
    n=len(o)-1;R=np.full(len(w),np.nan);H=np.zeros(len(w));P=np.full((n,5),np.nan);X=np.full(n,np.nan);N=np.zeros(n,np.int32)
    for i in range(n):
        a,b=o[i],o[i+1];G=F[a:b];y=w[a:b];k=use[a:b].copy();v=1/s[a:b]**2
        for it in range(4):
            if k.sum()<9:break
            M=np.zeros((5,5));q=np.zeros(5)
            for j in range(b-a):
                if k[j]:
                    for c in range(5):
                        q[c]+=v[j]*G[j,c]*y[j]
                        for e in range(5):M[c,e]+=v[j]*G[j,c]*G[j,e]
            tr=0.
            for c in range(5):M[c,c]*=1+1e-10;tr+=M[c,c]
            if abs(np.linalg.det(M/tr))<1e-14:break
            C=np.linalg.inv(M);p=C@q;r=y-G@p;P[i]=p;R[a:b]=r;N[i]=k.sum();X[i]=(r[k]**2*v[k]).sum()/max(k.sum()-5,1)
            for j in range(b-a):H[a+j]=G[j]@C@G[j]
            sc=max(1.,1.4826*np.median(np.abs(r[k])*np.sqrt(v[k])));k2=use[a:b]&(np.abs(r)*np.sqrt(v)<4.5*sc)
            if (k2==k).all():break
            k=k2
    return R,H,P,X,N
def one(nm):
    try:
        if os.path.exists(O+nm+'.star'):return 0,0,0
        s=pd.read_parquet(A+f'src/{nm}.parquet');dd,_=TREE.query(vec(s.ra0.values,s.dec0.values),distance_upper_bound=np.radians(1.05));k=np.isfinite(dd)&(s.n.values>=12)
        if not k.any():return 0,0,0
        e=np.cumsum(s.n.values);b=e-s.n.values;n=s.n.values[k];ix=np.repeat(b[k]-np.r_[0,np.cumsum(n)[:-1]],n)+np.arange(n.sum());t=pq.read_table(A+f'tr/{nm}.parquet').take(ix).to_pandas();s=s[k].reset_index(drop=True)
        i=np.repeat(np.arange(len(s)),n);ra,de=s.ra0.values[i],s.dec0.values[i];tb=t.t.values+ephem.TREF;g=tb.copy();u=vec(ra,de)
        for _ in range(2):g=tb-(ephem.pos(g)*u).sum(1)*499.004784
        th=t.th.values*2*np.pi/2**22;pE,pN=ephem.factors(g,ra,de);S,C=np.sin(th),np.cos(th);T=t.t.values/YR;F=np.stack([S,C,S*T,C*T,S*pE+C*pN],1);w=t.w.values/1e3;sg=1e-3*np.exp(t.s.values/25)
        jd=jdtdb(g);sep={}
        for q in('jupiter','saturn'):
            pr,pd_,_=place(q,jd);sep[q]=2*np.degrees(np.arcsin(np.linalg.norm(vec(pr,pd_)-u,axis=1)/2))
        near=(sep['jupiter']<1)|(sep['saturn']<1);R,H,P,X,N=fits(np.r_[0,np.cumsum(n)],F,w,np.hypot(sg,FL),~near)
        s['use']=N;s['chi2']=X;s[['da','dd','pmra','pmdec','plx']]=P;d=pd.DataFrame(dict(sid=s.source_id.values[i],jd=jd,th=th.astype(np.float32),r=R.astype(np.float32),h=H.astype(np.float32),sg=sg.astype(np.float32),x=t.x.values,q=t.q.values))
        a=d[near].copy();a['planet']=np.where(sep['jupiter'][near]<1,'jupiter','saturn');a['sep']=np.minimum(sep['jupiter'],sep['saturn'])[near];a.to_parquet(O+nm+'.near')
        d[~near].drop(columns=['x']).to_parquet(O+nm+'.ctrl',compression='zstd');s.to_parquet(O+nm+'.star');return len(s),near.sum(),len(d)
    except Exception as e:print(nm,repr(e)[:200],flush=True);return 0,0,0
if __name__=='__main__':
    L=sorted(os.path.basename(x)[:-8] for x in glob.glob(A+'src/*.parquet'));t0=time.time();z=np.zeros(3,int)
    with mp.get_context('fork').Pool(int(sys.argv[1]),maxtasksperchild=200) as p:
        for i,r in enumerate(p.imap_unordered(one,L,chunksize=8)):
            z+=r
            if i%1000==999:print(time.strftime('%T'),i+1,len(L),z,round(time.time()-t0),flush=True)
    print('DONE',z)
