"""Second pass: refit every object with all asteroids above 10 km that it meets, 1-day steps when an encounter is close, and partials with
respect to the masses of the strongest perturbers. One run at the first-pass orbit is enough (everything after is linear).
Usage: pass2.py k nw  -> data/solarsystem/fit2/bXX.npz"""
import sys; sys.path.insert(0,'programs/solarsystem/src')
from fit import *
import core2 as K2, pandas as pd
U=E.AU*1e3/86400                         # au/d in m/s
@nb.njit(cache=True)
def strengths(X,V,P,W,gm,h,ka,kb,st,bm,tm):
    for j in range(P.shape[0]):
        s=0.;bb=9.;tt=0.
        for k in range(ka,kb):
            d0=P[j,k,0]-X[k,0]
            if abs(d0)>0.12: continue
            d1=P[j,k,1]-X[k,1]
            if abs(d1)>0.12: continue
            d2=P[j,k,2]-X[k,2]
            r2=d0*d0+d1*d1+d2*d2
            if r2>0.0144: continue
            w0=W[j,k,0]-V[k,0];w1=W[j,k,1]-V[k,1];w2=W[j,k,2]-V[k,2]; v2=w0*w0+w1*w1+w2*w2+1e-14
            t=-(d0*w0+d1*w1+d2*w2)/v2; t=min(h/2*1.05,max(-h/2*1.05,t)); b=np.sqrt((d0+t*w0)**2+(d1+t*w1)**2+(d2+t*w2)**2)
            x=2*gm[j]/(b*np.sqrt(v2))
            if x>s: s=x; bb=b; tt=k*h+t
        st[j]=s;bm[j]=bb;tm[j]=tt
def update_gm(T,T1,L):
    """reference masses: Fuentes-Munoz+2025 final value when SNR>5, else their a priori value, else ours. Returns dict num -> (gm, sigma)"""
    a=pd.read_parquet('data/solarsystem/cat/fm25_t5.parquet'); f=86400**2/E.AU**3*E.K; ref={}
    for r in a.itertuples():
        if r.num!=r.num: continue
        g,e=(r.GMfin,r.e_GMfin) if (r.GMfin==r.GMfin and r.GMfin>5*r.e_GMfin) else (r.GMini,r.e_GMini)
        ref[int(r.num)]=(g*f,max(e*f,0.0005*g*f))
    for i,n in enumerate(L.idm):
        if int(n) in ref and n<90000: T.gma[i]=T1.gma[i]=L.gmm[i]=L.gmm_enc[i]=ref[int(n)][0]
        elif n<90000: ref[int(n)]=(L.gmm[i],.5*L.gmm[i])
    for i,n in enumerate(L.num):
        if int(n) in ref: L.gm[i]=ref[int(n)][0]
        else: ref[int(n)]=(L.gm[i],.5*L.gm[i])
    return ref
class Lib:
    def __init__(s,T):
        s.L=np.load('data/solarsystem/eph/lib.npy',mmap_mode='r'); s.d=pd.read_parquet('data/solarsystem/eph/lib.parquet'); s.num=s.d.number.values.astype(int); s.gm=s.d.gm.values.copy()
        n=T.n; e=E.Eph(); tg=T.t0+T.h*np.arange(n); sun=e.sunearth(tg)[0]; A=e.asteroids(tg,sun); s.Pm=np.ascontiguousarray(np.moveaxis(A,2,1)); s.Vm=np.gradient(s.Pm,T.h,axis=1)
        s.idm=T.ids-2000000; s.gmm=T.gma.copy(); s.gmm_enc=np.where(s.idm>90000,0,T.gma)
        s.Pl=np.ascontiguousarray(s.L[:,:,:3]); s.Vl=np.ascontiguousarray(s.L[:,:,3:6]); s.T=T
        s.W={}
        for hh in (8.,1.,.25):
            m=int(round(T.h/hh)); th=((np.arange(m)[:,None]+K.c_[None])*hh/T.h).ravel(); p=np.array([th**(k+2)/((k+1)*(k+2)) for k in range(K.S)]).T; s.W[hh]=(th,p@K.L_)
    def nodes(s,idx,ka,kb,hh):
        """positions at the nodes of grid hh for 8 d steps ka..kb: (n,K,3)"""
        th,W=s.W[hh]; c=np.array(s.L[idx][:,ka:kb]); F=c[...,6:].reshape(len(idx),kb-ka,K.S,3); H=s.T.h
        x=c[:,:,None,:3]+th[None,None,:,None]*H*c[:,:,None,3:6]+H*H*np.einsum('tj,akjd->aktd',W,F)
        return np.ascontiguousarray(np.moveaxis(x.reshape(len(idx),-1,3),0,1))
def lib_buffers(TT,NC):
    if not hasattr(TT,'bNC') or TT.bNC<NC:
        n=TT.n; TT.bNC=NC; TT.bY=np.zeros((n,3,NC)); TT.bW=np.zeros((n,3,NC)); TT.bF=np.zeros((n,K.S,3,NC))
def second(o,x,v,tg,num,T,T1,L,ng=np.zeros(3),kx=20,mincol=6e-8,force=None):
    """x,v at time tg (a multiple of 8 d from t0)"""
    k0=int(round((tg-T.t0)/T.h)); ka=max(0,int((o.t[0]-.2-T.t0)/T.h)); kb=min(T.n,int((o.t[-1]-T.t0)/T.h)+1); ka=min(ka,k0); kb=max(kb,k0+1)
    sk=np.flatnonzero(L.idm==num); sk=int(sk[0]) if len(sk) else -1
    K.integrate(x,v,k0,ka,kb,T.h,T.sun,T.vsun,T.pl,E.GMPL,T.ast,T.gma,sk,np.zeros(3),0.,False,T.X0,T.V0,T.F,T.Y0,T.W0,T.FY)
    X=T.X0.copy();V=T.V0.copy(); X[ka:k0]=T.X0[ka:k0]-T.h*T.V0[ka:k0]+.5*T.h**2*T.F[ka:k0,4]; V[ka:k0]=T.V0[ka:k0]-T.h*T.F[ka:k0,4]
    rp=np.sqrt(((X[ka:kb]-T.sun[ka*K.S:kb*K.S:K.S])**2).sum(1)).min()
    nm,nl=len(L.gmm),len(L.gm); s1,b1,t1=np.zeros(nm),np.zeros(nm),np.zeros(nm); s2,b2,t2=np.zeros(nl),np.zeros(nl),np.zeros(nl)
    strengths(X,V,L.Pm,L.Vm,L.gmm_enc,T.h,ka,kb,s1,b1,t1); strengths(X,V,L.Pl,L.Vl,L.gm,T.h,ka,kb,s2,b2,t2)
    s1*=U; s2*=U
    if sk>=0: s1[sk]=0
    s2[L.num==num]=0
    ie=np.argsort(-s2)[:kx]; ie=ie[s2[ie]>1.5e-8]
    if force is not None: ie=np.unique(np.r_[ie,[i for i in np.flatnonzero(np.isin(L.num,force))]]).astype(int)
    cx=[a for a in range(len(ie)) if s2[ie[a]]>mincol][:8]; im=np.argsort(-s1)[:5]; im=[i for i in im if s1[i]>1.5e-7]
    sb=[(s1[i],b1[i]) for i in range(nm) if s1[i]>2e-8]+[(s2[i],b2[i]) for i in ie]; hh=1. if (rp<1.6 or any((q_>2e-7 and b_<0.012) or b_<0.005 for q_,b_ in sb)) else 8.; TT=T if hh==8. else T1; r=int(round(T.h/hh))
    ex=L.nodes(ie,ka,kb,hh) if len(ie) else np.zeros(((kb-ka)*r*K.S,0,3)); gmx=L.gm[ie]; cm=np.array(im+[nm+a for a in cx],dtype=np.int64); NC=9+len(cm); 
    lib_buffers(TT,17+5); Y0,W0,FY=np.zeros((TT.n,3,NC)),np.zeros((TT.n,3,NC)),np.zeros((TT.n,K.S,3,NC))
    K2.integrate(x,v,k0*r,ka*r,kb*r,hh,TT.sun,TT.vsun,TT.pl,E.GMPL,TT.ast,TT.gma,sk,ng,ka*r,ex,gmx,cm,NC,True,TT.X0,TT.V0,TT.F,Y0,W0,FY)
    R=np.zeros(o.nt); sg=np.zeros(o.nt); P=np.zeros((o.nt,NC+1)); geo=np.zeros((o.nt,7)); nu=np.zeros(o.nt,np.int64)
    K2.observe(o.nt,o.ts,o.t,o.ra,o.de,o.pa,o.w,o.ss,o.xg,o.xsun,TT.t0,TT.h,k0*r,TT.X0,TT.V0,TT.F,Y0,W0,FY,True,R,sg,P,geo,nu)
    cols=[(int(L.idm[i]),float(L.gmm[i]),s1[i],b1[i],T.t0+t1[i]) for i in im]+[(int(L.num[ie[a]]),float(L.gm[ie[a]]),s2[ie[a]],b2[ie[a]],T.t0+t2[ie[a]]) for a in cx]
    return R,sg,P,geo,nu,cols,hh,len(ie)
def main(b,T,T1,L):
    out=f'data/solarsystem/fit2/b{b:02d}.npz'
    if os.path.exists(out) or not os.path.exists(f'data/solarsystem/fit/b{b:02d}.npz'): return
    rec=np.load(f'data/solarsystem/fit/b{b:02d}.npz')['rec']; ok=rec[:,3]>0; pos={int(s):i for i,s in enumerate(rec[:,0]) if ok[i]}
    A=[[] for _ in range(9)]; mc=[]; mp=[]; inf=np.zeros((len(rec),2)); t0=time.time(); n=0
    for s,m,q in objects(b):
        i=pos.get(int(s))
        if i is None: continue
        o=mk(T.eph,q); r=rec[i]
        try: R,sg,P,geo,nu,cols,hh,ne=second(o,r[10:13].copy(),r[13:16].copy(),r[9],int(r[1]),T,T1,L)
        except Exception as ex: print('fail',b,r[1],repr(ex)[:80],flush=True); continue
        inf[i]=hh,ne; n+=1
        gm=np.array([o.g[o.ts[a]] for a in range(o.nt)])
        for a,x in enumerate((np.full(o.nt,i,np.int32),R,sg.astype('f4'),np.c_[P[:,:9],P[:,-1]].astype('f4'),geo,nu.astype('i1'),gm.astype('f4'),o.tid)): A[a].append(x)
        for a,c in enumerate(cols): mc.append((i,)+c); mp.append(P[:,9+a].astype('f4'))
        if n%2000==0: print(b,n,round(time.time()-t0),flush=True)
    names=['ix','R','sg','P','geo','nu','g','tid']; np.savez(out+'.tmp.npz',rec=rec,inf=inf,mc=np.array(mc),mp=np.concatenate(mp),**{k:np.concatenate(A[a]) for a,k in enumerate(names)})
    os.rename(out+'.tmp.npz',out); print('bin2',b,'done',n,round(time.time()-t0),flush=True)
if __name__=='__main__':
    os.makedirs('data/solarsystem/fit2',exist_ok=True); k,nw=int(sys.argv[1]),int(sys.argv[2]); T=Tab(8.); T1=Tab(1.); L=Lib(T); update_gm(T,T1,L)
    while True:
        for b in range(20):
            if b%nw==k: main(b,T,T1,L)
        if all(os.path.exists(f'data/solarsystem/fit2/b{b:02d}.npz') for b in range(20) if b%nw==k): break
        time.sleep(60)
