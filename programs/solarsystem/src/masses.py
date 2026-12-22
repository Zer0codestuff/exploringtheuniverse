"""Global mass solution. masses.py acc BIN: per target the reduced normal equations of its perturber masses (orbit, photocentre eliminated).
masses.py solve: combine all bins. Unit: relative mass change with respect to the reference GM."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np, time, os, glob, pandas as pd
import ephem as E
def acc(b,src='data/solarsystem/joint/',dst='data/solarsystem/mass/'):
    I=[];Nn=[];bb=[];tg=[];gm=[];qq=[];t0=time.time()
    def objs():
        for sdir in ((src,'data/solarsystem/rep/') if 'joint' in src else (src,)):
            if not os.path.exists(f'{sdir}b{b:02d}.npz'): continue
            J.JD=sdir; B=J.Bin(b); med=np.array([np.median(np.abs(B.gh[B.ga[i]:B.ga[i+1],4:6]).max(1)) if B.ga[i+1]>B.ga[i]+5 else np.nan for i in range(len(B.rec))])
            for i in np.flatnonzero((np.diff(B.a)>=12)&(np.diff(B.ga)>=25)&(np.diff(B.ma)>0)&(med<=3)): yield B.get(i)
    for d in objs():
        try: p=J.fit(d)
        except Exception: continue
        if p.f>20 or not p.nm: continue
        z,a=p.base(); sc=np.sqrt((a**2).sum(0)); sc[sc==0]=1; a=a[:-p.nm] if p.nm else a; z=z[:-p.nm]; Q=J.orth(a[:,:7]); M=a[:,7:]-Q@(Q.T@a[:,7:]); M-=Q@(Q.T@M); r=z-Q@(Q.T@z); r-=Q@(Q.T@r); c,e,rr,_=p.solve(); s2=max(1.,(rr**2).sum()/max(1,len(rr)-len(c)))
        N=M.T@M/s2; v=M.T@r/s2
        for x in range(p.nm):
            I.append(int(d['mc'][x,0])); gm.append(d['mc'][x,1]); tg.append(d['num']); bb.append(v[x]); qq.append(d['mc'][x,2:5])
        Nn.append(N.ravel())
    os.makedirs(dst,exist_ok=True); np.savez(f'{dst}m{b:02d}.npz',I=np.array(I),b=np.array(bb),tg=np.array(tg),gm=np.array(gm),enc=np.array(qq),N=np.concatenate(Nn)); print('mass',b,'done',len(Nn),round(time.time()-t0),flush=True)
def load(dst='data/solarsystem/mass/'):
    T=[]
    for f in sorted(glob.glob(dst+'m??.npz')):
        q_=np.load(f); z={a:q_[a] for a in q_.files}; k=np.r_[0,np.flatnonzero(np.diff(z['tg']))+1,len(z['tg'])]; o=0
        for a,b in zip(k[:-1],k[1:]): n=b-a; T.append((z['tg'][a],z['I'][a:b],z['N'][o:o+n*n].reshape(n,n).copy(),z['b'][a:b],z['gm'][a:b],z['enc'][a:b])); o+=n*n
    return T
def quadbad(t,lim=.01):
    """largest numerical error of the kicks of one target (quaderr.py: 8 nodes per step, step 2 d or 8 d, chosen by the rule of joint.py). Purely geometric, never looks at residuals.
    Returns True when a kick is wrong by more than lim and by more than 0.3 um/s: such targets must not weigh masses."""
    import quaderr as Q
    s,b=t[5][:,0],np.maximum(t[5][:,1],1e-7); gm=t[4]*E.AU**3/86400**2; v=2*gm/(b*E.AU)/np.maximum(s,1e-30)*1e3; hh=2. if np.any((b<.008)&(s>1e-6)|(b<.002)) else 8.
    e=Q.rel(b*E.AU/v/(hh*86400)); return bool(np.any((e>lim)&(e*s>3e-7)))
def info(T):
    """forecast error of each body if all others were known: dict num -> (error, number of targets, gm0)"""
    I=np.concatenate([t[1] for t in T]); D=np.concatenate([np.diagonal(t[2]).copy() for t in T]); g=np.concatenate([t[4] for t in T]); u,i=np.unique(I,return_inverse=True); F=np.bincount(i,D); n=np.bincount(i); g0=np.zeros(len(u)); g0[i]=g
    return {int(a):(1/np.sqrt(max(f,1e-30)),int(c),x) for a,f,c,x in zip(u,F,n,g0)}
def solve(T,keep,prior,drop=(),w=None):
    """keep: list of bodies to solve for (the others stay at their reference mass and add no error). prior(num) -> relative sigma.
    Normal matrix len(keep)^2 float64, Cholesky. Returns relative corrections, errors, covariance"""
    import scipy.linalg as sl
    assert len(keep)<4000; ix={int(a):i for i,a in enumerate(keep)}; n=len(keep); N=np.zeros((n,n)); b=np.zeros(n)
    for j,t in enumerate(T):
        if t[0] in drop: continue
        l=[(a,ix[int(q)]) for a,q in enumerate(t[1]) if int(q) in ix]
        if not l: continue
        a_=np.array([a for a,_ in l]); k=np.array([c for _,c in l]); W=1. if w is None else w[j]; N[np.ix_(k,k)]+=W*t[2][np.ix_(a_,a_)]; b[k]+=W*t[3][a_]
    for i,a in enumerate(keep): N[i,i]+=1/prior(int(a))**2
    d=np.sqrt(np.diagonal(N)).copy(); C=sl.cho_solve(sl.cho_factor(N/np.outer(d,d)),np.eye(n)); x=C@(b/d)/d; return x,np.sqrt(np.diagonal(C))/d,C/np.outer(d,d)
if __name__=='__main__':
    if sys.argv[1]=='acc': acc(int(sys.argv[2]))
    if sys.argv[1] in ('forced','forced2'):
        q='2' if sys.argv[1]=='forced2' else ''
        for b in range(20):
            if os.path.exists(f'data/solarsystem/forced{q}/b{b:02d}.npz') and not os.path.exists(f'data/solarsystem/massf{q}/m{b:02d}.npz'): acc(b,f'data/solarsystem/forced{q}/',f'data/solarsystem/massf{q}/')
