"""Global mass solution. masses.py acc BIN: per target the reduced normal equations of its perturber masses (orbit, photocentre eliminated).
masses.py solve: combine all bins. Unit: relative mass change with respect to the reference GM."""
import sys; sys.path.insert(0,'programs/solarsystem/src')
import jlib as J, numpy as np, time, os, glob, pandas as pd
import ephem as E
def acc(b,src='data/solarsystem/joint/',dst='data/solarsystem/mass/'):
    J.JD=src; B=J.Bin(b); I=[];Nn=[];bb=[];tg=[];gm=[];qq=[];t0=time.time()
    for i in np.flatnonzero((np.diff(B.a)>=12)&(np.diff(B.ga)>=25)&(np.diff(B.ma)>0)):
        d=B.get(i)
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
        z=np.load(f); k=np.r_[0,np.flatnonzero(np.diff(z['tg']))+1,len(z['tg'])]; o=0
        for a,b in zip(k[:-1],k[1:]): n=b-a; T.append((z['tg'][a],z['I'][a:b],z['N'][o:o+n*n].reshape(n,n),z['b'][a:b],z['gm'][a:b],z['enc'][a:b])); o+=n*n
    return T
def solve(T,prior=None,drop=None,w=None):
    """returns ids, relative correction, error, gm0. prior: function num,gm -> sigma (relative) or None for free"""
    ids=np.unique(np.concatenate([t[1] for t in T])); ix={int(a):i for i,a in enumerate(ids)}; n=len(ids); N=np.zeros((n,n)); b=np.zeros(n); g=np.zeros(n)
    for j,t in enumerate(T):
        if drop is not None and t[0] in drop: continue
        k=np.array([ix[int(a)] for a in t[1]]); W=1. if w is None else w[j]; N[np.ix_(k,k)]+=W*t[2]; b[k]+=W*t[3]; g[k]=t[4]
    for i,a in enumerate(ids):
        s=prior(int(a),g[i]) if prior else None; 
        if s: N[i,i]+=1/s**2
    d=np.sqrt(np.diag(N)); d[d==0]=1; C=np.linalg.pinv(N/np.outer(d,d),rcond=1e-12,hermitian=True); x=C@(b/d)/d; return ids,x,np.sqrt(np.diag(C))/d,g
if __name__=='__main__':
    if sys.argv[1]=='acc': acc(int(sys.argv[2]))
