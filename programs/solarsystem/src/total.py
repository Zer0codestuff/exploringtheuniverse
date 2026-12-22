"""The total ATLAS offset (station constants put back): residual = c - mu*k*(t - T0), one constant c per station and coordinate, or none."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np; import atlas as A; from joint import code
def total(d):
    SM=np.load('data/solarsystem/cat/stmod.npy'); tb=np.clip(((d['t']-2010)*365.25+5480)//1096,0,11).astype(int); return d['R']+1e3*SM[d['st'],tb][:,4:6]
def fit(d,q,M,comp,const=False,nb=300,resp=False):
    """factor b and zero date without (or with one) constant per station and coordinate; errors: asteroids resampled"""
    P=[];r=[];s=[];n=[];T=[];g=[]; tm=2022.; st=np.unique(d['st'][q],return_inverse=True)[1]
    for c in comp: P.append(-A.pmat(d['ra'][q],d['de'][q],M)[:,c]); r.append(d['Z'][q][:,c]); s.append(d['s'][q][:,c]); n.append(d['num'][q]); T.append(d['t'][q]-tm); g.append(st*2+c)
    P,r,s,n,T,g=map(np.concatenate,(P,r,s,n,T,g)); B=np.c_[P,P*T]; 
    if const: B=np.c_[B,np.eye(g.max()+1)[g][:,np.bincount(g)>0]]
    w=1/s**2
    for _ in range(4): c=np.linalg.solve(B.T@(w[:,None]*B),B.T@(w*r)); e=r-B@c; w=np.where(np.abs(e)/s<4,1/s**2,1e-14)
    o,i=np.unique(n,return_inverse=True); k=B.shape[1]; F=np.zeros((len(o),k,k+1))
    for a in range(k):
        for b in range(k): F[:,a,b]=np.bincount(i,w*B[:,a]*B[:,b],len(o))
        F[:,a,k]=np.bincount(i,w*B[:,a]*r,len(o))
    rg=np.random.default_rng(1); H=np.array([np.linalg.solve(S[:,:k],S[:,k]) for S in (F[rg.integers(0,len(o),len(o))].sum(0) for _ in range(nb))]); ep=tm-H[:,0]/H[:,1]; return c[1],H[:,1].std(),tm-c[0]/c[1],np.diff(np.percentile(ep,[16,84]))[0]/2,c[0]/(tm-2015.5),H[:,0].std()/(tm-2015.5)
if __name__=='__main__':
    d=A.load(); d['Z']=total(d); M=A.field(); S=lambda *a:np.isin(d['st'],[code(s) for s in a]); V=d['cat']==86
    for con in (False,True):
        print('one free constant per station and coordinate' if con else 'NO free constant at all')
        for nm,ss in (('all ATLAS',('T05','T08','M22','W68')),('T05',('T05',)),('T08',('T08',)),('M22',('M22',)),('W68',('W68',))):
            print('%-10s '%nm+'  '.join('%s: factor %.3f(%.3f) zero %.2f(%.2f) k(T0=2015.5) %.3f(%.3f)'%((cn,)+fit(d,S(*ss)&V,M,cp,con)) for cn,cp in (('both',(0,1)),('RA',(0,)),('Dec',(1,)))),flush=True)
