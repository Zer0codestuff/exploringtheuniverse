"""ATLAS positions and star motions. atlas.py epoch: years of star motion missing, date by date and station by station."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np; from astropy_healpix import healpy as hp; from joint import code; from pmtest import field
def load():
    x=np.load('data/solarsystem/sb/resid.npz')['x']; return dict(num=x[:,0].astype(int),t=2010+x[:,1].astype(float)/365.25,st=x[:,2].astype(int),ra=x[:,3].astype(float),de=x[:,4].astype(float),R=(x[:,5:7]+x[:,7:9]).astype(float)*1e3,s=x[:,9:11].astype(float)*1e3,cat=x[:,11].astype(int))
def pmat(ra,de,M,ns=8): return M[hp.ang2pix(ns,np.pi/2-np.radians(de),ra,nest=True)]
def lsq(A,r,s,g,num,nb=300):
    """weighted fit of r on the columns A with a free constant per group g, 4 sigma clipping, errors from resampling asteroids"""
    w=1/s**2; G=g.max()+1
    for _ in range(4):
        W=np.bincount(g,w,G); W[W==0]=1; c0=lambda v:v-(np.bincount(g,w*v,G)/W)[g]; B=np.array([c0(a) for a in A.T]).T; z=c0(r); c=np.linalg.solve(B.T@(w[:,None]*B),B.T@(w*z)); e=z-B@c; w=np.where(np.abs(e)/s<4,1/s**2,1e-14)
    o,i=np.unique(num,return_inverse=True); n=len(o); k=A.shape[1]; F=np.zeros((n,k,k+1))
    for a in range(k):
        for b in range(k): F[:,a,b]=np.bincount(i,w*B[:,a]*B[:,b],n)
        F[:,a,k]=np.bincount(i,w*B[:,a]*z,n)
    rg=np.random.default_rng(1); H=[]
    for _ in range(nb): S=F[rg.integers(0,n,n)].sum(0); H.append(np.linalg.solve(S[:,:k],S[:,k]))
    return c,np.array(H)
def epochfit(d,q,M,comp):
    """residual = -mu*(a + b*(t-tm)); returns factor b, its error, zero date, error, years missing at the mean date, mean date"""
    P=[];r=[];s=[];g=[];n=[];T=[]; tm=d['t'][q].mean(); y=np.floor((d['t'][q]-2000)*1).astype(int); st=np.unique(d['st'][q],return_inverse=True)[1]
    for c in comp: P.append(-pmat(d['ra'][q],d['de'][q],M)[:,c]); r.append(d['R'][q][:,c]); s.append(d['s'][q][:,c]); g.append((y*40+st)*2+c); n.append(d['num'][q]); T.append(d['t'][q]-tm)
    P,r,s,g,n,T=map(np.concatenate,(P,r,s,g,n,T)); c,H=lsq(np.c_[P,P*T],r,s,g,n); ep=tm-H[:,0]/H[:,1]; return c[1],H[:,1].std(),tm-c[0]/c[1],np.diff(np.percentile(ep,[16,84]))[0]/2,c[0],H[:,0].std(),tm,q.sum()
def years(d,q,M,comp,edges):
    o=[]
    for a,b in zip(edges[:-1],edges[1:]):
        m=q&(d['t']>=a)&(d['t']<b)
        if m.sum()<300: o.append((np.nan,)*3); continue
        P=[];r=[];s=[];g=[];n=[]; st=np.unique(d['st'][m],return_inverse=True)[1]
        for c in comp: P.append(-pmat(d['ra'][m],d['de'][m],M)[:,c]); r.append(d['R'][m][:,c]); s.append(d['s'][m][:,c]); g.append(st*2+c); n.append(d['num'][m])
        P,r,s,g,n=map(np.concatenate,(P,r,s,g,n)); c,H=lsq(P[:,None],r,s,g,n,100); o.append((d['t'][m].mean(),c[0],H[:,0].std()))
    return np.array(o)
if __name__=='__main__':
    d=load(); M=field(); S=lambda *a:np.isin(d['st'],[code(s) for s in a]); V=d['cat']==86
    print('catalogue label V (Gaia DR2): factor, date of zero error, years missing')
    for nm,ss in (('all ATLAS',('T05','T08','M22','W68')),('T05 Maui',('T05',)),('T08 Mauna Loa',('T08',)),('M22 South Africa',('M22',)),('W68 Chile',('W68',)),('R17',('R17',))):
        for cn,cp in (('both',(0,1)),('RA',(0,)),('Dec',(1,))):
            q=S(*ss)&V
            if q.sum()<500: print(nm,'few',q.sum()); break
            print('%-17s %-4s factor %.3f +- %.3f  zero date %.2f +- %.2f  missing %.2f +- %.2f years at %.2f  n %d'%((nm,cn)+epochfit(d,q,M,cp)),flush=True)
    E=np.arange(2015.5,2026.6,.5); print('years of motion missing per half year (expected t - 2015.5)')
    for nm,ss,c in (('T05',('T05',),None),('T08',('T08',),None),('M22',('M22',),None),('W68',('W68',),None),('G96',('G96',),None),('703',('703',),None),('F51',('F51',),None),('F52',('F52',),None),('ZTF',('I41',),None)):
        y=years(d,S(*ss),M,(0,1),E); print('%-4s '%nm+' '.join('%.1f:%.1f(%.1f)'%tuple(v) for v in y if np.isfinite(v[0])),flush=True)
