"""Finger print of missing proper motions: residual = -mu*(a + b*(t - tm)); error zero at the date T0 = tm - a/b, which must be the catalogue epoch if the stars were never moved. Bootstrap over asteroids."""
import sys; sys.path[:0]=['programs/solarsystem/src','.']
import numpy as np; from astropy_healpix import healpy as hp; from joint import code; from pmtest import field
def prep(t,ra,de,R,s,M,num):
    mu=M[hp.ang2pix(8,np.pi/2-np.radians(de),ra,nest=True)]/1e3; tm=t.mean(); y=np.floor(t).astype(int); y-=y.min(); g=np.r_[y*2,y*2+1]; r=R.T.ravel(); w=1/s.T.ravel()**2; m=-mu.T.ravel(); T=np.tile(t-tm,2); A=np.c_[m,m*T]
    for _ in range(4):
        W=np.bincount(g,w); W[W==0]=1; Q=np.array([(np.bincount(g,w*a)/W)[g] for a in A.T]).T; q=(np.bincount(g,w*r)/W)[g]; B=A-Q; z=r-q; c=np.linalg.solve(B.T@(w[:,None]*B),B.T@(w*z)); e=z-B@c; w=np.where(np.abs(e)*np.sqrt(1/s.T.ravel()**2)<4,1/s.T.ravel()**2,1e-12)
    o,i=np.unique(num,return_inverse=True); i=np.tile(i,2); n=len(o); F=np.array([np.bincount(i,w*a*b,n) for a,b in ((B[:,0],B[:,0]),(B[:,0],B[:,1]),(B[:,1],B[:,1]),(B[:,0],z),(B[:,1],z))]).T
    f=lambda S:np.linalg.solve([[S[0],S[1]],[S[1],S[2]]],[S[3],S[4]]); a,b=f(F.sum(0)); rg=np.random.default_rng(1); H=np.array([f(F[rg.integers(0,n,n)].sum(0)) for _ in range(400)]); ep=tm-H[:,0]/H[:,1]
    return tm,a,H[:,0].std(),b,H[:,1].std(),tm-a/b,np.diff(np.percentile(ep,[16,84]))[0]/2
if __name__=='__main__':
    M=field(); x=np.load('data/solarsystem/sb/resid.npz')['x']; t=2010+x[:,1].astype(float)/365.25; st=x[:,2].astype(int); cat=x[:,11].astype(int); R=x[:,5:7].astype(float)+x[:,7:9]; s=x[:,9:11].astype(float)
    print('years of proper motion missing at the mean date, growth per year (1 = never applied), date of zero error')
    for nm,ss,c in (('ATLAS north DR2',('T05','T08'),'V'),('ATLAS T05',('T05',),'V'),('ATLAS T08',('T08',),'V'),('ATLAS south DR2',('M22','W68'),'V'),('ATLAS 2MASS',('T05','T08'),'L'),('ATLAS DR1',('T05','T08'),'U'),('Catalina G96 UCAC4',('G96',),'q'),('Catalina 703 UCAC4',('703',),'q'),('Catalina G96 UCAC2',('G96',),'r'),('Catalina 703 UCAC2',('703',),'r'),('Catalina G96+703 DR1',('G96','703'),'U'),('Catalina G96 DR2',('G96',),'V'),('Pan-STARRS DR1',('F51','F52'),'U'),('Pan-STARRS X',('F51','F52'),'X'),('Pan-STARRS 2MASS',('F51',),'L'),('ZTF DR1',('I41',),'U'),('PTF N',('I41',),'N'),('LINEAR c',('704',),'c'),('LINEAR all',('704',),None),('DECam',('W84',),None)):
        q=np.isin(st,[code(a) for a in ss])&((cat==ord(c)) if c else True)
        if q.sum()<500: print(nm,'few'); continue
        v=prep(t[q],x[q,3].astype(float),x[q,4].astype(float),R[q],s[q],M,x[q,0].astype(int)); print('%-22s n %6d mean date %.1f  years %.2f +- %.2f  growth %.2f +- %.2f  zero date %.1f +- %.1f'%(nm,q.sum(),*v))
